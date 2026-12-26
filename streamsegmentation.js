// Earth Engine Stream Segmentation (Arc Hydro StrLnk equivalent).
//
// Arc Hydro equivalent:
// This script implements the Arc Hydro "Stream Segmentation" tool (StrLnk),
// assigning a unique integer link ID to every reach between two junctions,
// between a headwater source and a junction, or between a junction and an
// outlet.
//
// Junction rule and segmentation method:
// 1. Derive D8 flow direction (Arc Hydro powers-of-two coding: 1=E, 2=SE,
//    4=S, 8=SW, 16=W, 32=NW, 64=N, 128=NE) and iterative D8 flow accumulation.
// 2. Define the binary stream grid by thresholding flow accumulation (same
//    approach as streams.js).
// 3. Identify junction (confluence) cells as stream cells that receive D8
//    flow from 2 or more adjacent upstream stream neighbors.
// 4. Cut the stream grid by removing junction cells, then label contiguous
//    reaches with ee.Image.connectedComponents using 8-connectivity
//    (ee.Kernel.square(1)) so diagonal D8 steps stay connected within a reach.
//    (Note: in rare cases where two tributaries touch diagonally immediately
//    upstream of a junction, pure pixel connectivity can merge those tips.)
// 5. Assign each junction cell the link ID of its downstream stream neighbor
//    (matching Arc Hydro's convention that a confluence begins the downstream
//    reach), or a standalone link ID if the junction exits the AOI or drains
//    directly into another junction.
// 6. Remap raw 64-bit component labels to compact sequential LinkIDs (1..N).

// Default AOI covering a sub-basin of the Mekerra Wadi watershed in
// north-western Algeria, sized for interactive D8 routing at 90 m scale.
var defaultAoi = ee.Geometry.Rectangle([-0.68, 34.82, -0.54, 34.94]);

// Analysis scale (m) used for reductions and link ID remapping.
var ANALYSIS_SCALE_M = 90;

// DEM options (first band used; USGS SRTMGL1 selected by default).
// Selecting a hydrologically conditioned DEM such as HydroSHEDS 03VFDEM
// reduces pit-induced breaks along flat valley floors.
var demList = {
  'USGS SRTMGL1': ee.Image('USGS/SRTMGL1_003'),
  'HydroSHEDS 03VFDEM': ee.Image('WWF/HydroSHEDS/03VFDEM'),
  'JAXA AW3D30 (mosaic)': ee.ImageCollection('JAXA/ALOS/AW3D30/V4_1').mosaic(),
  'NASA ASTER GED': ee.Image('NASA/ASTER_GED/AG100_003'),
  'Copernicus GLO-30 (mosaic)': ee.ImageCollection('COPERNICUS/DEM/GLO30').mosaic(),
  'USGS GTOPO30': ee.Image('USGS/GTOPO30'),
  'NOAA ETOPO1': ee.Image('NOAA/NGDC/ETOPO1')
};

// Shared 3x3 D8 neighborhood tables following the repository convention.
var D8_OFFSETS = [
  [-1, -1], [-1, 0], [-1, 1],
  [ 0, -1],          [ 0, 1],
  [ 1, -1], [ 1, 0], [ 1, 1]
];
var D8_DIRECTIONS = [32, 64, 128, 16, 1, 8, 4, 2];
var D8_INFLOW_DIR = [2, 4, 8, 1, 16, 128, 64, 32];
var D8_DISTANCES = [Math.SQRT2, 1, Math.SQRT2, 1, 1, Math.SQRT2, 1, Math.SQRT2];

// Compute D8 flow direction from a single-band DEM.
// Returns byte image with Arc Hydro D8 codes (0, 1, 2, 4, 8, 16, 32, 64, 128).
function D8Algorithm(dem) {
  var band = ee.String(dem.bandNames().get(0));
  var neighborhood = dem.neighborhoodToBands(ee.Kernel.square(1));
  var center = neighborhood.select(band.cat('_0_0'));

  var maxSlope = ee.Image(-9999);
  var flowDir = ee.Image(0).byte();

  for (var i = 0; i < 8; i++) {
    var row = D8_OFFSETS[i][0];
    var col = D8_OFFSETS[i][1];
    var bandName = band
      .cat('_')
      .cat(ee.Number(row).format('%d'))
      .cat('_')
      .cat(ee.Number(col).format('%d'));
    var neighbor = neighborhood.select(bandName);
    // Steepest positive downward gradient determines outflow direction.
    var slope = center.subtract(neighbor).divide(D8_DISTANCES[i]);
    var dirImg = ee.Image.constant(D8_DIRECTIONS[i]).byte();
    var replace = slope.gt(maxSlope).and(slope.gt(0));
    maxSlope = maxSlope.where(replace, slope);
    flowDir = flowDir.where(replace, dirImg);
  }
  return flowDir.rename('flowDirection');
}

// Compute D8 flow accumulation using bounded iterative upstream routing.
// Each step sets a cell's accumulation to 1 plus the sum of neighbors
// draining into it, converging to exact upstream cell count within
// `iterations` steps.
function flowAccumulation(flowDir, aoi, iterations) {
  iterations = iterations || 100;
  var acc = ee.Image.constant(1).toFloat().rename('flowAccum');
  var kernel = ee.Kernel.square(1);

  for (var step = 0; step < iterations; step++) {
    var accNeigh = acc.neighborhoodToBands(kernel);
    var dirNeigh = flowDir.neighborhoodToBands(kernel);
    var contrib = ee.Image(0).toFloat();

    for (var j = 0; j < 8; j++) {
      var row = D8_OFFSETS[j][0];
      var col = D8_OFFSETS[j][1];
      var dirBand = 'flowDirection_' + row + '_' + col;
      var accBand = 'flowAccum_' + row + '_' + col;
      // Include neighbor accumulation only when its D8 code points to center.
      var mask = dirNeigh.select(dirBand).eq(D8_INFLOW_DIR[j]);
      contrib = contrib.add(accNeigh.select(accBand).updateMask(mask).unmask(0));
    }
    acc = contrib.add(1).rename('flowAccum');
  }
  return acc.clip(aoi);
}

// Segment a binary stream grid into unique stream links (Arc Hydro StrLnk).
// Returns an object containing the compact int32 link grid, junction mask,
// and server-side link count.
function segmentStreams(flowDir, streams, aoi, scale) {
  var kernel = ee.Kernel.square(1);
  var streamBin = streams.unmask(0).gt(0).byte().rename('stream');
  var streamNeigh = streamBin.neighborhoodToBands(kernel);
  var dirNeigh = flowDir.unmask(0).neighborhoodToBands(kernel);

  // Step 1: Count how many adjacent stream cells route D8 flow into center.
  var upstreamStreamCount = ee.Image(0).byte();
  for (var j = 0; j < 8; j++) {
    var row = D8_OFFSETS[j][0];
    var col = D8_OFFSETS[j][1];
    var streamBand = 'stream_' + row + '_' + col;
    var dirBand = 'flowDirection_' + row + '_' + col;
    var neighborIsStream = streamNeigh.select(streamBand).eq(1);
    var neighborFlowsIn = dirNeigh.select(dirBand).eq(D8_INFLOW_DIR[j]);
    upstreamStreamCount = upstreamStreamCount.add(
      neighborIsStream.and(neighborFlowsIn).unmask(0)
    );
  }

  // Junction rule: stream cell receiving flow from 2+ upstream stream cells.
  var junctions = streamBin.eq(1)
    .and(upstreamStreamCount.gte(2))
    .rename('junction');

  // Step 2: Cut the stream grid at junctions and label contiguous reaches.
  var cutStreams = streamBin.eq(1).and(junctions.not()).selfMask();
  var baseLinks = cutStreams
    .connectedComponents(kernel, 1024)
    .select('labels')
    .toInt64();

  // Step 3: Assign each junction cell the link ID of its downstream reach so
  // confluences start the downstream link rather than leaving gaps.
  var linkNeigh = baseLinks.unmask(0).neighborhoodToBands(kernel);
  var downstreamLink = ee.Image(0).toInt64();
  for (var k = 0; k < 8; k++) {
    var dRow = D8_OFFSETS[k][0];
    var dCol = D8_OFFSETS[k][1];
    var linkBand = 'labels_' + dRow + '_' + dCol;
    var flowsToNeighbor = flowDir.eq(D8_DIRECTIONS[k]);
    var neighborLink = linkNeigh.select(linkBand).unmask(0);
    downstreamLink = downstreamLink.where(
      flowsToNeighbor.and(neighborLink.gt(0)),
      neighborLink
    );
  }

  var rawLinks = baseLinks.unmask(0)
    .where(junctions.and(downstreamLink.gt(0)), downstreamLink);

  // Step 4: Any junction still unlabeled (e.g., at an AOI outlet or directly
  // upstream of another junction) receives its own unique component ID.
  var remainingJunctions = junctions.and(rawLinks.eq(0)).selfMask();
  var remainingIds = remainingJunctions
    .connectedComponents(kernel, 1024)
    .select('labels')
    .toInt64()
    .unmask(0);

  rawLinks = rawLinks
    .where(rawLinks.eq(0).and(remainingIds.gt(0)), remainingIds)
    .selfMask()
    .clip(aoi)
    .rename('streamLink');

  // Step 5: Remap raw 64-bit component labels to sequential int32 IDs (1..N).
  var rawHist = rawLinks.reduceRegion({
    reducer: ee.Reducer.frequencyHistogram(),
    geometry: aoi,
    scale: scale,
    maxPixels: 1e8,
    bestEffort: true
  }).get('streamLink');
  var hist = ee.Dictionary(ee.Algorithms.If(rawHist, rawHist, ee.Dictionary({})));
  var rawKeys = hist.keys().map(function(key) {
    return ee.Number.parse(key);
  });
  var linkCount = rawKeys.size();
  var seqIds = ee.List.sequence(1, linkCount);

  var links = ee.Image(ee.Algorithms.If(
    linkCount.gt(0),
    rawLinks.remap(rawKeys, seqIds).toInt32().rename('streamLink'),
    ee.Image(0).toInt32().selfMask().rename('streamLink')
  ));

  return {
    links: links,
    junctions: junctions.clip(aoi),
    linkCount: linkCount
  };
}

// Return the user's drawn geometry if present, otherwise use defaultAoi.
function getActiveAoi() {
  var layers = Map.drawingTools().layers();
  for (var i = 0; i < layers.length(); i++) {
    var layer = layers.get(i);
    if (layer.geometries().length() > 0) {
      return layer.toGeometry();
    }
  }
  return defaultAoi;
}

// Build a hollow outline image for the AOI boundary.
function buildAoiOutline(aoi) {
  return ee.Image().byte().paint({
    featureCollection: ee.FeatureCollection([ee.Feature(aoi)]),
    color: 1,
    width: 2
  });
}

// Run stream segmentation, display categorical links, and print link count.
function runStreamSegmentation() {
  var aoi = getActiveAoi();
  var dem = demList[demSelect.getValue()];
  var accIters = iterSlider.getValue();
  var streamThresh = thresholdSlider.getValue();

  var fdir = D8Algorithm(dem);
  var acc = flowAccumulation(fdir, aoi, accIters);
  var streams = acc.gte(streamThresh).rename('stream');
  var result = segmentStreams(fdir, streams, aoi, ANALYSIS_SCALE_M);

  Map.layers().reset();
  Map.centerObject(aoi, 12);
  Map.addLayer(
    acc.log10(),
    {min: 0, max: 4, palette: ['ffffff', 'c6dbef', '6baed6', '08519c']},
    'Flow Accumulation (log10)',
    false
  );
  // Display each unique stream link in a distinct categorical color.
  Map.addLayer(result.links.randomVisualizer(), {}, 'Stream Links (StrLnk)');
  Map.addLayer(
    result.junctions.selfMask(),
    {palette: ['ff0000']},
    'Stream Junctions'
  );
  Map.addLayer(buildAoiOutline(aoi), {palette: ['111111']}, 'AOI Boundary');

  print('Stream Segmentation (StrLnk) summary:');
  print('Number of stream links:', result.linkCount);
}

// Configure optional custom AOI drawing tools.
Map.drawingTools().setShown(true);
Map.drawingTools().setDrawModes(['polygon', 'rectangle']);

// Build UI controls matching the repository's Code Editor tools.
var demNames = Object.keys(demList);
var demSelect = ui.Select({items: demNames, value: demNames[0]});
var thresholdSlider = ui.Slider({
  min: 25,
  max: 2000,
  value: 100,
  step: 25,
  style: {stretch: 'horizontal'}
});
var iterSlider = ui.Slider({
  min: 40,
  max: 200,
  value: 100,
  step: 20,
  style: {stretch: 'horizontal'}
});
var runBtn = ui.Button({
  label: 'Segment Streams',
  onClick: runStreamSegmentation
});
var resetBtn = ui.Button({
  label: 'Reset to Default AOI',
  onClick: function() {
    var layers = Map.drawingTools().layers();
    while (layers.length() > 0) {
      layers.remove(layers.get(0));
    }
    runStreamSegmentation();
  }
});

var panel = ui.Panel([
  ui.Label('Stream Segmentation (StrLnk)', {fontWeight: 'bold'}),
  ui.Label('Select DEM:'), demSelect,
  ui.Label('Stream threshold (cells):'), thresholdSlider,
  ui.Label('Accumulation iterations:'), iterSlider,
  ui.Label('Draw a polygon or rectangle to override the default AOI.'),
  runBtn,
  resetBtn
]);
panel.style().set({position: 'top-right', width: '300px'});
ui.root.add(panel);

// Execute immediately on startup using the default study area.
runStreamSegmentation();
