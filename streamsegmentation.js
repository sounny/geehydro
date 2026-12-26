// Earth Engine Stream Segmentation (Arc Hydro StrLnk equivalent).
//
// Arc Hydro equivalent:
// This script implements the Arc Hydro "Stream Segmentation" tool (StrLnk),
// assigning a unique integer link ID to every reach between two junctions,
// between a headwater source and a junction, or between a junction and an
// outlet.
//
// Working resolution and computation-graph strategy:
// - Working resolution is 90 m: D8 flow direction ('dir') and upstream
//   drainage area ('upa', converted to approximate 90 m upstream cell counts)
//   are derived directly from MERIT Hydro (MERIT/Hydro/v1_0_1) on its fixed
//   north-up EPSG:4326 3-arc-second (~90 m) grid, avoiding the 30 m SRTM
//   resampling and 100-iteration flow-accumulation chain that exceeds Earth
//   Engine's computation-graph limits.
// - Every intermediate raster is clipped to the active AOI and collapsed onto
//   the fixed 90 m grid with .reproject() before neighborhood,
//   connectedComponents, and reduceRegion steps so Earth Engine does not build
//   an unbounded lazy computation graph.
//
// Junction rule and segmentation method:
// 1. Load conditioned 90 m D8 flow direction (Arc Hydro powers-of-two coding:
//    1=E, 2=SE, 4=S, 8=SW, 16=W, 32=NW, 64=N, 128=NE) and upstream cell count
//    from MERIT Hydro clipped to the active AOI.
// 2. Define the binary stream grid by thresholding flow accumulation.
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

// Default AOI covering a small sub-basin of the Mekerra Wadi watershed in
// north-western Algeria (~0.14 x 0.12 deg), sized for interactive 90 m routing.
var defaultAoi = ee.Geometry.Rectangle([-0.68, 34.82, -0.54, 34.94]);

// Fixed 90 m working resolution and Earth Engine aggregation safeguards.
var ANALYSIS_SCALE_M = 90;
var MERIT_CELL_AREA_M2 = ANALYSIS_SCALE_M * ANALYSIS_SCALE_M;
var MAX_PIXELS = 1e9;
var TILE_SCALE = 4;
var MAX_COMPONENT_SIZE = 512;

// Shared 3x3 D8 neighborhood tables in Earth Engine neighborhoodToBands
// [dx, dy] order (dx: -1=W, +1=E; dy: -1=N, +1=S on a north-up grid).
// Arc Hydro / MERIT Hydro D8 powers-of-two coding:
// 1=E, 2=SE, 4=S, 8=SW, 16=W, 32=NW, 64=N, 128=NE.
var D8_OFFSETS = [
  [-1, -1], [0, -1], [1, -1],
  [-1,  0],          [1,  0],
  [-1,  1], [0,  1], [1,  1]
];
var D8_DIRECTIONS = [32, 64, 128, 16, 1, 8, 4, 2];
var D8_INFLOW_DIR = [2, 4, 8, 1, 16, 128, 64, 32];
var VALID_DIR_IN = [-128, 1, 2, 4, 8, 16, 32, 64, 128];
var VALID_DIR_OUT = [128, 1, 2, 4, 8, 16, 32, 64, 128];

// Load hydrologically conditioned 90 m D8 flow direction and upstream cell
// count from MERIT Hydro on its fixed north-up EPSG:4326 3-arc-second grid,
// clipped immediately to the active AOI.
function loadMeritHydro(aoi) {
  var merit = ee.Image('MERIT/Hydro/v1_0_1');
  var workProj = merit.select('dir').projection();

  // Retain only valid Arc Hydro D8 codes (1..128); map river mouths (0),
  // inland depressions (255/-1), and ocean/nodata (247/-9) to 0.
  var fdir = merit.select('dir')
    .unmask(0)
    .remap(VALID_DIR_IN, VALID_DIR_OUT, 0)
    .byte()
    .clip(aoi)
    .reproject(workProj)
    .rename('flowDirection');

  // Convert MERIT Hydro upstream drainage area (km^2) into approximate 90 m
  // upstream cell counts (floor at 1 cell on headwater divides).
  var acc = merit.select('upa')
    .unmask(0)
    .multiply(1e6)
    .divide(MERIT_CELL_AREA_M2)
    .max(1)
    .toFloat()
    .clip(aoi)
    .reproject(workProj)
    .rename('flowAccum');

  return {
    fdir: fdir,
    acc: acc,
    proj: workProj
  };
}

// Segment a binary stream grid into unique stream links (Arc Hydro StrLnk).
// Returns an object containing the compact int32 link grid, junction mask,
// and server-side link count.
function segmentStreams(flowDir, streams, aoi, workProj, scale) {
  var kernel = ee.Kernel.square(1);
  var streamBin = streams
    .unmask(0)
    .gt(0)
    .byte()
    .clip(aoi)
    .reproject(workProj)
    .rename('stream');

  var streamNeigh = streamBin.neighborhoodToBands(kernel);
  var dirNeigh = flowDir.unmask(0).neighborhoodToBands(kernel);

  // Step 1: Count how many adjacent stream cells route D8 flow into center.
  var upstreamStreamCount = ee.Image(0).byte();
  for (var j = 0; j < 8; j++) {
    var dx = D8_OFFSETS[j][0];
    var dy = D8_OFFSETS[j][1];
    var streamBand = 'stream_' + dx + '_' + dy;
    var dirBand = 'flowDirection_' + dx + '_' + dy;
    var neighborIsStream = streamNeigh.select(streamBand).eq(1);
    var neighborFlowsIn = dirNeigh.select(dirBand).eq(D8_INFLOW_DIR[j]);
    upstreamStreamCount = upstreamStreamCount.add(
      neighborIsStream.and(neighborFlowsIn).unmask(0)
    );
  }

  // Junction rule: stream cell receiving flow from 2+ upstream stream cells.
  var junctions = streamBin.eq(1)
    .and(upstreamStreamCount.gte(2))
    .clip(aoi)
    .reproject(workProj)
    .rename('junction');

  // Step 2: Cut the stream grid at junctions and label contiguous reaches
  // on the fixed 90 m grid.
  var cutStreams = streamBin.eq(1)
    .and(junctions.not())
    .selfMask()
    .clip(aoi)
    .reproject(workProj);
  var baseLinks = cutStreams
    .connectedComponents(kernel, MAX_COMPONENT_SIZE)
    .select('labels')
    .toInt64()
    .clip(aoi)
    .reproject(workProj);

  // Step 3: Assign each junction cell the link ID of its downstream reach so
  // confluences start the downstream link rather than leaving gaps.
  var linkNeigh = baseLinks.unmask(0).neighborhoodToBands(kernel);
  var downstreamLink = ee.Image(0).toInt64();
  for (var k = 0; k < 8; k++) {
    var dDx = D8_OFFSETS[k][0];
    var dDy = D8_OFFSETS[k][1];
    var linkBand = 'labels_' + dDx + '_' + dDy;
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
  var remainingJunctions = junctions
    .and(rawLinks.eq(0))
    .selfMask()
    .clip(aoi)
    .reproject(workProj);
  var remainingIds = remainingJunctions
    .connectedComponents(kernel, MAX_COMPONENT_SIZE)
    .select('labels')
    .toInt64()
    .unmask(0)
    .clip(aoi)
    .reproject(workProj);

  rawLinks = rawLinks
    .where(rawLinks.eq(0).and(remainingIds.gt(0)), remainingIds)
    .selfMask()
    .clip(aoi)
    .reproject(workProj)
    .rename('streamLink');

  // Step 5: Remap raw 64-bit component labels to sequential int32 IDs (1..N).
  var rawHist = rawLinks.reduceRegion({
    reducer: ee.Reducer.frequencyHistogram(),
    geometry: aoi,
    scale: scale,
    maxPixels: MAX_PIXELS,
    tileScale: TILE_SCALE,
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
    rawLinks.remap(rawKeys, seqIds)
      .toInt32()
      .clip(aoi)
      .reproject(workProj)
      .rename('streamLink'),
    ee.Image(0).toInt32().selfMask().clip(aoi).reproject(workProj).rename('streamLink')
  ));

  return {
    links: links,
    junctions: junctions,
    linkCount: linkCount
  };
}

// Return the user's drawn geometry if present, otherwise use defaultAoi.
function getActiveAoi() {
  try {
    var layers = Map.drawingTools().layers();
    var count = (typeof layers.length === 'function') ? layers.length() : layers.length;
    if (typeof count !== 'number') {
      count = ee.Number(count).getInfo();
    }
    for (var i = 0; i < count; i++) {
      var layer = (typeof layers.get === 'function') ? layers.get(i) : layers[i];
      if (layer && layer.geometries) {
        var geoms = layer.geometries();
        var gcount = (typeof geoms.length === 'function') ? geoms.length() : geoms.length;
        if (typeof gcount !== 'number') {
          gcount = ee.Number(gcount).getInfo();
        }
        if (gcount > 0) {
          return layer.toGeometry();
        }
      }
    }
  } catch (e) {
    // Fall back to defaultAoi if drawing tools are unavailable or empty.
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
  var streamThresh = thresholdSlider.getValue();

  var hydro = loadMeritHydro(aoi);
  var streams = hydro.acc.gte(streamThresh)
    .clip(aoi)
    .reproject(hydro.proj)
    .rename('stream');
  var result = segmentStreams(hydro.fdir, streams, aoi, hydro.proj, ANALYSIS_SCALE_M);

  Map.layers().reset();
  Map.centerObject(aoi, 12);
  Map.addLayer(
    hydro.acc.log10(),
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
var thresholdSlider = ui.Slider({
  min: 25,
  max: 2000,
  value: 100,
  step: 25,
  style: {stretch: 'horizontal'}
});
var runBtn = ui.Button({
  label: 'Segment Streams',
  onClick: runStreamSegmentation
});
var resetBtn = ui.Button({
  label: 'Reset to Default AOI',
  onClick: function() {
    try {
      var layers = Map.drawingTools().layers();
      while (layers.length() > 0) {
        layers.remove(layers.get(0));
      }
    } catch (e) {
      // Clearing drawn geometries is best effort only.
    }
    runStreamSegmentation();
  }
});

var panel = ui.Panel([
  ui.Label('Stream Segmentation (StrLnk)', {fontWeight: 'bold'}),
  ui.Label('Hydrography: MERIT Hydro (90 m fixed grid)'),
  ui.Label('Stream threshold (90 m cells):'), thresholdSlider,
  ui.Label('Draw a polygon or rectangle to override the default AOI.'),
  runBtn,
  resetBtn
]);
panel.style().set({position: 'top-right', width: '300px'});
ui.root.add(panel);

// Execute immediately on startup using the default study area.
runStreamSegmentation();
