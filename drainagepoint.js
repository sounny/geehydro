// Earth Engine Drainage Point Processing (Arc Hydro DrainagePoint).
//
// Arc Hydro equivalent:
// This script implements the Arc Hydro "Drainage Point Processing" tool,
// generating one outlet point feature per catchment at its most downstream
// cell—the stream pixel belonging to that catchment's stream link with the
// highest flow accumulation.
//
// Method:
// 1. Derive D8 flow direction (Arc Hydro powers-of-two coding), iterative D8
//    flow accumulation, binary stream grid, and junction-cut stream link IDs
//    (1..N), matching streams.js and streamsegmentation.js. Because each
//    Arc Hydro catchment is defined by a single stream link, CatchmentID,
//    LinkID, and GridCode share the same 1..N identifier.
// 2. Stack [flowAccum, longitude, latitude, streamLink] masked to stream
//    cells and apply a single grouped ee.Reducer.max(3) grouped by streamLink.
//    For every link/catchment, Earth Engine selects the exact pixel with the
//    maximum flow accumulation and returns its coordinates.
// 3. Convert the grouped reduction results into a Point FeatureCollection
//    carrying CatchmentID, LinkID, GridCode, DrainID, and flowAccum, display
//    the points on the map, and print the total drainage point count.

// Default AOI covering a sub-basin of the Mekerra Wadi watershed in
// north-western Algeria, sized for interactive D8 routing at 90 m scale.
var defaultAoi = ee.Geometry.Rectangle([-0.68, 34.82, -0.54, 34.94]);

// Analysis scale (m) used for reductions and outlet extraction.
var ANALYSIS_SCALE_M = 90;

// DEM options (first band used; USGS SRTMGL1 selected by default).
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
    var slope = center.subtract(neighbor).divide(D8_DISTANCES[i]);
    var dirImg = ee.Image.constant(D8_DIRECTIONS[i]).byte();
    var replace = slope.gt(maxSlope).and(slope.gt(0));
    maxSlope = maxSlope.where(replace, slope);
    flowDir = flowDir.where(replace, dirImg);
  }
  return flowDir.rename('flowDirection');
}

// Compute D8 flow accumulation using bounded iterative upstream routing.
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
      var mask = dirNeigh.select(dirBand).eq(D8_INFLOW_DIR[j]);
      contrib = contrib.add(accNeigh.select(accBand).updateMask(mask).unmask(0));
    }
    acc = contrib.add(1).rename('flowAccum');
  }
  return acc.clip(aoi);
}

// Segment a binary stream grid at junctions (2+ upstream stream neighbors)
// and remap to sequential int32 LinkIDs (1..N).
function segmentStreams(flowDir, streams, aoi, scale) {
  var kernel = ee.Kernel.square(1);
  var streamBin = streams.unmask(0).gt(0).byte().rename('stream');
  var streamNeigh = streamBin.neighborhoodToBands(kernel);
  var dirNeigh = flowDir.unmask(0).neighborhoodToBands(kernel);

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

  var junctions = streamBin.eq(1).and(upstreamStreamCount.gte(2));
  var cutStreams = streamBin.eq(1).and(junctions.not()).selfMask();
  var baseLinks = cutStreams
    .connectedComponents(kernel, 1024)
    .select('labels')
    .toInt64();

  // Junction cells inherit the link ID of their downstream stream neighbor.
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

  return ee.Image(ee.Algorithms.If(
    linkCount.gt(0),
    rawLinks.remap(rawKeys, seqIds).toInt32().rename('streamLink'),
    ee.Image(0).toInt32().selfMask().rename('streamLink')
  ));
}

// Extract one drainage point per catchment/link at the stream pixel with the
// highest flow accumulation (the most downstream cell of that reach).
function extractDrainagePoints(links, acc, aoi, scale) {
  // Band order: 0=flowAccum (key to maximize), 1=longitude, 2=latitude,
  // 3=streamLink (group key).
  var outletStack = acc.rename('flowAccum')
    .addBands(ee.Image.pixelLonLat())
    .addBands(links.rename('streamLink'))
    .updateMask(links.gt(0));

  var outletReducer = ee.Reducer.max(3)
    .setOutputs(['flowAccum', 'longitude', 'latitude'])
    .group({
      groupField: 3,
      groupName: 'LinkID'
    });

  var reduced = outletStack.reduceRegion({
    reducer: outletReducer,
    geometry: aoi,
    scale: scale,
    maxPixels: 1e8,
    bestEffort: true
  });

  var groups = ee.List(ee.Algorithms.If(
    reduced.contains('groups'),
    reduced.get('groups'),
    ee.List([])
  ));

  return ee.FeatureCollection(groups.map(function(item) {
    item = ee.Dictionary(item);
    var linkId = ee.Number(item.get('LinkID')).toInt();
    var lon = ee.Number(item.get('longitude'));
    var lat = ee.Number(item.get('latitude'));
    var maxAcc = ee.Number(item.get('flowAccum'));
    return ee.Feature(ee.Geometry.Point([lon, lat]), {
      GridCode: linkId,
      LinkID: linkId,
      CatchmentID: linkId,
      DrainID: linkId,
      flowAccum: maxAcc
    });
  }));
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

// Run drainage point processing, display outlets, and print point count.
function runDrainagePointProcessing() {
  var aoi = getActiveAoi();
  var dem = demList[demSelect.getValue()];
  var streamThresh = thresholdSlider.getValue();
  var accIters = iterSlider.getValue();

  var fdir = D8Algorithm(dem);
  var acc = flowAccumulation(fdir, aoi, accIters);
  var streams = acc.gte(streamThresh).rename('stream');
  var links = segmentStreams(fdir, streams, aoi, ANALYSIS_SCALE_M);
  var drainagePoints = extractDrainagePoints(links, acc, aoi, ANALYSIS_SCALE_M);

  Map.layers().reset();
  Map.centerObject(aoi, 12);
  Map.addLayer(
    acc.log10(),
    {min: 0, max: 4, palette: ['ffffff', 'c6dbef', '6baed6', '08519c']},
    'Flow Accumulation (log10)',
    false
  );
  Map.addLayer(links.randomVisualizer(), {}, 'Stream Links (StrLnk)');
  Map.addLayer(
    drainagePoints.style({
      color: 'ff0000',
      pointSize: 5,
      fillColor: 'ffff00'
    }),
    {},
    'Drainage Points (Catchment Outlets)'
  );
  Map.addLayer(buildAoiOutline(aoi), {palette: ['111111']}, 'AOI Boundary');

  print('Drainage Point Processing summary:');
  print('Number of drainage points:', drainagePoints.size());
  print('Sample drainage points (top 10 by flow accumulation):',
    drainagePoints.sort('flowAccum', false).limit(10));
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
  label: 'Extract Drainage Points',
  onClick: runDrainagePointProcessing
});
var resetBtn = ui.Button({
  label: 'Reset to Default AOI',
  onClick: function() {
    var layers = Map.drawingTools().layers();
    while (layers.length() > 0) {
      layers.remove(layers.get(0));
    }
    runDrainagePointProcessing();
  }
});

var panel = ui.Panel([
  ui.Label('Drainage Point Processing', {fontWeight: 'bold'}),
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
runDrainagePointProcessing();
