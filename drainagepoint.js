// Earth Engine Drainage Point Processing (Arc Hydro DrainagePoint).
//
// Arc Hydro equivalent:
// This script implements the Arc Hydro "Drainage Point Processing" tool,
// generating one outlet point feature per catchment at its most downstream
// cell—the stream pixel belonging to that catchment's stream link with the
// highest flow accumulation.
//
// Working resolution and computation-graph strategy:
// - Working resolution is 90 m: D8 flow direction ('dir') and upstream
//   drainage area ('upa', converted to approximate 90 m upstream cell counts)
//   are derived directly from MERIT Hydro (MERIT/Hydro/v1_0_1) on its fixed
//   north-up EPSG:4326 3-arc-second (~90 m) grid, avoiding the 30 m SRTM
//   resampling and 100-iteration flow-accumulation chain that exceeds Earth
//   Engine's computation-graph limits.
// - Every intermediate raster is clipped to the active AOI and collapsed onto
//   the fixed 90 m grid with .reproject() before connectedComponents and
//   reduceRegion calls so Earth Engine stays well under computation limits.
//
// Method:
// 1. Load conditioned 90 m D8 flow direction and upstream cell count from
//    MERIT Hydro, threshold streams, and compute junction-cut stream link IDs
//    (1..N), matching streamsegmentation.js. Because each Arc Hydro catchment
//    is defined by a single stream link, CatchmentID, LinkID, and GridCode
//    share the same 1..N identifier.
// 2. Stack [flowAccum, longitude, latitude, streamLink] clipped to the AOI
//    and masked to stream cells, then apply a single grouped ee.Reducer.max(3)
//    grouped by streamLink. For every link/catchment, Earth Engine selects the
//    exact pixel with the maximum flow accumulation and returns its
//    coordinates.
// 3. Convert the grouped reduction results into a Point FeatureCollection
//    carrying CatchmentID, LinkID, GridCode, DrainID, and flowAccum, display
//    the points on the map, and print the total drainage point count.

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

  var fdir = merit.select('dir')
    .unmask(0)
    .remap(VALID_DIR_IN, VALID_DIR_OUT, 0)
    .byte()
    .clip(aoi)
    .reproject(workProj)
    .rename('flowDirection');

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

// Segment a binary stream grid at junctions (2+ upstream stream neighbors)
// and remap to sequential int32 LinkIDs (1..N) on the fixed 90 m grid.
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

  var junctions = streamBin.eq(1)
    .and(upstreamStreamCount.gte(2))
    .clip(aoi)
    .reproject(workProj);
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

  // Junction cells inherit the link ID of their downstream stream neighbor.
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

  return ee.Image(ee.Algorithms.If(
    linkCount.gt(0),
    rawLinks.remap(rawKeys, seqIds)
      .toInt32()
      .clip(aoi)
      .reproject(workProj)
      .rename('streamLink'),
    ee.Image(0).toInt32().selfMask().clip(aoi).reproject(workProj).rename('streamLink')
  ));
}

// Extract one drainage point per catchment/link at the stream pixel with the
// highest flow accumulation (the most downstream cell of that reach).
function extractDrainagePoints(links, acc, aoi, workProj, scale) {
  // Band order: 0=flowAccum (key to maximize), 1=longitude, 2=latitude,
  // 3=streamLink (group key).
  var outletStack = acc.clip(aoi).reproject(workProj).rename('flowAccum')
    .addBands(ee.Image.pixelLonLat().clip(aoi).reproject(workProj))
    .addBands(links.clip(aoi).reproject(workProj).rename('streamLink'))
    .updateMask(links.gt(0))
    .clip(aoi);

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
    maxPixels: MAX_PIXELS,
    tileScale: TILE_SCALE,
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

// Run drainage point processing, display outlets, and print point count.
function runDrainagePointProcessing() {
  var aoi = getActiveAoi();
  var streamThresh = thresholdSlider.getValue();

  var hydro = loadMeritHydro(aoi);
  var streams = hydro.acc.gte(streamThresh)
    .clip(aoi)
    .reproject(hydro.proj)
    .rename('stream');
  var links = segmentStreams(hydro.fdir, streams, aoi, hydro.proj, ANALYSIS_SCALE_M);
  var drainagePoints = extractDrainagePoints(links, hydro.acc, aoi, hydro.proj, ANALYSIS_SCALE_M);

  Map.layers().reset();
  Map.centerObject(aoi, 12);
  Map.addLayer(
    hydro.acc.log10(),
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
var thresholdSlider = ui.Slider({
  min: 25,
  max: 2000,
  value: 100,
  step: 25,
  style: {stretch: 'horizontal'}
});
var runBtn = ui.Button({
  label: 'Extract Drainage Points',
  onClick: runDrainagePointProcessing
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
    runDrainagePointProcessing();
  }
});

var panel = ui.Panel([
  ui.Label('Drainage Point Processing', {fontWeight: 'bold'}),
  ui.Label('Hydrography: MERIT Hydro (90 m fixed grid)'),
  ui.Label('Stream threshold (90 m cells):'), thresholdSlider,
  ui.Label('Draw a polygon or rectangle to override the default AOI.'),
  runBtn,
  resetBtn
]);
panel.style().set({position: 'top-right', width: '300px'});
ui.root.add(panel);

// Execute immediately on startup using the default study area.
runDrainagePointProcessing();
