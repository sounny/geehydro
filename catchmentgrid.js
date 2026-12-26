// Earth Engine Catchment Grid Delineation (Arc Hydro Cat equivalent).
//
// Arc Hydro equivalent:
// This script implements the Arc Hydro "Catchment Grid Delineation" tool
// (Cat), assigning every hillslope cell the unique link ID of the stream
// reach it drains into.
//
// Working resolution and computation-graph strategy:
// - Working resolution is 90 m: D8 flow direction ('dir') and upstream
//   drainage area ('upa', converted to approximate 90 m upstream cell counts)
//   are derived directly from MERIT Hydro (MERIT/Hydro/v1_0_1) on its fixed
//   north-up EPSG:4326 3-arc-second (~90 m) grid, removing the 30 m SRTM
//   resampling and iterative flow-accumulation graph that exceeded Earth
//   Engine's computation limits.
// - Every intermediate raster is clipped to the active AOI before expensive
//   operations, and each round of the upstream catchment propagation loop
//   ends with .reproject() onto the fixed 90 m grid to collapse the lazy
//   computation graph (default: 50 iterations).
//
// Method and approximation limits:
// 1. Load conditioned 90 m D8 flow direction (Arc Hydro powers-of-two coding)
//    and upstream cell count from MERIT Hydro, threshold streams, and compute
//    junction-cut stream link IDs (same approach as streamsegmentation.js).
// 2. Seed the catchment raster with stream cells carrying their link ID.
// 3. Iteratively propagate link IDs UPSTREAM against the D8 flow direction
//    for a bounded number of iterations (default: 50). On each iteration,
//    every unlabeled cell reads the label of its single downstream neighbor
//    (selected via precomputed 8-band D8 direction masks) and adopts that
//    neighbor's catchment ID if present, then collapses the graph onto the
//    fixed 90 m grid with .reproject(). Stream seed cells and already-labeled
//    cells are never overwritten, so each hillslope cell inherits the ID of
//    the first stream link it reaches.
//
// IMPORTANT APPROXIMATION:
// Bounded-iteration upstream propagation is an approximation of the exact
// Arc Hydro D8 catchment trace. Because labels advance by at most 1 pixel per
// iteration (90 m per step), very long hillslope flow paths exceeding the
// iteration limit (e.g., >50 pixels / ~4.5 km from stream to divide at the
// default setting) remain unlabeled (under-filled). Cells exiting the AOI
// boundary or draining into an inland sink before intersecting a stream cell
// also remain unlabeled.

// Default AOI covering a small sub-basin of the Mekerra Wadi watershed in
// north-western Algeria (~0.14 x 0.12 deg), sized for interactive 90 m routing.
var defaultAoi = ee.Geometry.Rectangle([-0.68, 34.82, -0.54, 34.94]);

// Fixed 90 m working resolution and Earth Engine aggregation safeguards.
var ANALYSIS_SCALE_M = 90;
var MERIT_CELL_AREA_M2 = ANALYSIS_SCALE_M * ANALYSIS_SCALE_M;
var DEFAULT_PROP_ITERS = 50;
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

// Propagate stream link IDs upstream against the D8 flow direction to assign
// every hillslope cell to the stream link it drains into. Each iteration
// collapses the lazy computation graph onto the fixed 90 m grid with
// .reproject(workProj).
function delineateCatchmentGrid(flowDir, links, aoi, workProj, iterations) {
  iterations = iterations || DEFAULT_PROP_ITERS;
  var kernel = ee.Kernel.square(1);

  // Precompute an 8-band selector mask (band j = 1 where flowDir points to
  // neighbor j, 0 elsewhere) so each round picks the downstream neighbor
  // via one elementwise product and sum instead of 8 chained .where() calls.
  var dirMaskBands = [];
  var neighborBandNames = [];
  for (var j = 0; j < 8; j++) {
    var dx = D8_OFFSETS[j][0];
    var dy = D8_OFFSETS[j][1];
    neighborBandNames.push('catchment_' + dx + '_' + dy);
    dirMaskBands.push(
      flowDir.eq(D8_DIRECTIONS[j]).toInt32().rename('dir_' + j)
    );
  }
  var dirMasks = ee.Image.cat(dirMaskBands).clip(aoi).reproject(workProj);

  // Seed cells: stream pixels start with their link ID; hillslopes start at 0.
  var catchment = links
    .unmask(0)
    .toInt32()
    .clip(aoi)
    .reproject(workProj)
    .rename('catchment');

  for (var step = 0; step < iterations; step++) {
    var catNeigh = catchment
      .neighborhoodToBands(kernel)
      .select(neighborBandNames)
      .unmask(0);

    // Each cell has at most one active D8 outflow direction, so the band sum
    // returns the downstream neighbor's catchment ID (or 0 if unlabeled).
    var downstreamLabel = catNeigh
      .multiply(dirMasks)
      .reduce(ee.Reducer.sum())
      .toInt32();

    // Only fill currently unlabeled cells so stream seeds and already-assigned
    // upstream cells keep the link ID of the first stream reach they reach.
    // Reprojecting each round onto workProj collapses the lazy EE graph.
    catchment = catchment
      .where(catchment.eq(0), downstreamLabel)
      .clip(aoi)
      .reproject(workProj)
      .rename('catchment');
  }

  return catchment.selfMask().clip(aoi).reproject(workProj).rename('catchment');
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

// Run catchment grid delineation, add layers, and print catchment count.
function runCatchmentGrid() {
  var aoi = getActiveAoi();
  var streamThresh = thresholdSlider.getValue();
  var propIters = iterSlider.getValue();

  var hydro = loadMeritHydro(aoi);
  var streams = hydro.acc.gte(streamThresh)
    .clip(aoi)
    .reproject(hydro.proj)
    .rename('stream');
  var links = segmentStreams(hydro.fdir, streams, aoi, hydro.proj, ANALYSIS_SCALE_M);
  var catchment = delineateCatchmentGrid(hydro.fdir, links, aoi, hydro.proj, propIters);

  // Count distinct catchment IDs assigned within the study area.
  var rawCount = catchment.reduceRegion({
    reducer: ee.Reducer.countDistinct(),
    geometry: aoi,
    scale: ANALYSIS_SCALE_M,
    maxPixels: MAX_PIXELS,
    tileScale: TILE_SCALE,
    bestEffort: true
  }).get('catchment');
  var catchmentCount = ee.Number(ee.Algorithms.If(rawCount, rawCount, 0));

  Map.layers().reset();
  Map.centerObject(aoi, 12);
  Map.addLayer(catchment.randomVisualizer(), {}, 'Catchment Grid (Cat)');
  Map.addLayer(
    links.selfMask(),
    {palette: ['00008b']},
    'Stream Links'
  );
  Map.addLayer(buildAoiOutline(aoi), {palette: ['111111']}, 'AOI Boundary');

  print('Catchment Grid Delineation (Cat) summary:');
  print('Propagation iterations (bounded):', propIters);
  print('Number of catchments:', catchmentCount);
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
var iterSlider = ui.Slider({
  min: 10,
  max: 100,
  value: DEFAULT_PROP_ITERS,
  step: 10,
  style: {stretch: 'horizontal'}
});
var runBtn = ui.Button({
  label: 'Delineate Catchment Grid',
  onClick: runCatchmentGrid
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
    runCatchmentGrid();
  }
});

var panel = ui.Panel([
  ui.Label('Catchment Grid Delineation (Cat)', {fontWeight: 'bold'}),
  ui.Label('Hydrography: MERIT Hydro (90 m fixed grid)'),
  ui.Label('Stream threshold (90 m cells):'), thresholdSlider,
  ui.Label('Upstream propagation iterations:'), iterSlider,
  ui.Label('Draw a polygon or rectangle to override the default AOI.'),
  runBtn,
  resetBtn
]);
panel.style().set({position: 'top-right', width: '300px'});
ui.root.add(panel);

// Execute immediately on startup using the default study area.
runCatchmentGrid();
