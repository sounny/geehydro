// Earth Engine Drainage Line Processing (Arc Hydro DrainageLine equivalent).
//
// Arc Hydro equivalent:
// This script implements the Arc Hydro "Drainage Line Processing" tool,
// converting the segmented stream link grid (StrLnk) into vector line
// features: one LineString feature per stream link, each carrying its link
// identifier as both GridCode and LinkID.
//
// Working resolution and computation-graph strategy:
// - Working resolution is 90 m: D8 flow direction ('dir') and upstream
//   drainage area ('upa', converted to approximate 90 m upstream cell counts)
//   are derived directly from MERIT Hydro (MERIT/Hydro/v1_0_1) on its fixed
//   north-up EPSG:4326 3-arc-second (~90 m) grid, avoiding the 30 m SRTM
//   resampling and 100-iteration flow-accumulation chain that exceeds Earth
//   Engine's computation-graph limits.
// - Every intermediate raster is clipped to the active AOI and collapsed onto
//   the fixed 90 m grid with .reproject() before connectedComponents,
//   reduceRegion, reduceToVectors, and a single AOI-wide stream pixel sample
//   (avoiding per-link nested .sample() calls inside map).
//
// Method:
// 1. Load conditioned 90 m D8 flow direction and upstream cell count from
//    MERIT Hydro, threshold streams, and compute junction-cut stream link IDs
//    (same approach as streamsegmentation.js).
// 2. Run reduceToVectors on the clipped 90 m stream link grid to obtain each
//    link's spatial footprint and LinkID inside the study area.
// 3. Because Earth Engine's reduceToVectors only outputs polygon, bounding-
//    box, or centroid geometries (not polylines), sample all stream pixel
//    centers across the AOI once, group by LinkID, sort each link's vertices
//    by ascending flow accumulation (upstream-to-downstream), and connect
//    them into a single LineString per link.
// 4. Keep only line geometries (filtering out any single-pixel reaches that
//    cannot form a 2-vertex LineString) and print the feature count.
//
// Scope note:
// Arc Hydro's full Drainage Line Processing tool also builds downstream
// network topology attributes (FromNode, ToNode, NextDownID, and HydroID)
// ordered downstream into DrainageLine records. This script produces the
// vectorized drainage lines with GridCode/LinkID only and does not build
// FromNode/ToNode network records.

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

// Convert the clipped 90 m stream link grid to one LineString feature per
// link, retaining only valid line geometries with GridCode and LinkID.
function buildDrainageLines(links, acc, aoi, workProj, scale) {
  var clippedLinks = links.clip(aoi).reproject(workProj);

  // Step 1: Vectorize the clipped link grid to obtain per-link footprints.
  var linkVectors = clippedLinks.reduceToVectors({
    geometry: aoi,
    scale: scale,
    geometryType: 'polygon',
    eightConnected: true,
    labelProperty: 'LinkID',
    maxPixels: MAX_PIXELS,
    tileScale: TILE_SCALE,
    bestEffort: true
  });

  // Distinct LinkIDs guarantee at most one output feature per stream link.
  var linkIds = linkVectors.aggregate_array('LinkID').distinct();

  // Step 2: Sample all stream pixel centers once across the AOI with lon/lat,
  // flow accumulation, and LinkID rather than running N separate .sample()
  // aggregations inside map.
  var allStreamPts = ee.Image.pixelLonLat()
    .clip(aoi)
    .reproject(workProj)
    .addBands(acc.clip(aoi).reproject(workProj).rename('flowAccum'))
    .addBands(clippedLinks.rename('LinkID'))
    .updateMask(clippedLinks.gt(0))
    .clip(aoi)
    .sample({
      region: aoi,
      scale: scale,
      geometries: false,
      tileScale: TILE_SCALE
    });

  // Step 3: For each link, filter its sampled stream pixels, order vertices by
  // ascending flow accumulation (head-to-outlet), and assemble a LineString.
  var rawLines = ee.FeatureCollection(linkIds.map(function(id) {
    var linkId = ee.Number(id).toInt();
    var pts = allStreamPts
      .filter(ee.Filter.eq('LinkID', linkId))
      .sort('flowAccum');

    var ptList = pts.toList(pts.size().max(1));
    var coords = ptList.map(function(feat) {
      feat = ee.Feature(feat);
      return ee.List([feat.get('longitude'), feat.get('latitude')]);
    });

    var hasLine = coords.size().gte(2);
    var fallbackGeom = linkVectors
      .filter(ee.Filter.eq('LinkID', linkId))
      .geometry()
      .centroid(scale);
    var geom = ee.Geometry(ee.Algorithms.If(
      hasLine,
      ee.Geometry.LineString(coords),
      fallbackGeom
    ));

    return ee.Feature(geom, {
      GridCode: linkId,
      LinkID: linkId,
      vertexCount: coords.size(),
      length_m: ee.Algorithms.If(hasLine, geom.length(scale), 0),
      geomType: geom.type()
    });
  }));

  // Step 4: Keep only genuine line geometries (exclude 1-pixel reaches).
  return rawLines.filter(
    ee.Filter.inList('geomType', ['LineString', 'MultiLineString'])
  );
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

// Run drainage line vectorization, add layers, and print feature count.
function runDrainageLineProcessing() {
  var aoi = getActiveAoi();
  var streamThresh = thresholdSlider.getValue();

  var hydro = loadMeritHydro(aoi);
  var streams = hydro.acc.gte(streamThresh)
    .clip(aoi)
    .reproject(hydro.proj)
    .rename('stream');
  var links = segmentStreams(hydro.fdir, streams, aoi, hydro.proj, ANALYSIS_SCALE_M);
  var drainageLines = buildDrainageLines(links, hydro.acc, aoi, hydro.proj, ANALYSIS_SCALE_M);

  Map.layers().reset();
  Map.centerObject(aoi, 12);
  Map.addLayer(links.randomVisualizer(), {}, 'Stream Links (raster)', false);
  Map.addLayer(
    drainageLines.style({color: '00bfff', width: 2}),
    {},
    'Drainage Lines (vector)'
  );
  Map.addLayer(buildAoiOutline(aoi), {palette: ['111111']}, 'AOI Boundary');

  print('Drainage Line Processing summary:');
  print('Number of drainage line features:', drainageLines.size());
  print('Sample drainage line features (first 10):', drainageLines.limit(10));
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
  label: 'Generate Drainage Lines',
  onClick: runDrainageLineProcessing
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
    runDrainageLineProcessing();
  }
});

var panel = ui.Panel([
  ui.Label('Drainage Line Processing', {fontWeight: 'bold'}),
  ui.Label('Hydrography: MERIT Hydro (90 m fixed grid)'),
  ui.Label('Stream threshold (90 m cells):'), thresholdSlider,
  ui.Label('Draw a polygon or rectangle to override the default AOI.'),
  runBtn,
  resetBtn
]);
panel.style().set({position: 'top-right', width: '300px'});
ui.root.add(panel);

// Execute immediately on startup using the default study area.
runDrainageLineProcessing();
