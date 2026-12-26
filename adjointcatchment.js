// Earth Engine Adjoint Catchment Processing (Arc Hydro AdjointCatchment).
//
// Arc Hydro equivalent:
// This script implements the Arc Hydro "Adjoint Catchment Processing" tool:
// for each local catchment, its adjoint catchment is the union of that
// catchment plus ALL upstream catchments draining through it (representing
// the total cumulative drainage area at that reach's outlet).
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
// Method:
// 1. Load conditioned 90 m D8 flow direction and upstream cell count from
//    MERIT Hydro, threshold streams, compute junction-cut stream link IDs
//    (1..N), and delineate the local catchment grid (same approach as
//    streamsegmentation.js and catchmentgrid.js).
// 2. Vectorize the clipped 90 m local catchment grid into per-catchment
//    polygons.
// 3. Extract downstream link topology (fromLink -> toLink) directly from the
//    D8 flow-direction grid at link outlets: any stream cell whose D8 outflow
//    points to a neighbor carrying a different non-zero link ID defines a
//    directed reach transition.
// 4. Trace each link downstream along the extracted link-transition map for
//    up to MAX_LINK_HOPS steps (cycle-safe) to determine which downstream
//    reaches receive flow from each link, then invert those walks so every
//    link gets the full set of upstream catchment IDs draining through it.
// 5. Dissolve the corresponding local catchment polygons into one merged
//    adjoint catchment polygon per link and compute area in km^2.
//
// IMPORTANT APPROXIMATIONS AND LIMITS:
// 1. Local catchment grid delineation uses bounded-iteration upstream raster
//    propagation at 90 m resolution (default: 50 iterations, ~4.5 km max
//    hillslope path), which can under-fill very long hillslope flow paths or
//    cells draining to inland sinks / AOI boundaries before reaching a stream.
// 2. Downstream topology traversal over the link graph is bounded to
//    MAX_LINK_HOPS (default: 30 reach hops). Basins with more than 30 chained
//    reaches between headwaters and the AOI outlet will truncate upstream
//    aggregation beyond that hop depth.
// 3. Because adjoint catchments overlap spatially (every downstream adjoint
//    catchment contains all upstream catchments), polygons are rendered as
//    outlines with the largest adjoint catchment highlighted for readability.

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

// Maximum number of downstream reach-to-reach hops traced in the link graph.
var MAX_LINK_HOPS = 30;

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

  return {
    links: ee.Image(ee.Algorithms.If(
      linkCount.gt(0),
      rawLinks.remap(rawKeys, seqIds)
        .toInt32()
        .clip(aoi)
        .reproject(workProj)
        .rename('streamLink'),
      ee.Image(0).toInt32().selfMask().clip(aoi).reproject(workProj).rename('streamLink')
    )),
    linkIds: ee.List(ee.Algorithms.If(linkCount.gt(0), seqIds, ee.List([])))
  };
}

// Propagate stream link IDs upstream against the D8 flow direction (bounded).
// Each iteration collapses the lazy computation graph onto the fixed 90 m grid
// with .reproject(workProj).
function delineateCatchmentGrid(flowDir, links, aoi, workProj, iterations) {
  iterations = iterations || DEFAULT_PROP_ITERS;
  var kernel = ee.Kernel.square(1);

  // Precompute an 8-band selector mask (band j = 1 where flowDir points to
  // neighbor j, 0 elsewhere) for compact single-product downstream lookup.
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

    var downstreamLabel = catNeigh
      .multiply(dirMasks)
      .reduce(ee.Reducer.sum())
      .toInt32();

    // Reprojecting each round onto workProj collapses the lazy EE graph.
    catchment = catchment
      .where(catchment.eq(0), downstreamLabel)
      .clip(aoi)
      .reproject(workProj)
      .rename('catchment');
  }

  return catchment.selfMask().clip(aoi).reproject(workProj).rename('catchment');
}

// Extract downstream link transitions (fromLink -> toLink) at link outlets
// and merge each catchment with all upstream catchments draining through it.
function buildAdjointCatchments(flowDir, links, linkIds, catchment, aoi, workProj, scale) {
  var kernel = ee.Kernel.square(1);

  // Step 1: For every stream pixel, inspect the link ID of its downstream
  // D8 neighbor. Where the neighbor has a different positive link ID, record
  // a directed reach transition (fromLink -> toLink).
  var dirMaskBands = [];
  var linkBandNames = [];
  for (var k = 0; k < 8; k++) {
    var dx = D8_OFFSETS[k][0];
    var dy = D8_OFFSETS[k][1];
    linkBandNames.push('streamLink_' + dx + '_' + dy);
    dirMaskBands.push(
      flowDir.eq(D8_DIRECTIONS[k]).toInt32().rename('dir_' + k)
    );
  }
  var dirMasks = ee.Image.cat(dirMaskBands).clip(aoi).reproject(workProj);

  var linkNeigh = links
    .unmask(0)
    .clip(aoi)
    .reproject(workProj)
    .neighborhoodToBands(kernel)
    .select(linkBandNames)
    .unmask(0);
  var downstreamLink = linkNeigh
    .multiply(dirMasks)
    .reduce(ee.Reducer.sum())
    .toInt32()
    .clip(aoi)
    .reproject(workProj);

  var transitionMask = links.unmask(0).gt(0)
    .and(downstreamLink.gt(0))
    .and(links.unmask(0).neq(downstreamLink));

  var edgeImage = links.rename('fromLink')
    .addBands(downstreamLink.rename('toLink'))
    .updateMask(transitionMask)
    .clip(aoi)
    .reproject(workProj);

  var edgeFeatures = edgeImage.sample({
    region: aoi,
    scale: scale,
    geometries: false,
    tileScale: TILE_SCALE
  });

  // Build dictionary mapping each link ID (string) -> downstream link ID (string).
  var edgeList = edgeFeatures.toList(edgeFeatures.size().max(1));
  var nextLinkDict = ee.Dictionary(edgeList.iterate(function(feat, dict) {
    feat = ee.Feature(feat);
    dict = ee.Dictionary(dict);
    var fromKey = ee.Number(feat.get('fromLink')).toInt().format('%d');
    var toVal = ee.Number(feat.get('toLink')).toInt().format('%d');
    return dict.set(fromKey, toVal);
  }, ee.Dictionary({})));

  // Step 2: Walk downstream from each link up to MAX_LINK_HOPS steps.
  // Every link visited along link u's walk receives drainage from u.
  var hopSeq = ee.List.sequence(1, MAX_LINK_HOPS);
  var walkList = linkIds.map(function(id) {
    var startNum = ee.Number(id).toInt();
    var startStr = startNum.format('%d');
    var initState = ee.Dictionary({
      curr: startStr,
      visited: ee.List([startNum])
    });
    var walked = ee.Dictionary(hopSeq.iterate(function(_, state) {
      state = ee.Dictionary(state);
      var curr = ee.String(state.get('curr'));
      var visited = ee.List(state.get('visited'));
      var nextStr = ee.String(nextLinkDict.get(curr, '0'));
      var hasNext = nextStr.compareTo('0').neq(0);
      var nextNum = ee.Number.parse(nextStr).toInt();
      // Membership test kept fully numeric: ee.List.contains() returns a
      // server-side Boolean, which Number.not() rejects; indexOf() returns
      // an ee.Number (-1 when absent), so eq(-1) stays a Number throughout.
      var notSeen = ee.Number(visited.indexOf(nextNum)).eq(-1);
      var shouldStep = hasNext.and(notSeen);
      return ee.Dictionary({
        curr: ee.Algorithms.If(shouldStep, nextStr, '0'),
        visited: ee.Algorithms.If(shouldStep, visited.add(nextNum), visited)
      });
    }, initState));

    return ee.Dictionary({
      linkId: startNum,
      visited: walked.get('visited')
    });
  });

  // Step 3: Vectorize local catchments so upstream sets can be dissolved.
  var catchmentPolys = catchment
    .clip(aoi)
    .reproject(workProj)
    .reduceToVectors({
      geometry: aoi,
      scale: scale,
      geometryType: 'polygon',
      eightConnected: true,
      labelProperty: 'CatchmentID',
      maxPixels: MAX_PIXELS,
      tileScale: TILE_SCALE,
      bestEffort: true
    });

  // Step 4: Invert downstream walks to collect all upstream catchments for
  // each target link, dissolve them into one adjoint polygon, and compute area.
  var adjointFeatures = ee.FeatureCollection(linkIds.map(function(id) {
    var targetId = ee.Number(id).toInt();
    var upstreamIds = walkList.map(function(entry) {
      entry = ee.Dictionary(entry);
      var visited = ee.List(entry.get('visited'));
      return ee.Algorithms.If(visited.contains(targetId), entry.get('linkId'), null);
    }).removeAll([null]);

    var matchingPolys = catchmentPolys.filter(
      ee.Filter.inList('CatchmentID', upstreamIds)
    );
    var mergedGeom = matchingPolys.geometry().dissolve({maxError: scale});
    var areaKm2 = ee.Number(ee.Algorithms.If(
      matchingPolys.size().gt(0),
      mergedGeom.area(scale).divide(1e6),
      0
    ));

    return ee.Feature(mergedGeom, {
      GridCode: targetId,
      LinkID: targetId,
      CatchmentID: targetId,
      upstreamLinkCount: upstreamIds.size(),
      area_km2: areaKm2
    });
  })).filter(ee.Filter.gt('area_km2', 0));

  return {
    adjointCatchments: adjointFeatures,
    catchmentPolys: catchmentPolys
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

// Run adjoint catchment processing, display polygons, and print top 10 areas.
function runAdjointCatchments() {
  var aoi = getActiveAoi();
  var streamThresh = thresholdSlider.getValue();
  var propIters = iterSlider.getValue();

  var hydro = loadMeritHydro(aoi);
  var streams = hydro.acc.gte(streamThresh)
    .clip(aoi)
    .reproject(hydro.proj)
    .rename('stream');
  var seg = segmentStreams(hydro.fdir, streams, aoi, hydro.proj, ANALYSIS_SCALE_M);
  var catchment = delineateCatchmentGrid(hydro.fdir, seg.links, aoi, hydro.proj, propIters);
  var result = buildAdjointCatchments(
    hydro.fdir,
    seg.links,
    seg.linkIds,
    catchment,
    aoi,
    hydro.proj,
    ANALYSIS_SCALE_M
  );

  var adjointCatchments = result.adjointCatchments;
  var top10 = adjointCatchments.sort('area_km2', false).limit(10);
  var largestOne = top10.limit(1);

  // Build concise summary records for the 10 largest adjoint catchments.
  var top10Summary = top10.toList(top10.size().max(1)).map(function(feat) {
    feat = ee.Feature(feat);
    return ee.Dictionary({
      LinkID: feat.get('LinkID'),
      upstreamLinkCount: feat.get('upstreamLinkCount'),
      area_km2: ee.Number(feat.get('area_km2')).multiply(1000).round().divide(1000)
    });
  });

  Map.layers().reset();
  Map.centerObject(aoi, 12);
  Map.addLayer(catchment.randomVisualizer(), {}, 'Local Catchment Grid', false);
  Map.addLayer(
    largestOne.style({color: 'ff6600', fillColor: 'ff660044', width: 2}),
    {},
    'Largest Adjoint Catchment'
  );
  Map.addLayer(
    adjointCatchments.style({color: '7a0177', fillColor: '00000000', width: 1}),
    {},
    'Adjoint Catchments (all outlines)'
  );
  Map.addLayer(
    seg.links.selfMask(),
    {palette: ['0000ff']},
    'Stream Links'
  );
  Map.addLayer(buildAoiOutline(aoi), {palette: ['111111']}, 'AOI Boundary');

  print('Adjoint Catchment Processing summary:');
  print('Total adjoint catchments:', adjointCatchments.size());
  print('Largest 10 adjoint catchments (area in km^2):', top10Summary);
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
  label: 'Build Adjoint Catchments',
  onClick: runAdjointCatchments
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
    runAdjointCatchments();
  }
});

var panel = ui.Panel([
  ui.Label('Adjoint Catchment Processing', {fontWeight: 'bold'}),
  ui.Label('Hydrography: MERIT Hydro (90 m fixed grid)'),
  ui.Label('Stream threshold (90 m cells):'), thresholdSlider,
  ui.Label('Catchment propagation iterations:'), iterSlider,
  ui.Label('Draw a polygon or rectangle to override the default AOI.'),
  runBtn,
  resetBtn
]);
panel.style().set({position: 'top-right', width: '300px'});
ui.root.add(panel);

// Execute immediately on startup using the default study area.
runAdjointCatchments();
