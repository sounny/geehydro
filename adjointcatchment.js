// Earth Engine Adjoint Catchment Processing (Arc Hydro AdjointCatchment).
//
// Arc Hydro equivalent:
// This script implements the Arc Hydro "Adjoint Catchment Processing" tool:
// for each local catchment, its adjoint catchment is the union of that
// catchment plus ALL upstream catchments draining through it (representing
// the total cumulative drainage area at that reach's outlet).
//
// Method:
// 1. Derive D8 flow direction (Arc Hydro powers-of-two coding), iterative D8
//    flow accumulation, binary stream grid, junction-cut stream link IDs
//    (1..N), and local catchment grid (same approach as streams.js,
//    streamsegmentation.js, and catchmentgrid.js).
// 2. Vectorize the local catchment grid into per-catchment polygons.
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
//    propagation (default: 100 iterations), which can under-fill very long
//    hillslope flow paths or cells trapped by unresolved DEM pits.
// 2. Downstream topology traversal over the link graph is bounded to
//    MAX_LINK_HOPS (default: 30 reach hops). Basins with more than 30 chained
//    reaches between headwaters and the AOI outlet will truncate upstream
//    aggregation beyond that hop depth.
// 3. Because adjoint catchments overlap spatially (every downstream adjoint
//    catchment contains all upstream catchments), polygons are rendered as
//    outlines with the largest adjoint catchment highlighted for readability.

// Default AOI covering a sub-basin of the Mekerra Wadi watershed in
// north-western Algeria, sized for interactive D8 routing at 90 m scale.
var defaultAoi = ee.Geometry.Rectangle([-0.68, 34.82, -0.54, 34.94]);

// Analysis scale (m) used for reductions and vectorization.
var ANALYSIS_SCALE_M = 90;

// Maximum number of downstream reach-to-reach hops traced in the link graph.
var MAX_LINK_HOPS = 30;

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

  return {
    links: ee.Image(ee.Algorithms.If(
      linkCount.gt(0),
      rawLinks.remap(rawKeys, seqIds).toInt32().rename('streamLink'),
      ee.Image(0).toInt32().selfMask().rename('streamLink')
    )),
    linkIds: ee.List(ee.Algorithms.If(linkCount.gt(0), seqIds, ee.List([])))
  };
}

// Propagate stream link IDs upstream against the D8 flow direction (bounded).
function delineateCatchmentGrid(flowDir, links, aoi, iterations) {
  iterations = iterations || 100;
  var catchment = links.unmask(0).toInt32().rename('catchment');
  var kernel = ee.Kernel.square(1);

  for (var step = 0; step < iterations; step++) {
    var catNeigh = catchment.neighborhoodToBands(kernel);
    var downstreamLabel = ee.Image(0).toInt32();

    for (var j = 0; j < 8; j++) {
      var row = D8_OFFSETS[j][0];
      var col = D8_OFFSETS[j][1];
      var catBand = 'catchment_' + row + '_' + col;
      var drainsToNeighbor = flowDir.eq(D8_DIRECTIONS[j]);
      var neighborLabel = catNeigh.select(catBand).unmask(0);
      downstreamLabel = downstreamLabel.where(
        drainsToNeighbor.and(neighborLabel.gt(0)),
        neighborLabel
      );
    }

    catchment = catchment
      .where(catchment.eq(0).and(downstreamLabel.gt(0)), downstreamLabel)
      .rename('catchment');
  }

  return catchment.selfMask().clip(aoi).rename('catchment');
}

// Extract downstream link transitions (fromLink -> toLink) at link outlets
// and merge each catchment with all upstream catchments draining through it.
function buildAdjointCatchments(flowDir, links, linkIds, catchment, aoi, scale) {
  var kernel = ee.Kernel.square(1);

  // Step 1: For every stream pixel, inspect the link ID of its downstream
  // D8 neighbor. Where the neighbor has a different positive link ID, record
  // a directed reach transition (fromLink -> toLink).
  var linkNeigh = links.unmask(0).neighborhoodToBands(kernel);
  var downstreamLink = ee.Image(0).toInt32();
  for (var k = 0; k < 8; k++) {
    var row = D8_OFFSETS[k][0];
    var col = D8_OFFSETS[k][1];
    var linkBand = 'streamLink_' + row + '_' + col;
    var drainsToNeighbor = flowDir.eq(D8_DIRECTIONS[k]);
    var neighborLink = linkNeigh.select(linkBand).unmask(0);
    downstreamLink = downstreamLink.where(
      drainsToNeighbor.and(neighborLink.gt(0)),
      neighborLink
    );
  }

  var transitionMask = links.unmask(0).gt(0)
    .and(downstreamLink.gt(0))
    .and(links.unmask(0).neq(downstreamLink));

  var edgeImage = links.rename('fromLink')
    .addBands(downstreamLink.rename('toLink'))
    .updateMask(transitionMask);

  var edgeFeatures = edgeImage.sample({
    region: aoi,
    scale: scale,
    geometries: false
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
      var notSeen = visited.contains(nextNum).not();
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
  var catchmentPolys = catchment.reduceToVectors({
    geometry: aoi,
    scale: scale,
    geometryType: 'polygon',
    eightConnected: true,
    labelProperty: 'CatchmentID',
    maxPixels: 1e8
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

// Run adjoint catchment processing, display polygons, and print top 10 areas.
function runAdjointCatchments() {
  var aoi = getActiveAoi();
  var dem = demList[demSelect.getValue()];
  var streamThresh = thresholdSlider.getValue();
  var propIters = iterSlider.getValue();

  var fdir = D8Algorithm(dem);
  var acc = flowAccumulation(fdir, aoi, propIters);
  var streams = acc.gte(streamThresh).rename('stream');
  var seg = segmentStreams(fdir, streams, aoi, ANALYSIS_SCALE_M);
  var catchment = delineateCatchmentGrid(fdir, seg.links, aoi, propIters);
  var result = buildAdjointCatchments(
    fdir,
    seg.links,
    seg.linkIds,
    catchment,
    aoi,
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
  label: 'Build Adjoint Catchments',
  onClick: runAdjointCatchments
});
var resetBtn = ui.Button({
  label: 'Reset to Default AOI',
  onClick: function() {
    var layers = Map.drawingTools().layers();
    while (layers.length() > 0) {
      layers.remove(layers.get(0));
    }
    runAdjointCatchments();
  }
});

var panel = ui.Panel([
  ui.Label('Adjoint Catchment Processing', {fontWeight: 'bold'}),
  ui.Label('Select DEM:'), demSelect,
  ui.Label('Stream threshold (cells):'), thresholdSlider,
  ui.Label('Catchment propagation iterations:'), iterSlider,
  ui.Label('Draw a polygon or rectangle to override the default AOI.'),
  runBtn,
  resetBtn
]);
panel.style().set({position: 'top-right', width: '300px'});
ui.root.add(panel);

// Execute immediately on startup using the default study area.
runAdjointCatchments();
