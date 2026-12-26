// Earth Engine Topographic Wetness Index (TWI) tool.
//
// Hydrological meaning of TWI:
// The Topographic Wetness Index (Beven and Kirkby, 1979) quantifies how
// terrain controls steady-state soil moisture accumulation and runoff
// generation:
//   TWI = ln( a / tan(slope) )
// where `a` is the specific catchment area (upslope contributing area per unit
// contour width, m^2/m) and `slope` is the local terrain gradient (radians).
// High TWI values identify flat valley bottoms, floodplains, and convergent
// hollows where water collects and soils saturate easily; low TWI values mark
// steep ridges and convex hilltops that drain rapidly.
//
// Data sources:
// - USGS/SRTMGL1_003 (30 m SRTM DEM) for elevation and local slope.
// - MERIT/Hydro/v1_0_1 (band 'upa', upstream drainage area in km^2) for flow
//   accumulation. While other tools in this repository (e.g. flowacc.js and
//   archydro.js) compute D8 accumulation iteratively from a DEM, MERIT Hydro
//   provides globally consistent, hydrologically conditioned upstream area
//   directly without iteration limits.

// Default AOI covering the Mekerra Wadi watershed region in north-western
// Algeria (lon -0.9 to 0.9, lat 34.6 to 35.9).
var defaultAoi = ee.Geometry.Rectangle([-0.9, 34.6, 0.9, 35.9]);

// Nominal SRTM pixel width (m) used as the unit contour width when converting
// upstream drainage area to specific catchment area.
var PIXEL_SIZE_M = 30;

// Minimum tan(slope) floor to prevent division by zero and infinite TWI values
// on perfectly flat terrain (corresponds to ~0.057 degrees).
var MIN_TAN_SLOPE = 0.001;

// Visualization parameters: dry (tan) to wet (deep blue).
var twiVis = {
  min: 4,
  max: 18,
  palette: ['d8b365', 'f6e8c3', 'c7eae5', '5ab4ac', '01665e', '08306b']
};

// Compute Topographic Wetness Index within the given AOI.
function computeTwi(aoi) {
  // Load 30 m SRTM elevation and preserve its valid-data mask.
  var dem = ee.Image('USGS/SRTMGL1_003').select('elevation');
  var demMask = dem.mask();

  // Derive local terrain slope in degrees, convert to radians, and clamp
  // tan(slope) away from zero so flat pixels remain finite.
  var slopeDeg = ee.Terrain.slope(dem);
  var slopeRad = slopeDeg.multiply(Math.PI / 180);
  var tanSlope = slopeRad.tan().max(MIN_TAN_SLOPE);

  // Load MERIT Hydro upstream catchment area (km^2) and convert to m^2.
  // Floor at one SRTM pixel area (900 m^2) so every valid land cell has a
  // strictly positive specific catchment area before taking the natural log.
  var upaKm2 = ee.Image('MERIT/Hydro/v1_0_1').select('upa');
  var minAreaM2 = PIXEL_SIZE_M * PIXEL_SIZE_M;
  var upaM2 = upaKm2.unmask(0).multiply(1e6).max(minAreaM2);

  // Approximate specific catchment area `a` (m^2 per m of contour width) by
  // dividing upstream drainage area (m^2) by the nominal pixel width (m).
  var specificCatchmentArea = upaM2.divide(PIXEL_SIZE_M);

  // TWI = ln(a / tan(slope)), masked to where SRTM DEM exists and clipped.
  var twi = specificCatchmentArea
    .divide(tanSlope)
    .log()
    .updateMask(demMask)
    .clip(aoi)
    .rename('TWI');

  return twi;
}

// Return the user's drawn geometry if present, otherwise fall back to the
// default Mekerra Wadi AOI.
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

// Build a hollow outline image for the AOI so it does not obscure raster data.
function buildAoiOutline(aoi) {
  return ee.Image().byte().paint({
    featureCollection: ee.FeatureCollection([ee.Feature(aoi)]),
    color: 1,
    width: 2
  });
}

// Run TWI computation, update map layers, and print min/max statistics.
function runTwi() {
  var aoi = getActiveAoi();
  var twi = computeTwi(aoi);

  // Compute min and max TWI over the AOI for inspection in the Console.
  var stats = twi.reduceRegion({
    reducer: ee.Reducer.minMax(),
    geometry: aoi,
    scale: 90,
    maxPixels: 1e9,
    bestEffort: true
  });

  Map.layers().reset();
  Map.centerObject(aoi, 9);
  Map.addLayer(twi, twiVis, 'Topographic Wetness Index (TWI)');
  Map.addLayer(buildAoiOutline(aoi), {palette: ['111111']}, 'AOI Boundary');

  print('TWI min/max over AOI:', stats);
}

// Configure drawing tools so the user can optionally draw a custom AOI.
Map.drawingTools().setShown(true);
Map.drawingTools().setDrawModes(['polygon', 'rectangle']);

// Build UI panel matching the repository's Code Editor tools.
var runBtn = ui.Button({
  label: 'Compute TWI',
  onClick: runTwi
});

var resetBtn = ui.Button({
  label: 'Reset to Default AOI',
  onClick: function() {
    var layers = Map.drawingTools().layers();
    while (layers.length() > 0) {
      layers.remove(layers.get(0));
    }
    runTwi();
  }
});

var panel = ui.Panel([
  ui.Label('Topographic Wetness Index (TWI)', {fontWeight: 'bold'}),
  ui.Label(
    'Draw a polygon or rectangle to override the default Mekerra Wadi AOI, ' +
    'then click Compute TWI.'
  ),
  runBtn,
  resetBtn
]);
panel.style().set({position: 'top-right', width: '280px'});
ui.root.add(panel);

// Execute immediately on startup using the default Mekerra Wadi AOI.
runTwi();
