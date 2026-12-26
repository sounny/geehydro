// Earth Engine Stream Power Index (SPI) tool.
//
// Hydrological meaning of SPI:
// The Stream Power Index (Moore et al., 1991) measures the erosive power of
// concentrated surface runoff as a function of upslope flow accumulation and
// local terrain gradient:
//   SPI = ln( (Ac + eps) * tan(slope) )
// following Djoukbala et al. (2026, GeoHazards 7(4), 117), where `Ac` is flow
// accumulation, `eps = 1e-5` prevents ln(0) on headwater cells with zero
// upstream accumulation, and `slope` is local terrain slope in radians.
// High positive SPI values mark steep, convergent channels and hillslope
// hollows prone to incision, gully erosion, and rapid sediment transport;
// low or negative SPI values mark flat ridges, divides, and low-energy
// depositional areas.
//
// Data sources and flow-accumulation approximation:
// - USGS/SRTMGL1_003 (30 m SRTM DEM) for elevation and slope.
// - MERIT/Hydro/v1_0_1 (band 'upa', upstream drainage area in km^2) as a
//   direct, hydrologically conditioned proxy for D8 flow accumulation.
//   Approximation: ArcGIS D8 flow accumulation counts strictly upstream cells
//   starting at 0 on drainage divides. Here we convert MERIT Hydro 'upa'
//   (native ~90 m, cell area ~8,100 m^2) to an approximate per-pixel upstream
//   cell count via max(0, upa_m2 / 8100 - 1). Subtracting 1 aligns headwater
//   cells with Ac = 0 so the eps term behaves as in Djoukbala et al. (2026)
//   and reproduces negative-to-positive SPI ranges across divides and channels.

// Default AOI covering the Mekerra Wadi watershed region in north-western
// Algeria (lon -0.9 to 0.9, lat 34.6 to 35.9).
var defaultAoi = ee.Geometry.Rectangle([-0.9, 34.6, 0.9, 35.9]);

// Small offset added to flow accumulation before taking the natural log,
// matching Djoukbala et al. (2026).
var SPI_EPS = 1e-5;

// Nominal MERIT Hydro 3-arc-second pixel size (m) and cell area (m^2) used to
// convert upstream drainage area (km^2) into a per-pixel accumulation proxy.
var MERIT_PIXEL_SIZE_M = 90;
var MERIT_CELL_AREA_M2 = MERIT_PIXEL_SIZE_M * MERIT_PIXEL_SIZE_M;

// Minimum tan(slope) floor to prevent ln(0) infinities on perfectly flat cells.
var MIN_TAN_SLOPE = 0.001;

// Visualization parameters: low/depositional (blue) to high/erosive (red).
var spiVis = {
  min: -10,
  max: 6,
  palette: ['2b83ba', 'abdda4', 'ffffbf', 'fdae61', 'd7191c', '7a0177']
};

// Compute Stream Power Index within the given AOI.
function computeSpi(aoi) {
  // Load 30 m SRTM elevation and preserve its valid-data mask.
  var dem = ee.Image('USGS/SRTMGL1_003').select('elevation');
  var demMask = dem.mask();

  // Derive slope in degrees, convert to radians, and guard tan(slope) against
  // exact zero so perfectly flat areas do not yield -Infinity in ln().
  var slopeDeg = ee.Terrain.slope(dem);
  var slopeRad = slopeDeg.multiply(Math.PI / 180);
  var tanSlope = slopeRad.tan().max(MIN_TAN_SLOPE);

  // Convert MERIT Hydro upstream drainage area (km^2) to a per-pixel upstream
  // cell-count proxy (Ac >= 0, with headwater pixels approximating Ac = 0).
  var upaKm2 = ee.Image('MERIT/Hydro/v1_0_1').select('upa');
  var flowAccProxy = upaKm2
    .unmask(0)
    .multiply(1e6)
    .divide(MERIT_CELL_AREA_M2)
    .subtract(1)
    .max(0);

  // SPI = ln( (Ac + eps) * tan(slope) ), masked to where SRTM DEM exists.
  var spi = flowAccProxy
    .add(SPI_EPS)
    .multiply(tanSlope)
    .log()
    .updateMask(demMask)
    .clip(aoi)
    .rename('SPI');

  return spi;
}

// Return the user's drawn geometry if present, otherwise fall back to the
// default Mekerra Wadi AOI.
function getActiveAoi() {
  // The drawing-tools API surface varies between Code Editor versions, so
  // every access is guarded: any failure falls back to the default AOI
  // instead of stopping the script.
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
    // No usable drawn geometry: fall through to the default AOI.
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

// Run SPI computation, update map layers, and print min/max statistics.
function runSpi() {
  var aoi = getActiveAoi();
  var spi = computeSpi(aoi);

  // Compute min and max SPI over the AOI for inspection in the Console.
  var stats = spi.reduceRegion({
    reducer: ee.Reducer.minMax(),
    geometry: aoi,
    scale: 90,
    maxPixels: 1e9,
    bestEffort: true
  });

  Map.layers().reset();
  Map.centerObject(aoi, 9);
  Map.addLayer(spi, spiVis, 'Stream Power Index (SPI)');
  Map.addLayer(buildAoiOutline(aoi), {palette: ['111111']}, 'AOI Boundary');

  print('SPI min/max over AOI:', stats);
}

// Configure drawing tools so the user can optionally draw a custom AOI.
Map.drawingTools().setShown(true);
Map.drawingTools().setDrawModes(['polygon', 'rectangle']);

// Build UI panel matching the repository's Code Editor tools.
var runBtn = ui.Button({
  label: 'Compute SPI',
  onClick: runSpi
});

var resetBtn = ui.Button({
  label: 'Reset to Default AOI',
  onClick: function() {
    var layers = Map.drawingTools().layers();
    while (layers.length() > 0) {
      layers.remove(layers.get(0));
    }
    runSpi();
  }
});

var panel = ui.Panel([
  ui.Label('Stream Power Index (SPI)', {fontWeight: 'bold'}),
  ui.Label(
    'Draw a polygon or rectangle to override the default Mekerra Wadi AOI, ' +
    'then click Compute SPI.'
  ),
  runBtn,
  resetBtn
]);
panel.style().set({position: 'top-right', width: '280px'});
ui.root.add(panel);

// Execute immediately on startup using the default Mekerra Wadi AOI.
runSpi();
