// Earth Engine AHP Flood Susceptibility Mapping Tool (Mekerra Wadi Watershed).
//
// Reference:
// Djoukbala, O., Djerbouai, S., Harkat, S., Milentijevic, N., and
// Valjarevic, A. (2026). Spatial Assessment of Flood Susceptibility Using
// Remote Sensing and AHP-Based Multi-Criteria Analysis: A Case Study of the
// Mekerra Wadi Watershed (Algeria). GeoHazards, 7(4), 117.
// DOI: 10.3390/geohazards7040117
//
// This script is a Google Earth Engine replication of the paper's ArcGIS
// weighted-overlay workflow. It combines ten reclassified flood conditioning
// factors (scores 1 = very low to 5 = very high) using the published AHP
// weights from Table 4 (summing to 1.000), produces a continuous Flood
// Susceptibility Index (FSI) and a five-class susceptibility map, and reports
// class areas in km^2 and percent over the AOI.

// Default AOI covering the Mekerra Wadi watershed area in north-western
// Algeria (lon -0.9 to 0.9, lat 34.6 to 35.9).
var defaultAoi = ee.Geometry.Rectangle([-0.9, 34.6, 0.9, 35.9]);

// Exact AHP weights from Djoukbala et al. (2026), Table 4 (sum = 1.000).
var AHP_WEIGHTS = {
  elevation: 0.191,
  distStreams: 0.175,
  precip: 0.134,
  slope: 0.130,
  twi: 0.127,
  drainageDensity: 0.064,
  ndvi: 0.052,
  lulc: 0.052,
  spi: 0.050,
  soil: 0.025
};

// Hydrology constants shared with twi.js and spi.js.
var SRTM_PIXEL_SIZE_M = 30;
var MERIT_PIXEL_SIZE_M = 90;
var MERIT_CELL_AREA_M2 = MERIT_PIXEL_SIZE_M * MERIT_PIXEL_SIZE_M;
var MIN_TAN_SLOPE = 0.001;
var SPI_EPS = 1e-5;

// Drainage network extraction threshold on MERIT Hydro upstream area (km^2).
// Cells with upa >= 1.0 km^2 are treated as permanent/ephemeral stream channels
// for both drainage density and Euclidean distance to streams.
var STREAM_UPA_THRESHOLD_KM2 = 1.0;

// Five-color susceptibility palette (green = Very Low to red = Very High).
var SUSC_PALETTE = ['1a9641', 'a6d96a', 'ffffbf', 'fdae61', 'd7191c'];

// Cloud-mask and scale Landsat 8/9 Collection 2 Level-2 surface reflectance
// bands (SR_B4 red, SR_B5 NIR) before computing NDVI.
function prepLandsatSr(image) {
  var qa = image.select('QA_PIXEL');
  // Exclude pixels flagged as Cloud (bit 3) or Cloud Shadow (bit 4).
  var clearMask = qa.bitwiseAnd(1 << 3).eq(0)
    .and(qa.bitwiseAnd(1 << 4).eq(0));
  var optical = image.select(['SR_B4', 'SR_B5'])
    .multiply(0.0000275)
    .add(-0.2);
  return optical.updateMask(clearMask);
}

// Compute all 10 conditioning factors, reclassify each to 1..5 using Table 4
// breaks, and combine them into the continuous FSI and 5-class map.
function computeFloodSusceptibility(aoi) {
  // -------------------------------------------------------------------------
  // 1. Elevation (weight: 0.191) and 2. Slope (weight: 0.130)
  //    Source: USGS/SRTMGL1_003 (30 m SRTM DEM).
  // -------------------------------------------------------------------------
  var dem = ee.Image('USGS/SRTMGL1_003').select('elevation');
  var demMask = dem.mask();
  var slopeDeg = ee.Terrain.slope(dem);
  var slopeRad = slopeDeg.multiply(Math.PI / 180);
  var tanSlope = slopeRad.tan().max(MIN_TAN_SLOPE);

  // Elevation (m): <=629 (incl. <365) -> 5, 629-821 -> 4, 821-1036 -> 3,
  // 1036-1201 -> 2, >1201 -> 1. Lower terrain concentrates floodwater.
  var elevScore = ee.Image(5)
    .where(dem.gt(629), 4)
    .where(dem.gt(821), 3)
    .where(dem.gt(1036), 2)
    .where(dem.gt(1201), 1)
    .updateMask(demMask)
    .rename('elev_score');

  // Slope (deg): 0-5 -> 5, 5-10 -> 4, 10-20 -> 3, 20-30 -> 2, >30 -> 1.
  // Flatter slopes slow drainage and promote ponding/inundation.
  var slopeScore = ee.Image(5)
    .where(slopeDeg.gt(5), 4)
    .where(slopeDeg.gt(10), 3)
    .where(slopeDeg.gt(20), 2)
    .where(slopeDeg.gt(30), 1)
    .updateMask(demMask)
    .rename('slope_score');

  // -------------------------------------------------------------------------
  // 3. Precipitation (weight: 0.134)
  //    Source: UCSB-CHG/CHIRPS/PENTAD mean annual total over 1999-2018 (20 yr).
  //    CHIRPS PENTAD is chosen over DAILY for faster 20-year aggregation in GEE
  //    with identical cumulative rainfall totals; Djoukbala et al. (2026) used
  //    IDW interpolation of four rain-gauge station means over 1999-2018.
  // -------------------------------------------------------------------------
  var chirps1999To2018 = ee.ImageCollection('UCSB-CHG/CHIRPS/PENTAD')
    .filterDate('1999-01-01', '2019-01-01')
    .select('precipitation');
  var precipMeanAnnual = chirps1999To2018.sum().divide(20);

  // Precipitation (mm/yr): <297.03 -> 1, 297.03-308.36 -> 2,
  // 308.36-325.35 -> 3, 325.35-340.35 -> 4, >340.35 -> 5.
  var precipScore = ee.Image(1)
    .where(precipMeanAnnual.gt(297.03), 2)
    .where(precipMeanAnnual.gt(308.36), 3)
    .where(precipMeanAnnual.gt(325.35), 4)
    .where(precipMeanAnnual.gt(340.35), 5)
    .updateMask(demMask)
    .rename('precip_score');

  // -------------------------------------------------------------------------
  // 4. Topographic Wetness Index - TWI (weight: 0.127)
  //    Computed identically to twi.js using SRTM slope and MERIT Hydro 'upa'.
  // -------------------------------------------------------------------------
  var upaKm2 = ee.Image('MERIT/Hydro/v1_0_1').select('upa');
  var minAreaM2 = SRTM_PIXEL_SIZE_M * SRTM_PIXEL_SIZE_M;
  var upaM2 = upaKm2.unmask(0).multiply(1e6).max(minAreaM2);
  var specificCatchmentArea = upaM2.divide(SRTM_PIXEL_SIZE_M);
  var twi = specificCatchmentArea.divide(tanSlope).log().updateMask(demMask);

  // TWI: <6.03 -> 1, 6.03-7.95 -> 2, 7.95-10.35 -> 3, 10.35-14.09 -> 4,
  // >14.09 -> 5.
  var twiScore = ee.Image(1)
    .where(twi.gt(6.03), 2)
    .where(twi.gt(7.95), 3)
    .where(twi.gt(10.35), 4)
    .where(twi.gt(14.09), 5)
    .updateMask(demMask)
    .rename('twi_score');

  // -------------------------------------------------------------------------
  // 5. Stream Power Index - SPI (weight: 0.050)
  //    Computed identically to spi.js: SPI = ln((Ac + 1e-5) * tan(slope)),
  //    where Ac is the MERIT Hydro per-pixel upstream cell-count proxy.
  // -------------------------------------------------------------------------
  var flowAccProxy = upaKm2
    .unmask(0)
    .multiply(1e6)
    .divide(MERIT_CELL_AREA_M2)
    .subtract(1)
    .max(0);
  var spi = flowAccProxy
    .add(SPI_EPS)
    .multiply(tanSlope)
    .log()
    .updateMask(demMask);

  // SPI: <-7.25 -> 1, -7.25 to -3.13 -> 2, -3.13 to -0.57 -> 3,
  // -0.57 to 2.43 -> 4, >2.43 -> 5.
  var spiScore = ee.Image(1)
    .where(spi.gt(-7.25), 2)
    .where(spi.gt(-3.13), 3)
    .where(spi.gt(-0.57), 4)
    .where(spi.gt(2.43), 5)
    .updateMask(demMask)
    .rename('spi_score');

  // -------------------------------------------------------------------------
  // 6. Drainage Density (weight: 0.064) and 7. Distance to Streams (0.175)
  //    Stream raster extracted from MERIT Hydro at upa >= 1.0 km^2.
  // -------------------------------------------------------------------------
  var streams = upaKm2.gte(STREAM_UPA_THRESHOLD_KM2).unmask(0);

  // Drainage density (km/km^2): kernel-density approximation of ArcGIS Line
  // Density. Inside a 2 km circular neighborhood, each MERIT stream pixel
  // represents ~0.09 km of channel length over ~0.09^2 km^2, so dividing the
  // local fraction of stream pixels by the MERIT pixel width (0.09 km) yields
  // an approximate drainage density in km/km^2 that is invariant to display
  // scale.
  var densityKernel = ee.Kernel.circle({radius: 2000, units: 'meters'});
  var streamFraction = streams.reduceNeighborhood({
    reducer: ee.Reducer.mean(),
    kernel: densityKernel
  });
  var drainageDensity = streamFraction
    .divide(MERIT_PIXEL_SIZE_M / 1000)
    .updateMask(demMask);

  // Drainage density (km/km^2): <0.52 -> 1, 0.52-1.05 -> 2, 1.05-1.57 -> 3,
  // 1.57-2.10 -> 4, >2.10 -> 5.
  var ddScore = ee.Image(1)
    .where(drainageDensity.gt(0.52), 2)
    .where(drainageDensity.gt(1.05), 3)
    .where(drainageDensity.gt(1.57), 4)
    .where(drainageDensity.gt(2.10), 5)
    .updateMask(demMask)
    .rename('dd_score');

  // Distance to streams (m): Euclidean distance to the nearest stream pixel
  // using ee.Image.distance with a 1000 m meter-unit kernel. Pixels beyond the
  // 1000 m search radius are masked by distance() and unmasked to 9999 m so
  // they correctly fall into the >400 m class (score 1).
  var distKernel = ee.Kernel.euclidean({radius: 1000, units: 'meters'});
  var distToStreams = streams
    .distance(distKernel, false)
    .unmask(9999)
    .updateMask(demMask);

  // Distance to streams (m): 0-100 -> 5, 100-200 -> 4, 200-300 -> 3,
  // 300-400 -> 2, >400 -> 1.
  var distScore = ee.Image(5)
    .where(distToStreams.gt(100), 4)
    .where(distToStreams.gt(200), 3)
    .where(distToStreams.gt(300), 2)
    .where(distToStreams.gt(400), 1)
    .updateMask(demMask)
    .rename('dist_score');

  // -------------------------------------------------------------------------
  // 8. NDVI (weight: 0.052)
  //    Source: Cloud-masked Landsat 8/9 Collection 2 L2 median composite for
  //    2021 (matching the paper's 2021 LULC reference year).
  // -------------------------------------------------------------------------
  var l8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
    .filterBounds(aoi)
    .filterDate('2021-01-01', '2022-01-01')
    .filter(ee.Filter.lt('CLOUD_COVER', 50))
    .map(prepLandsatSr);
  var l9 = ee.ImageCollection('LANDSAT/LC09/C02/T1_L2')
    .filterBounds(aoi)
    .filterDate('2021-01-01', '2022-01-01')
    .filter(ee.Filter.lt('CLOUD_COVER', 50))
    .map(prepLandsatSr);
  var landsat2021 = l8.merge(l9).median();
  var ndvi = landsat2021.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI');

  // NDVI: <0.03 -> 5, 0.03-0.10 -> 4, 0.10-0.18 -> 3, 0.18-0.56 -> 2,
  // >0.56 -> 1. Denser vegetation intercepts rainfall and increases infiltration.
  var ndviScore = ee.Image(5)
    .where(ndvi.gt(0.03), 4)
    .where(ndvi.gt(0.10), 3)
    .where(ndvi.gt(0.18), 2)
    .where(ndvi.gt(0.56), 1)
    .updateMask(demMask)
    .rename('ndvi_score');

  // -------------------------------------------------------------------------
  // 9. Land Use / Land Cover - LULC (weight: 0.052)
  //    Source: ESA WorldCover 2021 (ESA/WorldCover/v200, band 'Map').
  //    Mapping from ESA WorldCover classes to the paper's five LULC classes:
  //      10 Tree cover, 20 Shrubland, 95 Mangroves  -> Forest (1)
  //      30 Grassland, 40 Cropland                  -> Agriculture/cropland (2)
  //      50 Built-up                                -> Urban/built-up (3)
  //      60 Bare/sparse vegetation, 100 Moss/lichen -> Barren (4)
  //      70 Snow/ice, 80 Water, 90 Wetland          -> Water (5)
  // -------------------------------------------------------------------------
  var worldCover = ee.ImageCollection('ESA/WorldCover/v200')
    .first()
    .select('Map');
  var lulcScore = worldCover
    .remap(
      [10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 100],
      [ 1,  1,  2,  2,  3,  4,  5,  5,  5,  1,   4],
      3
    )
    .unmask(3)
    .updateMask(demMask)
    .rename('lulc_score');

  // -------------------------------------------------------------------------
  // 10. Soil Type (weight: 0.025)
  //     Source: OpenLandMap USDA soil texture classes at 0 cm surface depth
  //     (OpenLandMap/SOL/SOL_TEXTURE-CLASS_USDA-TT_M/v02, band 'b0').
  //     Approximation: Djoukbala et al. (2026) used HWSD soil groups
  //     (Rendzinas = 1, Calcaric Xerosols = 3, Chromic Vertisols = 5). Because
  //     HWSD is not hosted natively in the Earth Engine catalog, OpenLandMap
  //     USDA surface texture classes are grouped by clay content / permeability:
  //       Sandy (9 SaLo, 11 LoSa, 12 Sa)                      -> 1
  //       Loamy (6 SaClLo, 7 Lo, 8 SiLo, 10 Si)               -> 3
  //       Clay-heavy (1 Cl, 2 SiCl, 3 SaCl, 4 ClLo, 5 SiClLo) -> 5
  // -------------------------------------------------------------------------
  var soilTexture = ee.Image('OpenLandMap/SOL/SOL_TEXTURE-CLASS_USDA-TT_M/v02')
    .select('b0');
  // Unmask water-body gaps in OpenLandMap to a neutral score (3) before
  // applying the DEM mask so reservoirs/channels are not dropped from FSI.
  var soilScore = soilTexture
    .remap(
      [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12],
      [5, 5, 5, 5, 5, 3, 3, 3, 1,  3,  1,  1],
      3
    )
    .unmask(3)
    .updateMask(demMask)
    .rename('soil_score');

  // -------------------------------------------------------------------------
  // Weighted Linear Combination (AHP Overlay)
  // Continuous Flood Susceptibility Index (FSI) in the theoretical range [1, 5].
  // -------------------------------------------------------------------------
  var fsi = elevScore.multiply(AHP_WEIGHTS.elevation)
    .add(distScore.multiply(AHP_WEIGHTS.distStreams))
    .add(precipScore.multiply(AHP_WEIGHTS.precip))
    .add(slopeScore.multiply(AHP_WEIGHTS.slope))
    .add(twiScore.multiply(AHP_WEIGHTS.twi))
    .add(ddScore.multiply(AHP_WEIGHTS.drainageDensity))
    .add(ndviScore.multiply(AHP_WEIGHTS.ndvi))
    .add(lulcScore.multiply(AHP_WEIGHTS.lulc))
    .add(spiScore.multiply(AHP_WEIGHTS.spi))
    .add(soilScore.multiply(AHP_WEIGHTS.soil))
    .updateMask(demMask)
    .clip(aoi)
    .rename('FSI');

  // -------------------------------------------------------------------------
  // Five-Class Susceptibility Classification
  // Method: Equal-interval classification across the observed FSI min-to-max
  // range within the AOI (dividing [FSI_min, FSI_max] into 5 equal bins).
  // Note: Djoukbala et al. (2026) used ArcGIS Natural Breaks (Jenks), which is
  // not a built-in Earth Engine raster reducer; data-driven equal intervals
  // preserve skewed class area distributions without forcing equal-area bins.
  // -------------------------------------------------------------------------
  var fsiStats = fsi.reduceRegion({
    reducer: ee.Reducer.minMax(),
    geometry: aoi,
    scale: 90,
    maxPixels: 1e9,
    bestEffort: true
  });

  var fsiMin = ee.Number(fsiStats.get('FSI_min'));
  var fsiMax = ee.Number(fsiStats.get('FSI_max'));
  var interval = fsiMax.subtract(fsiMin).divide(5);

  var b1 = fsiMin.add(interval);
  var b2 = fsiMin.add(interval.multiply(2));
  var b3 = fsiMin.add(interval.multiply(3));
  var b4 = fsiMin.add(interval.multiply(4));

  var fsiClass = ee.Image(1)
    .where(fsi.gt(b1), 2)
    .where(fsi.gt(b2), 3)
    .where(fsi.gt(b3), 4)
    .where(fsi.gt(b4), 5)
    .updateMask(fsi.mask())
    .byte()
    .clip(aoi)
    .rename('susceptibility_class');

  return {
    fsi: fsi,
    fsiClass: fsiClass,
    fsiStats: fsiStats,
    breaks: ee.Dictionary({
      min: fsiMin,
      break_1_2: b1,
      break_2_3: b2,
      break_3_4: b3,
      break_4_5: b4,
      max: fsiMax
    })
  };
}

// Compute area (km^2) and percentage of total classified AOI area for each of
// the five susceptibility classes (1 = Very Low through 5 = Very High).
function computeClassAreaSummary(fsiClass, aoi) {
  var pixelAreaKm2 = ee.Image.pixelArea().divide(1e6);
  var areaWithClass = pixelAreaKm2.addBands(fsiClass);

  var grouped = areaWithClass.reduceRegion({
    reducer: ee.Reducer.sum().group({
      groupField: 1,
      groupName: 'class'
    }),
    geometry: aoi,
    scale: 90,
    maxPixels: 1e9,
    bestEffort: true
  });

  var groups = ee.List(grouped.get('groups'));
  var areaByClass = ee.Dictionary.fromLists(
    groups.map(function(g) {
      return ee.Number(ee.Dictionary(g).get('class')).format('%d');
    }),
    groups.map(function(g) {
      return ee.Number(ee.Dictionary(g).get('sum'));
    })
  );

  var totalAreaKm2 = ee.Number(ee.Algorithms.If(
    groups.size().gt(0),
    groups.map(function(g) {
      return ee.Number(ee.Dictionary(g).get('sum'));
    }).reduce(ee.Reducer.sum()),
    0
  ));

  var classLabels = ee.Dictionary({
    '1': 'Very Low',
    '2': 'Low',
    '3': 'Moderate',
    '4': 'High',
    '5': 'Very High'
  });

  var classIds = ee.List(['1', '2', '3', '4', '5']);
  var rows = classIds.map(function(id) {
    id = ee.String(id);
    var area = ee.Number(areaByClass.get(id, 0));
    var pct = ee.Algorithms.If(
      totalAreaKm2.gt(0),
      area.divide(totalAreaKm2).multiply(100),
      0
    );
    return ee.Dictionary({
      class_id: ee.Number.parse(id),
      label: classLabels.get(id),
      area_km2: area,
      percent: pct
    });
  });

  return {
    totalAreaKm2: totalAreaKm2,
    rows: rows
  };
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

// Build a hollow outline image for the AOI so it does not obscure map layers.
function buildAoiOutline(aoi) {
  return ee.Image().byte().paint({
    featureCollection: ee.FeatureCollection([ee.Feature(aoi)]),
    color: 1,
    width: 2
  });
}

// Execute the flood susceptibility workflow, display layers, and print metrics.
function runFloodSusceptibility() {
  var aoi = getActiveAoi();
  var result = computeFloodSusceptibility(aoi);
  var summary = computeClassAreaSummary(result.fsiClass, aoi);

  Map.layers().reset();
  Map.centerObject(aoi, 9);

  Map.addLayer(
    result.fsi,
    {min: 1.5, max: 4.5, palette: SUSC_PALETTE},
    'Flood Susceptibility Index (Continuous)',
    false
  );
  Map.addLayer(
    result.fsiClass,
    {min: 1, max: 5, palette: SUSC_PALETTE},
    'Flood Susceptibility Classes (1-5)',
    true
  );
  Map.addLayer(
    buildAoiOutline(aoi),
    {palette: ['111111']},
    'AOI Boundary'
  );

  print('AHP Flood Susceptibility (Djoukbala et al., 2026 replication)');
  print('Equal-interval FSI class breaks:', result.breaks);
  print('Total classified AOI area (km2):', summary.totalAreaKm2);
  print('Area (km2) and percent by susceptibility class:', summary.rows);
}

// Build a small legend row for the UI panel.
function makeLegendRow(colorHex, text) {
  var swatch = ui.Label('', {
    backgroundColor: '#' + colorHex,
    padding: '7px',
    margin: '0 6px 4px 0'
  });
  var label = ui.Label(text, {margin: '0 0 4px 0'});
  return ui.Panel({
    widgets: [swatch, label],
    layout: ui.Panel.Layout.Flow('horizontal')
  });
}

// Configure drawing tools so the user can optionally draw a custom AOI.
Map.drawingTools().setShown(true);
Map.drawingTools().setDrawModes(['polygon', 'rectangle']);

// Build UI panel with run/reset controls and susceptibility class legend.
var runBtn = ui.Button({
  label: 'Run Flood Susceptibility',
  onClick: runFloodSusceptibility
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
    runFloodSusceptibility();
  }
});

var legendNames = ['1 - Very Low', '2 - Low', '3 - Moderate', '4 - High', '5 - Very High'];
var legendPanel = ui.Panel([ui.Label('Susceptibility Classes', {fontWeight: 'bold', margin: '8px 0 4px 0'})]);
for (var k = 0; k < SUSC_PALETTE.length; k++) {
  legendPanel.add(makeLegendRow(SUSC_PALETTE[k], legendNames[k]));
}

var panel = ui.Panel([
  ui.Label('AHP Flood Susceptibility (Mekerra Wadi)', {fontWeight: 'bold'}),
  ui.Label(
    'Replicates Djoukbala et al. (2026) Table 4 AHP overlay. Draw a polygon ' +
    'or rectangle to override the default Mekerra Wadi AOI, then click Run.'
  ),
  runBtn,
  resetBtn,
  legendPanel
]);
panel.style().set({position: 'top-right', width: '300px'});
ui.root.add(panel);

// Execute immediately on startup using the default Mekerra Wadi AOI.
runFloodSusceptibility();
