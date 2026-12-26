# Review: Djoukbala et al. (2026), Flood Susceptibility in the Mekerra Wadi Watershed

**Paper:** Djoukbala, O., Djerbouai, S., Harkat, S., Milentijević, N., & Valjarević, A. (2026). Spatial Assessment of Flood Susceptibility Using Remote Sensing and AHP-Based Multi-Criteria Analysis: A Case Study of the Mekerra Wadi Watershed (Algeria). *GeoHazards*, 7(4), 117. https://doi.org/10.3390/geohazards7040117 (open access)

**Reviewed:** 26 December 2026, as a candidate reference workflow for GEE Hydro.

## What the paper does

The authors map flood susceptibility for the Mekerra Wadi watershed in north-western Algeria (3,615.44 km², mean annual rainfall about 400 mm, 11 documented floods between 1986 and 2023). They combine ten conditioning factors in a GIS weighted overlay, with weights from an Analytic Hierarchy Process (AHP) pairwise comparison matrix agreed by a panel of nine experts in hydraulics, hydrology, and GIS/remote sensing:

1. Elevation
2. Slope
3. Precipitation (1999–2018, four ANRH stations, IDW interpolation)
4. Topographic Wetness Index (TWI)
5. NDVI
6. Drainage density
7. Distance to streams (Euclidean distance, manual breaks at 100 m intervals out to 400 m)
8. Stream Power Index (SPI)
9. Soil type (HWSD)
10. Land use / land cover (2021 Landsat 8, supervised Random Trees classification in ArcGIS Pro, five classes)

Each factor is reclassified to a 1–5 susceptibility score, combined by linear weighted combination, and the result is sliced into five classes. The inventory holds 244 flood locations from satellite interpretation, historical reports, and field observation.

## Headline results

- Very low: 655.12 km² (18.12%). Low: 765.39 km² (21.17%). Moderate: 1,216.23 km² (33.64%). High: 702.48 km² (19.43%). Very high: 276.22 km² (7.64%). High plus very high is 27.07% of the basin, concentrated in valley bottoms and around Sidi Bel Abbès, Sidi Khaled, Sidi Ali Benyoub, and Lemtar.
- AHP consistency is good: λmax = 10.783 for 10 factors, CI = 0.087, CR = 0.058, well under the 0.10 threshold.
- Validation: ROC AUC = 0.915. At an optimal threshold of 0.44, overall accuracy 0.93, precision 0.92, recall 0.98.
- Against the earlier Berrezel et al. (2026) study of the same watershed (eight factors, about 81% overall accuracy, validated on 1986–2007 records), this study adds SPI, NDVI, and explicit soil types, classifies its own LULC from Landsat 8, and validates against recent events (2017–2019 and 2022).

## Strengths

- The AHP procedure is documented properly. Nine named-discipline experts, a consensus matrix rather than averaged judgments, and a reported consistency ratio. Many AHP flood papers skip at least one of those.
- The validation uses recent flood events, so the map is tested against the basin as it is now, with current urban extent, rather than against decades-old records.
- The class areas sum exactly to the basin area and the percentages are internally consistent, which is not always true in this literature.
- The comparison with the earlier same-basin study is honest about what changed and why, instead of pretending the earlier work does not exist.

## Weaknesses and open questions

1. **The validation design is described inconsistently.** Section 2.2 splits 244 flood locations into 173 training (70.9%) and 71 validation (29.1%) points. Section 4.5 then says the 71 validation points comprise 45 flood and 26 non-flood locations. The inventory was introduced as flood locations only, so the 26 non-flood points appear from nowhere, and their selection method is never described. AHP also has no training step in the machine-learning sense. The weights come from experts, not from the 173 points, so what those points calibrated is unclear.
2. **No weight sensitivity analysis.** AHP weights are expert judgment. The paper acknowledges this subjectivity in the conclusions but never tests how much the map moves if the weights move. A one-at-a-time perturbation is the standard robustness check and it is missing.
3. **The factor ranking disagrees with itself across sections.** Section 4.3 names distance to rivers, slope, elevation, and drainage density as most influential. The Discussion names elevation, slope, rainfall, and distance to streams. The Conclusions list elevation, slope, drainage density, rainfall, and distance. The weights in Table 4 settle the question, but the narrative should match them in all three places.
4. **Precipitation rests on four stations.** A 3,615 km² basin, four gauges, IDW, and a total gradient of only 278–350 mm across the basin. Rainfall ends up among the top-weighted factors in the Discussion's ranking, yet it is the layer with the thinnest observational support, and no uncertainty is attached to it.
5. **Resampled soil data is presented at a resolution it does not have.** HWSD is a 30 arc-second product (about 1 km). Resampling it to 12.5 m for the overlay adds no information, and the soil reasoning is shaky in places: sandy soils are said to promote flash floods through quick drainage, when high infiltration normally reduces surface runoff. The vertisol high-susceptibility rating is defensible (low permeability when wet), but not for the reasons the text gives.
6. **Random train/validation splits inflate AUC when points are spatially clustered.** Flood points cluster along the wadi network by construction. A spatially blocked split would give a more honest estimate than 0.915.
7. **Editorial slips.** The TWI section repeats the same descriptive paragraph twice, almost verbatim. The abstract says validation events run 2017–2019 and 2022, while Section 4.5 lists 2017, 2019, and 2022.
8. **Nothing is deposited.** Data availability reads "inquiries may be directed to the corresponding author." No factor rasters, no inventory points, no AHP matrix in machine-readable form, no code. The study cannot be reproduced from the paper alone.

## Relevance to GEE Hydro

This workflow is a good replication target for this repository. Six of the ten factors are DEM derivatives or drainage products that GEE Hydro already computes or sits one step away from:

- Flow accumulation (`flowacc.js`, `archydro.js`) is the direct input to both TWI and SPI. TWI needs slope and specific catchment area; SPI needs flow accumulation and slope. Both are short additions.
- Drainage density and distance to streams follow from the stream extraction in `streams.js` plus a density reduction and a distance transform.
- Elevation and slope come from the same DEM the tools already use (HydroSHEDS, or SRTM/ALOS in Earth Engine).
- NDVI and a classified LULC are native Earth Engine work (Landsat 8 is in the catalogue, and a Random Forest classifier is built in, which also matches the paper's Random Trees approach).
- Precipitation is the one factor Earth Engine arguably does better: CHIRPS or ERA5-Land grids replace a four-station IDW surface.

A GEE Hydro flood susceptibility script would need: a reclassify-and-weight overlay step driven by a published weight table (the paper's Table 4), the five-class output, and an ROC validation against a point inventory. The gap in the paper, no deposited data or code, is exactly the gap a public Earth Engine implementation would close. Anyone replicating it should use a spatially blocked validation split and run a weight sensitivity pass, the two checks the paper omits.

## Verdict

A competent, well-validated example of the standard GIS–AHP flood susceptibility workflow, stronger than the earlier study of the same basin, with a real validation against recent events. Its limits are the usual ones for the genre (expert weights untested for sensitivity, thin rainfall data, clustered validation points) plus a validation description that does not fully add up. Worth citing in GEE Hydro as the workflow benchmark, and worth replicating in Earth Engine with the two missing robustness checks added.
