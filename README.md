# GEE Hydro

This repository contains resources for the Google Earth Engine Hydro project. Our goal is to create surface hydrology tools that run directly in the cloud using the Earth Engine JavaScript API. The initial focus is generating Flow Direction Rasters (FDR) from digital elevation data using the D8 algorithm.

## Contents

- `index.html` – project overview and reference links.
- `fdr` – example script implementing the D8 flow direction algorithm.
- `FlowDirectionLegend.png` – legend image describing direction codes.
- `poster_dem_inspector.pdf` – research poster describing early work.
- `flowacc.js` – compute flow accumulation within a drawn AOI.
- `watershed.js` – delineate an upstream watershed from a pour point.
- `watershedcreator.js` – create watersheds with optional pour-point snapping and area summary.
- `streams.js` – derive a stream network from flow accumulation thresholds.
- `basins.js` – generate drainage basins by propagating stream labels upstream.
- `demfill.js` – fill DEM depressions to enforce drainage.
- `flowlength.js` – calculate downstream flow length using D8 routing.
- `snappourpoint.js` – snap a pour point to the highest accumulation within a radius.
- `streamorder.js` – compute Strahler stream order for derived stream networks.
- `basinpolygons.js` – convert basin rasters to vector catchment polygons.
- `streamsegmentation.js` – segment a thresholded stream grid at junctions into uniquely labeled stream links (Arc Hydro `StrLnk` equivalent).
- `catchmentgrid.js` – delineate a local catchment grid by propagating stream link IDs upstream against D8 flow directions (bounded-iteration approximation of Arc Hydro `Cat`).
- `drainageline.js` – vectorize segmented stream links into `LineString` drainage features carrying `GridCode`/`LinkID`.
- `adjointcatchment.js` – merge each local catchment with all upstream catchments draining through it using D8 link-outlet topology and report the largest 10 areas.
- `drainagepoint.js` – extract one catchment outlet point per stream link at its maximum flow accumulation cell.
- `archydro.js` – run an Arc Hydro-style end-to-end workflow (conditioning to drainage/catchment outputs).
- `arc-hydro.md` – study note mapping David Maidment and Esri's Arc Hydro Terrain Preprocessing and Watershed Processing chains to GEE Hydro tools.
- `twi.js` – compute the Topographic Wetness Index (TWI) from SRTM slope and MERIT Hydro upstream area.
- `spi.js` – compute the Stream Power Index (SPI) following Djoukbala et al. (2026).
- `floodsusc.js` – flood susceptibility mapping for the Mekerra Wadi watershed (Algeria): ten-factor AHP weighted overlay replicating Djoukbala et al. (2026, *GeoHazards* 7(4), 117) in Earth Engine.
- `reviews/` – critical reviews of published workflows assessed as replication targets for this project.

## Running the example

1. Open the [Google Earth Engine Code Editor](https://code.earthengine.google.com/).
2. Copy the contents of the `fdr` file into a new script.
3. Run the script to visualize the computed flow direction raster alongside the HydroSHEDS reference product.

The script demonstrates how to compute flow direction from the HydroSHEDS DEM and can serve as a starting point for additional hydrology tools such as stream and watershed delineation.

## Arc Hydro workflow script

Use `archydro.js` in the Earth Engine Code Editor when you want a single workflow that approximates the classic Arc Hydro preprocessing chain in GEE. The script computes conditioned DEM, D8 flow direction, flow accumulation, stream extraction, stream links, Strahler order, catchment grids, drainage vectors, and catchment polygons from a user-drawn AOI.
