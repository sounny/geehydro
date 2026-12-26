# Arc Hydro in Earth Engine

Arc Hydro is a geospatial water-resources data model and terrain-analysis toolset developed by **David Maidment** (University of Texas at Austin) and **Esri** (Maidment, 2002, *Arc Hydro: GIS for Water Resources*, Esri Press). Its standard workflow derives drainage networks, catchments, and watershed topology sequentially from a Digital Elevation Model (DEM).

This study note maps the classic Arc Hydro Terrain Preprocessing and Watershed Processing chains onto the standalone Google Earth Engine (GEE) scripts in this repository. For an all-in-one prototype of the core chain, see [`archydro.js`](archydro.js).

## Terrain Preprocessing Chain

| Order | Arc Hydro Tool | What the Arc Hydro Tool Does | GEE Hydro Equivalent |
| --- | --- | --- | --- |
| 1 | **Level DEM** | Flattens elevation cells inside lakes or reservoirs to a uniform water-surface elevation before drainage routing. | not yet implemented |
| 2 | **DEM Reconditioning (AGREE)** | Burns known vector stream lines into the DEM by lowering channel cells and smoothly sloping adjacent banks toward them. | not yet implemented |
| 3 | **Sink Prescreening / Evaluation / Selection** | Identifies, characterizes, and flags real internal depressions versus spurious DEM artifacts prior to filling. | not yet implemented |
| 4 | **Fill Sinks** | Raises local depressions in the DEM to pour-point elevations so surface flow routes continuously to the grid boundary. | [`demfill.js`](demfill.js) (simplified focal-max fill also in [`archydro.js`](archydro.js)) |
| 5 | **Flow Direction** | Assigns each cell one of eight D8 powers-of-two outflow codes (`1, 2, 4, 8, 16, 32, 64, 128`) toward its steepest downslope neighbor. | [`fdr`](fdr) (D8 helper reused across routing scripts) |
| 6 | **Flow Accumulation** | Counts the number of upstream cells draining into each cell along the D8 flow-direction grid. | [`flowacc.js`](flowacc.js) |
| 7 | **Stream Definition** | Thresholds the flow-accumulation grid to classify cells above a minimum drainage area as stream channels. | [`streams.js`](streams.js) |
| 8 | **Stream Segmentation** | Splits the stream grid at confluences and assigns a unique link ID (`StrLnk`) to every reach between sources, junctions, and outlets. | [`streamsegmentation.js`](streamsegmentation.js) |
| 9 | **Catchment Grid Delineation** | Assigns every raster cell the ID of the stream link it drains into, partitioning the DEM into local incremental catchments. | [`catchmentgrid.js`](catchmentgrid.js) (related: [`basins.js`](basins.js)) |
| 10 | **Catchment Polygon Processing** | Converts the raster catchment grid into vector catchment polygons carrying each catchment's ID (`GridID`). | [`basinpolygons.js`](basinpolygons.js) |
| 11 | **Drainage Line Processing** | Vectorizes the stream link grid into polyline features (one per link) carrying `GridCode`/`LinkID` and downstream topology. | [`drainageline.js`](drainageline.js) |
| 12 | **Adjoint Catchment Processing** | Merges each catchment with all upstream catchments draining through it to store total cumulative drainage area per reach. | [`adjointcatchment.js`](adjointcatchment.js) |
| 13 | **Drainage Point Processing** | Places one outlet point per catchment at its most downstream stream cell (maximum flow accumulation along the link). | [`drainagepoint.js`](drainagepoint.js) |
| 14 | **Slope** | Computes local terrain gradient (degrees or percent rise) from the DEM for runoff and erosion modeling. | not yet implemented as a standalone tool (computed inline with `ee.Terrain.slope` in [`twi.js`](twi.js), [`spi.js`](spi.js), and [`floodsusc.js`](floodsusc.js)) |

*Related terrain-network utilities already in this repository:* [`streamorder.js`](streamorder.js) computes Strahler stream order from the derived stream network, and [`flowlength.js`](flowlength.js) computes downstream D8 flow length.

## Watershed Processing Tools

| Arc Hydro Tool | What the Arc Hydro Tool Does | GEE Hydro Status |
| --- | --- | --- |
| **Batch Watershed Delineation** | Delineates complete cumulative upstream watersheds for every point in a batch-point feature class using catchment and adjoint-catchment geometry. | not yet implemented in batch form; single-point interactive delineation is available in [`watershed.js`](watershed.js) and [`watershedcreator.js`](watershedcreator.js) (with pour-point snapping in [`snappourpoint.js`](snappourpoint.js)). |
| **Batch Subwatershed Delineation** | Delineates incremental, non-overlapping subwatersheds between adjacent outlet points along a drainage network. | not yet implemented. |
| **Batch Point Generation** | Interactively creates and attributes a reusable point feature class of outlets for batch watershed and subwatershed runs. | not yet implemented (single outlet drawing only in [`watershed.js`](watershed.js), [`watershedcreator.js`](watershedcreator.js), and [`snappourpoint.js`](snappourpoint.js)). |
| **Longest Flow Path** | Extracts the vector polyline representing the longest hydraulic flow path from the drainage divide to the outlet for each catchment or watershed. | not yet implemented (raster downstream flow length exists in [`flowlength.js`](flowlength.js) and [`archydro.js`](archydro.js), not vector path extraction). |

## Earth Engine Implementation Notes

Google Earth Engine executes raster operations lazily in parallel tiles without a global priority queue or mutable graph state. To stay within Earth Engine's computation-graph limits, the five standalone downstream Arc Hydro scripts (`streamsegmentation.js`, `catchmentgrid.js`, `drainageline.js`, `adjointcatchment.js`, and `drainagepoint.js`) work at a fixed **90 m** resolution derived from conditioned `MERIT/Hydro/v1_0_1` (`dir` and `upa`), clip every intermediate raster to the active AOI, collapse iterative propagation graphs each round with `.reproject()`, and rely on three explicit approximations documented in their script headers:

1. **Bounded-iteration raster propagation (`flowacc.js`, `catchmentgrid.js`, `adjointcatchment.js`)**: `flowacc.js` demonstrates iterative DEM-based flow accumulation (default `120` steps), while `catchmentgrid.js` and `adjointcatchment.js` propagate stream link IDs upstream on the fixed 90 m MERIT Hydro grid over a bounded iteration count (default `50` iterations, ~4.5 km max hillslope path, reprojecting each round to collapse the lazy graph). Very long hillslope flow paths that exceed the iteration limit can remain under-filled.
2. **Bounded-hop link topology (`adjointcatchment.js`)**: Adjoint catchments trace downstream link transitions extracted at reach outlets for a fixed maximum number of reach hops (default `30`) on top of the bounded-iteration 90 m catchment grid. Networks deeper than the hop limit truncate upstream merging beyond that depth.
3. **Simplified drainage-line schema (`drainageline.js`)**: Vectorizes each 90 m stream link into a `LineString` with `GridCode`/`LinkID`, without building Arc Hydro's `FromNode`/`ToNode` geometric-network fields.
