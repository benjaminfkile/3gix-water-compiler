# 3gix-water-compiler

A 3GIX compiler that builds the water and ice of one frame as sheet layers, and the tool that cuts its source data into tiles. See the 3GIXHub architecture docs and `docs/build/water/plan.md` there.

This repository holds no data. Tests use a synthetic world written by the code, never real data.

## Layers

The compiler will build three layers on the frame the terrain layer fills, after `terrain` and `biome` (`plan.md`, the layers):

| Layer | Kind | What it emits | `spanSeconds` |
|---|---|---|---|
| `water` | sheet, fluid | top: the mean water surface above the ellipsoid; presence: the water mask; clarity and albedo of the water; rhythms: tides at sea, yearly level on rivers and lakes | 0 |
| `water-ice` | sheet, solid | top: the ice surface; presence: glaciers, ice sheets, ice shelves, sea ice; rhythm: the yearly growth and melt of sea ice | 0 |
| `waves` | overlay, `target` `water`, AGITATION_ONLY | agitation height, length, and direction of the sea state | one mean month, 2,629,746 s |

The ice layer's id is `water-ice`, not `ice`: a build's layers are ordered by id (the hub sorts them by the bytes of the id) and sheets are stacked in that order, so the ice layer's id has to sort after `water` for the ice to lie on the water. As `ice` it sorted first: the ice sheet then filled the sea from its floor to the ice's top and the water lay on it as a film (the first cut, 2026-12-09, was published that way; seen and corrected 2026-12-10).

The `water` module exists for the sea (height, tides, colour), the sea under floating ice, and water on land at its mean level with constant material (below, the water module), the `waves` module for the mean waves of each month (below, the waves module), and the `ice` module for land ice, floating ice, and sea ice (below, the ice module); streams and the yearly level come later. Beside it are the coarse tile format, its pyramid builder, the readers that cut the five coarse datasets into it, and the fine tiles of water on land cut from Copernicus GLO-30, with lake and river depth from GLOBathy where it has a value (the module does not read depth yet).

## Crates

- `crates/water-tiles`: the coarse tile container, the fine tiles and their state map, the grid, bilinear sampling, the synthetic world, and the determinism digest. Builds for `wasm32-unknown-unknown`. Other compilers use this crate from this repository.
- `crates/water-tiler`: the native library and the `water-tiler` command: base level writer, pyramid builder, synthetic world, upload, and the readers of the EGM2008, DTU21, EOT20, MODIS-Aqua, and NOAA/NSIDC sea ice files (built with HDF5 1.14 from source, `hdf5-metno` with `static` and `zlib`, so no system package is needed).
- `crates/surface-geo`: what both modules share: the frame from its frame record, the WGS84 ellipsoid and a deterministic inverse tangent, and the latitude, longitude, and local east and north (in frame axes) of a surface tile's vertices.
- `crates/water-module`: the module of layer `water` (library `water_module`: the WebAssembly module and what the CLI and tests link) and the `water-module` command.
- `crates/waves-module`: the module of layer `waves` (library `waves_module`) and the `waves-module` command.
- `crates/ice-module`: the module of layer `ice` (library `ice_module`) and the `ice-module` command. It uses the water module as a library (without its feature `module`, which adds the water module's exports) for the samples, the fill, the levels, the tide, and the compiled state map.
- `tools/tiles-wasm-check`: the determinism digest as a WebAssembly export, run under Node by `scripts/tiles-node.mjs`.

## The grid

The 15 arcsecond grid the biome compiler uses: 43200 rows by 86400 columns, cell centered. Data row `r` (first row northernmost) lies on latitude `90 deg - (r + 1/2) s` and column `c` on longitude `-180 deg + (c + 1/2) s`, `s = 15 arcseconds`. Tiles hold 240 x 240 samples. Level `k` has `2^k` times the spacing, levels 0 to 8. Columns past 180 degrees wrap; rows past a pole repeat the last row that touches the globe.

Each dataset's pyramid starts at its own base level, its finest level; tiles below the base level do not exist. Level `k + 1` is built from level `k`: each sample is the mean of the 2 x 2 samples below it in integer arithmetic, rounded half away from zero; a valid channel is 255 only where all four are. On a smaller test grid (`--grid`) a base level above the grid's top level is the top level.

## The coarse tile container

One zstd frame (level 9, the zstd crate pinned as the core library pins it) of:

| Offset | Size | Field |
|---|---|---|
| 0 | 4 | magic `3GWC` |
| 4 | 2 | version, `u16` LE, 1 |
| 6 | 1 | kind, `u8` |
| 7 | 1 | level, `u8` |
| 8 | 4 | row, `u32` LE |
| 12 | 4 | col, `u32` LE |
| 16 | | the kind's channels, planar, each 240 x 240 values, north row first, west column first, little-endian |

Tile id: `(kind << 56) | (level << 48) | (row << 24) | col`.

| Kind | Name (directory) | Channels | Base level |
|---|---|---|---|
| 1 | geoid (`geoid`) | 1 x `i16`: geoid height above the ellipsoid, steps of 0.005 m | 3 |
| 2 | sea surface (`sea-surface`) | 1 x `i16`: mean sea surface height above the ellipsoid, steps of 0.005 m | 2 |
| 3 | tides (`tides`) | 34 x `i16`: for each of 17 constituents in the fixed order `2N2, J1, K1, K2, M2, M4, MF, MM, N2, O1, P1, Q1, S1, S2, SA, SSA, T2` the in-phase part then the quadrature part, steps of 0.001 m; then 1 x `u8`: 255 where the source had a value, 0 where the value was filled in from the nearest sea | 4 |
| 4 | water optics (`water-optics`) | 5 x `u16`: chlorophyll in steps of 0.001 mg/m^3 (saturating), the diffuse attenuation at 490 nm in steps of 0.0002 per meter, and the remote sensing reflectance of bands 0, 1, 2 (long to short wavelength) in steps of 0.000002 per steradian; then 1 x `u8` valid as for tides | 3 |
| 5 | sea ice (`sea-ice`) | 5 x `i16`: the yearly terms `mean`, `a1`, `b1`, `a2`, `b2` of the signed sea ice amount (below, sea ice), steps of 0.001 m (saturating); then 1 x `u8`: 255 where the source has terms, 0 where it has none (not filled) | 5 |
| 16 to 27 | waves of January to December (`waves-01` to `waves-12`) | `height` `u16`: the mean significant wave height, steps of 0.001 m; `period` `u16`: the mean wave period, steps of 0.001 s; `east` and `north` `i16`: the mean direction the waves travel toward (below, waves), steps of 1/32767; then 1 x `u8` `valid`: 255 where the month has a value, 0 where it has none (not filled, every channel 0) | 6 |

An unknown kind is an error. The SI value of a stored value is `value * step` (chlorophyll in kg/m^3, so its step is 1e-9; a valid channel's step is 1/255). Sampling (`water_tiles::sample::bilinear`) reads the four nearest sample centers of a level across tile edges, with the wrap and pole rules, from tiles the caller supplies; a missing tile is an error.

The digest in `conformance/tiles-digest.sha256` covers encoding, decoding, sampling, region listing, and level choice for every kind; `scripts/ci.sh` requires the native build and the WebAssembly build under Node to give it.

## Commands

```text
water-tiler finish <dir> [--grid ROWSxCOLS] [--threads N]
water-tiler synth <dir> [--grid ROWSxCOLS] [--fine-grid ROWSxCOLS] [--threads N]
water-tiler upload <dir>
water-tiler geoid FILE OUT [--box LAT_MIN,LAT_MAX,LON_MIN,LON_MAX] [--grid ROWSxCOLS] [--threads N]
water-tiler sea-surface FILE OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
water-tiler tides DIR OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
water-tiler optics DIR OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
water-tiler sea-ice NORTH_FILE SOUTH_FILE OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
water-tiler waves FILE OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
water-tiler sample OUT KIND LAT LON [--grid ROWSxCOLS]
water-tiler sea-ice-limits OUT FILE [--grid ROWSxCOLS]
water-tiler glacier SHP DBF RGI_ID
```

- `finish`: for every kind whose base level tiles are in `<dir>`, builds the levels above its base level, then `manifest.bin` (the core manifest format, tile id to the SHA-256 of its bytes) and `summary.json` (tiles and bytes per kind and level, the manifest hash).
- `synth`: writes the base level tiles of the synthetic world for every kind, then runs `finish`. `--grid` cuts a smaller grid of the same layout.
- `sea-ice-limits`: reads every base level tile of kind 5 under `OUT` and writes `FILE`, the two latitudes outside which sea ice can occur (below, ENDS), and prints them in degrees.
- `upload`: uploads every tile the hub does not have, then the manifest. Reads `GX_HUB_URL` and `GX_API_KEY` from the environment only (see `.env.example`).

Output layout: `<dir>/tiles/{kind name}/{level}/{row}/{col}.3gwc`, `<dir>/manifest.bin`, `<dir>/summary.json`. The output is the same on any thread count, and a run resumes: a tile on disk with the right hash is not rewritten.

## The fine grid and the fine tiles

The fine tiles (`water_tiles::fine`) lie on the terrain compiler's GLO-30 grid exactly: 0.9375 arcseconds (15/16), 691200 rows by 1382400 columns, cell centered as above, tiles of 960 x 960 samples, levels 0 to 10, with the same tile rows, columns, wrap, and pole rules. A fine tile and a terrain elevation tile with the same level, row, and column cover the same samples. A level 0 tile spans a quarter degree; level 4 has the 15 arcsecond spacing of the coarse grid.

One zstd frame (level 9) of:

| Offset | Size | Field |
|---|---|---|
| 0 | 4 | magic `3GWF` |
| 4 | 2 | version, `u16` LE, 2 |
| 6 | 1 | level, `u8` |
| 7 | 1 | reserved, 0 |
| 8 | 4 | row, `u32` LE |
| 12 | 4 | col, `u32` LE |
| 16 | | four planar channels of 960 x 960 values, north row first, west column first, little-endian |

| Channel | Type | Meaning |
|---|---|---|
| class | `u8` | the kind of water or ice that most of the sample's wet part is: 0 none, 1 ocean, 2 lake, 3 river, 4 stream, 5 land ice, 6 floating ice (the GLO-30 cut writes 0 to 3) |
| fraction | `u8` | `value / 255`: the share of the sample that is water or ice; 0 or 255 at level 0 |
| surface | `i32` | height of the top of the water or ice above the WGS84 ellipsoid, millimeters; 0 where fraction is 0 and where class is ocean (the sea's height is coarse kind 2) |
| depth | `u16` | thickness of the water or ice, steps of 0.1 m (`DEPTH_STEP`), saturating at 6553.5 m; 0 means not known (the cut writes GLOBathy's depth when cut with `--lake-depth`, else 0) |

Version 2 differs from version 1 only in the depth step (0.1 m instead of 0.05 m, which ended at 3276 m), so ice up to 4.8 km thick fits. Version 1 is no longer read or written.

Tile id: `(1 << 63) | (level << 48) | (row << 24) | col`, so fine and coarse ids never collide in one manifest. A fine tile of levels 0 to 3 is stored only when it is neither all dry nor all ocean; levels 4 to 10 are stored whole.

#### The state map

The state map (`water_tiles::state`) says which fine tiles are stored. Two bits per level 0 tile, row by row from the north, west first, four to a byte, least significant bits first:

| State | Meaning |
|---|---|
| 0 | all dry: every sample class 0, fraction 0, surface 0, depth 0; not stored |
| 1 | all ocean: every sample class 1, fraction 255, surface 0, depth 0; not stored |
| 2 | stored |
| 3 | coarse: not stored; what is there is what level 4 says (the smooth inside of an ice sheet) |

A tile of levels 1 to 3 is all dry, all ocean, or coarse when its four children are and agree, and stored otherwise; the map answers that from level 0 (`StateMap::state(level, row, col)`). Levels 4 to 10 are always stored. Bytes: one zstd frame (level 9) of `"3GWM"`, version `u16` 2 (version 2 added the coarse state; version 1 is no longer read), reserved `u16` 0, level 0 tile rows `u32`, level 0 tile columns `u32` (720 and 1440 on the fine grid; fewer on a test grid of the same layout, which the shape gives), then the packed states, unused bits 0.

The map is not a source tile: it is written as `tiles/fine/state.3gwm` but left out of the manifest and the upload. The water module compiles it in (`crates/water-module/data/fine-state.3gwm`, see the water module below), as the terrain module compiles its presence map, so a new cut of the fine tiles is a new module version. `water_tiles::state::STATE_ID`, `(1 << 63) | (0xFF << 48)` (no fine tile has level 255), names it where tools list it beside tiles.

Coarser levels: fraction is the rounded mean of the four fractions below; surface is the fraction-weighted mean of the samples below whose class is not ocean (0 when there are none); depth is the fraction-weighted mean of the samples below whose class is not ocean and whose depth is known (not 0), 0 when there are none and at least 1 otherwise, so a known depth is never averaged with unknown ones; class is the class with the largest summed fraction below, ties to the lower number. Where the rounded fraction is 0, class, surface, and depth are 0 too. Integer arithmetic, rounding half away from zero.

Sampling (`water_tiles::fine::sample`): fraction bilinear over the four nearest sample centers; surface bilinear weighted by fraction over the samples that are not ocean, so dry and ocean samples never pull a lake's height down; depth the same over those of them whose depth is known (0 when none is); class of the nearest of the four samples with a fraction above 0, else 0. It takes the state map: a sample in an all dry tile reads class 0, fraction 0; in an all ocean tile class 1, fraction 255, surface 0, depth 0; in a stored tile the caller must have supplied the tile (an error otherwise). At a place in a coarse tile (the tile of the sampled level that holds the nearest sample) on levels 0 to 3 the result is that of level 4 there, and the caller must have supplied the level 4 tile; a stencil sample of a stored tile's neighbour that is coarse reads the level 4 sample holding it. `water_tiles::fine::tiles_for_region` lists only stored tiles, and where the box meets a coarse tile the level 4 tiles of the box, each once, ascending, and `level_for` picks a level as for coarse tiles. The determinism digest covers the fine tiles and the state map too.

### Cutting the fine tiles

```text
water-tiler land-water-band BAND RAW_DIR GEOID_DIR OUT [--box LAT_MIN,LAT_MAX,LON_MIN,LON_MAX] [--grid ROWSxCOLS] [--threads N] [--lake-depth INDEX [--lake-depth-dir DIR]] [--ice-south FILE] [--ice-north FILE] [--glaciers DIR]
water-tiler land-water-done BAND OUT [--lake-depth INDEX] [--ice-south FILE] [--ice-north FILE] [--glaciers DIR]
water-tiler land-water-finish OUT [--grid ROWSxCOLS] [--fine-grid ROWSxCOLS] [--threads N] [--ice-south FILE] [--ice-north FILE] [--glaciers DIR]
water-tiler lake-depth-index DIR OUT
sh scripts/land-water.sh WORK_DIR GEOID_DIR OUT [--keep-raw] [--lake-depth INDEX] [--ice-south FILE] [--ice-north FILE] [--glaciers DIR]
```

- `land-water-band` cuts one band of four degrees of latitude (band 0 northernmost, 45 in all; one row of level 4 tiles) from the raw Copernicus GLO-30 tiles in `RAW_DIR`, flat, as `{name}_DEM.tif` and `{name}_WBM.tif` (for example `Copernicus_DSM_COG_10_N46_00_E007_00_DEM.tif`), exactly as the terrain tiler reads them, widths that shrink toward the poles included. `GEOID_DIR` is a cut of coarse kind 1 (`water-tiler geoid`). A level 0 sample takes the water body mask value of its nearest raw pixel: 0 land, 1 ocean, 2 lake, 3 river; where no raw tile exists it is ocean. For lake and river samples, surface is the elevation of that same raw pixel (GLO-30 flattens water bodies) plus the geoid height at the sample (bilinear on the geoid's base level), in millimeters. A level 0 tile is written only when it is neither all dry nor all ocean; a place with no raw tile is all ocean and writes nothing, so a band without raw tiles writes no tile. The band writes `fine-bands/{band}.entries` last (its tiles' manifest entries and the state of each of its level 0 tiles), which marks it done. With `--box` only the level 0 tiles touching the box are cut, and the band is not marked done.
- With `--lake-depth INDEX` the band takes lake and river depth from GLOBathy (below); the entries file records the index's SHA-256, and a done band cut again with the other setting (with depth or without, or another index) is an error that says to cut into a fresh directory. Ocean and dry samples never get a depth.
- `land-water-done` exits 0 when a band is done and 1 otherwise; with `--lake-depth INDEX`, or without it, it exits 2 when the band was done with the other setting.
- With `--ice-south FILE` and `--ice-north FILE` (BedMachine Antarctica and Greenland, either, both, or neither) the band cuts the ice sheets in (below, the ice sheets); the entries file records each file's SHA-256, and a done band cut again with another ice setting is the same error as for lake depth. `land-water-done` takes the same options and exits 2 on another ice setting.
- `land-water-finish` builds levels 1 to 3 for the stored tiles (reading uniform children from their state, and a coarse child's quadrant from level 4), levels 4 to 10 whole, the state map, and `fine.entries`, then runs `finish`, so the directory's one `manifest.bin` and `summary.json` list the fine tiles (as kind 0, `fine`) and every coarse kind present, not the state map. `finish` and `upload` include the fine tiles whenever `fine.entries` is there. It takes the grid options of `synth`, `--fine-grid` for the fine grid and `--grid` for the coarse one, so it finishes a directory `synth` made on small grids.
- `--grid ROWSxCOLS` on the fine commands names a smaller fine grid of the same layout (tiles of 960 samples, `rows / 180` samples per degree, a whole number of level 4 tile rows whose count divides 180), for tests; for example `46080x92160`, three bands of 60 degrees.
- `land-water-finish` takes the `--ice-*` options too and must be given the files the bands were cut with (an error otherwise); it loads both sheets named.
- With `--glaciers DIR` (the region pairs of the Randolph Glacier Inventory 7.0) the band cuts the glaciers in (below, cutting the glaciers); the entries file records one SHA-256 over the glacier files' names and bytes, and a done band cut again with another glacier setting is the same error as for lake depth. `land-water-done` takes the option and exits 2 on another glacier setting; `land-water-finish` takes it and must be given the bands' setting (an error otherwise; it only checks the files, the glaciers are in the level 0 tiles).
- `scripts/land-water.sh` passes `--lake-depth INDEX` to the band cut and to the done check when given, and `--ice-south FILE`, `--ice-north FILE`, and `--glaciers DIR` to the band cut, the done check, and the finish (paths without spaces). It downloads each band's raw tiles from the public bucket `https://copernicus-dem-30m.s3.amazonaws.com` (the terrain compiler's `scripts/glo30.sh`, same raw names), cuts the band, and deletes the raw tiles before the next band unless `--keep-raw` is given, in which case they stay in `WORK_DIR/band-N` for the terrain tiler. Rerun to resume.
- `synth` also builds the synthetic fine world (`water_tiles::fixture::fine_world`: a coast, three made-up lakes at different heights, a river) as a whole fine pyramid: its stored level 0 tiles, each band's states, then the fine finish with its state map. `--fine-grid ROWSxCOLS` names a smaller fine grid of the same layout.

Output layout: `<dir>/tiles/fine/{level}/{row}/{col}.3gwf` and `<dir>/tiles/fine/state.3gwm`. The output is the same on any thread count, and a band resumes: a tile on disk with the right hash is not rewritten.

### Lake depth (GLOBathy)

GLOBathy gives an estimated depth for each of 1,427,688 lakes: a model, not a measurement. Unzipped, it is one GeoTIFF per lake under one directory as `<bucket>/<from>_<to>/<id>_bathymetry.tif` (`id` the lake's number): one band of `f32`, depth in meters, positive down, nodata -9999 outside the lake, LZW compressed strips (one row each in the largest lakes, several rows in the rest), north row first, pixel is area, 1/3600 degree pixels, the tiepoint at the west and north edges of pixel (0, 0). Each raster covers its lake's bounding box, so neighbors overlap.

- `lake-depth-index DIR OUT` reads only each raster's header and writes one line per lake, sorted by id: `id west north width height path` (degrees, printed to read back to the same `f64`; the path relative to `DIR`). A file whose header is not this layout is named; every such file is listed, the run exits non zero, and no index is written. Write the index beside the bucket directories: the band cut finds the rasters in the index's own directory, or under `--lake-depth-dir DIR`. Two runs give the same bytes. The index is a local working file, not a source tile.
- The pixel rule: a sample at `lat`, `lon` in a raster with west edge `w` and north edge `n` reads column `floor((lon - w) * 3600 + 0.25)` and row `floor((n - lat) * 3600 + 0.25)` (sample centers lie on pixel edges; the quarter keeps rounding from picking the pixel), the longitude wrapped by whole turns so rasters across 180 degrees read right. A lake or river sample's depth is that pixel's value in the lake with the lowest id that has a value there that is finite, not nodata, and above 0, as `round(meters / 0.1)` clamped to 1 to 65535. Depth 0 means not known: no raster has a value there.
- Memory: a raster is never decoded whole; a tile reads only the rows it samples, one strip each.

### Cutting the datasets

`geoid`, `sea-surface`, `tides`, and `optics` each read one dataset from local disk and write the base level tiles of its kind into `OUT`. Nothing is downloaded. With `--box` (degrees, longitudes either -180 to 180 or 0 to 360) only the base level tiles touching the box are written; `finish` builds the rest of a pyramid once its whole base level is there. A cut is deterministic and resumes as `finish` does. Each reader checks dimensions, types, the first and last coordinates, and the attributes named below before it cuts, and fails with the reason.

Resampling: every tile sample takes the source bilinearly interpolated in the source grid at the sample's center (sources wrap in longitude; rows past a source's first or last row repeat it), rounded half away from zero to the channel's step and saturated to its range. For tides and water optics every source point without a value first takes the values of the nearest point that has one (great circle distance, ties to the lower row of the file, then the lower column), and the valid channel is 255 where all four points of the bilinear stencil had values, 0 otherwise.

| Command | Kind | Expects | Published by |
|---|---|---|---|
| `geoid FILE OUT` | 1 | the EGM2008 2.5 arcminute grid of geoid heights, WGS84, tide free, little-endian, `Und_min2.5x2.5_egm2008_isw=82_WGS84_TideFree_SE` (149,368,328 bytes): 4321 Fortran records of 8640 `f32` between `i32` markers of 34560, row 0 at +90 degrees, column 0 at longitude 0, values at the grid points | NGA, the EGM2008 pages of its Office of Geomatics |
| `sea-surface FILE OUT` | 2 | `DTU21MSS_1min_WGS84.nc`: `lat` 10800 (`f64`, ascending), `lon` 21600 (`f64`, 0 to 360), cell centered; `mean_sea_surf_sol2` `i32` with `scale_factor` 0.0001, meters above the ellipsoid; global attributes `semi_major_axis` 6378137.0 and `inverse_flattening` 298.257223563 required | DTU Space, https://doi.org/10.11583/DTU.19383221.v2 |
| `tides DIR OUT` | 3 | `DIR/<C>_ocean_eot20.nc` for all 17 constituents `2N2, J1, K1, K2, M2, M4, MF, MM, N2, O1, P1, Q1, S1, S2, SA, SSA, T2`: `lat` 1441 (-90 first), `lon` 2881 (0 to 360, the last column ignored), `real` and `imag` in centimeters at the grid points; a point is missing where both are exactly 0 | https://doi.org/10.17882/79489 |
| `optics DIR OUT` | 4 | `AQUA_MODIS.<dates>.L3m.CU.<suite>.<product>.4km.nc`, one for each of `chlor_a`, `Kd_490`, `Rrs_667` (band 0), `Rrs_547` (band 1), `Rrs_443` (band 2): `lat` 4320 (north first), `lon` 8640 (-179.97917 first), 1/24 degree, cell centered; `chlor_a` `f32` mg/m^3, `Kd_490` `i16` with `scale_factor` 0.0002, each `Rrs_*` `i16` with `scale_factor` 0.000002 and `add_offset` 0.05; fill -32767 everywhere, a cell missing when any product is fill; a negative reflectance is stored as 0 | NASA Ocean Biology Processing Group (Earthdata login), https://doi.org/10.5067/AQUA/MODIS/L3M/CHL/2022.0 and https://doi.org/10.5067/AQUA/MODIS/L3M/KD/2022.0 |

### Sea ice

`sea-ice NORTH_FILE SOUTH_FILE OUT` (`water_tiler::sea_ice`) cuts kind 5: for every place at sea, how much sea ice there is through a mean year. The `ice` module (a later task) turns it into a sheet that grows and melts by rhythms.

The data: the NOAA/NSIDC Climate Data Record of sea ice concentration, version 6, monthly, one NetCDF4 file per hemisphere. Concentration is measured from satellites; thickness is not in the data and is estimated here.

| | North | South |
|---|---|---|
| grid `(time, y, x)` | 448 rows x 304 columns | 332 rows x 316 columns |
| `x` cell centers, m | -3,837,500 to 3,737,500 | -3,937,500 to 3,937,500 |
| `y` cell centers, m (descending) | 5,837,500 to -5,337,500 | 4,337,500 to -3,937,500 |
| projection | polar stereographic, true scale at 70 N, central meridian 45 W | polar stereographic, true scale at 70 S, central meridian 0 |

Cells of 25 km, on the ellipsoid of semi-major axis 6,378,273 m and semi-minor axis 6,356,889.449 m (not WGS84; latitudes and longitudes are used as given, with no shift between ellipsoids). `time` is days since 1970-01-01, the first day of each month. `cdr_seaice_conc_monthly` is `u8`, concentration `value * 0.01`, 255 where there is no value (a value above 100 is taken as no value too); its `scale_factor` and `_FillValue`, where present, must be 0.01 and 255. `cdr_supplementary/surface_type_mask` `(y, x)`: 50 ocean, 75 lake, 100 the hole around the pole the instrument does not see (north only), 200 coast, 250 land. The reader checks the shapes, the `x` and `y` values (within 1 m), and the type.

- Month means: for each ocean cell and calendar month, the mean concentration `C_m` over the years 1991 to 2020, months without a value skipped. The pole hole is 1 in every month. Land, coast, and lake cells hold nothing, nor does an ocean cell with no value at all in some calendar month.
- The signed amount: `g_m = H (C_m - 0.15) / 0.85` meters. It is positive where the concentration is above the 15 percent that marks the edge of the ice by convention and negative below it, so its zero crossing in time is when the ice comes and goes, and a sheet whose top follows it has ice exactly then. A cell with no ice in any month holds mean `-H 0.15 / 0.85` and zero terms and is valid: it says there is no ice there, which is not the same as no data.
- The thickness estimate: `H` is the thickness the estimate gives full cover, 2.0 m in the north and 1.0 m in the south (typical first year and multi year ice). It is an estimate, not a measurement: real sea ice is thinner at the edge and thicker in ridges and old ice, and the record says nothing of thickness.
- Terms: `g(t) = mean + a1 cos(w1 t) + b1 sin(w1 t) + a2 cos(w2 t) + b2 sin(w2 t)` fitted to the twelve `g_m` by least squares, `t` the Unix time in seconds of the middle of each month of 2005 (halfway between a month's first instant and the next month's), `w1` and `w2` the rates of the yearly and half yearly rhythms `SA` and `SSA` (0.0410686 and 0.0821373 degrees per hour, defined once in `water_tiles::coarse::sea_ice` and used by the water module's tide table too). The normal equations are the same for every cell and are solved once.
- Cutting: a base level sample north of the equator reads the north grid, south of it the south grid, projected with the same `project` as the ice sheets (with this ellipsoid), bilinear between the four cell centers around its place over those that hold terms, the weights scaled to sum to 1. It is not valid, all channels 0, where none of them does or the place is outside the grid (more than half a cell past its outer centers): the tropics are outside both, and the module reads not valid as no ice. Coarser levels by the pyramid's rule for a kind with a valid channel. The cut is deterministic and the same on any thread count.

Published by NOAA and NSIDC (G02202 version 6, monthly), https://doi.org/10.7265/b18j-z797.

### Waves

`waves FILE OUT` (`water_tiler::waves`) cuts kinds 16 to 27, the mean waves of each month of the year, for the `waves` module.

The data: ERA5 hourly wave fields (significant height of combined wind waves and swell, mean wave period, mean wave direction) from the public copy of ERA5, sampled for five years, 2016 to 2020, six days a month, every hour, and reduced to twelve mean months in one NetCDF4 file by `scripts/waves-reduce.py RAW_DIR OUT_FILE` (Python with numpy and netCDF4; `RAW_DIR` holds one file a variable and day, `<variable>.<YYYYMMDD>.nc`). It is a reanalysis, a model run against observations, not a measurement. The file:

| | |
|---|---|
| dimensions | `month` 12, `latitude` 721 (`f64`, 90 to -90 by 0.25), `longitude` 1440 (`f64`, 0 to 359.75 by 0.25) |
| `swh` `(month, latitude, longitude)` `f32` | the mean significant wave height, m |
| `mwp` | the mean wave period, s |
| `east`, `north` | the mean, weighted by height squared, of the unit vector of the direction the waves travel toward (its length is below 1 where directions vary) |
| `count` `i32` | hours averaged, 0 where there is no value (not read) |

NaN where there is no value: land, and sea under ice in that month. The reader checks the shapes, the types, and the coordinates (any evenly spaced grid from 90 to -90 that goes round in longitude, so a test writes a small one).

Cutting: a base level sample of a month's kind is bilinear between the four cell centers around it over those that have a value in that month (all four variables), the weights scaled to sum to 1, wrapping in longitude. It is not valid, every channel 0, where none of them has. The file is read a month at a time. Coarser levels by the pyramid's rule for a kind with a valid channel. The cut is deterministic and the same on any thread count.

### The ice sheets (BedMachine)

BedMachine Antarctica (version 4) and BedMachine Greenland (version 7) give the ice of the two great ice sheets and the rock under it, measured by radar and interpolated. `water_tiler::ice_sheet` reads them, and the fine tile cut takes them with `--ice-south` and `--ice-north` (below, cutting the ice sheets). Each is a NetCDF4 file:

| | South | North |
|---|---|---|
| grid | 13333 x 13333, 500 m | 18346 rows x 10218 columns, 150 m |
| `x` (cell centers, ascending) | -3,333,000 to 3,333,000 | -652,925 to 879,625 |
| `y` (cell centers, descending) | 3,333,000 to -3,333,000 | -632,675 to -3,384,425 |
| projection | polar stereographic, south, true scale at 71 S, central meridian 0 | polar stereographic, north, true scale at 70 N, central meridian 45 W |

Both on the WGS84 ellipsoid. Variables, each `(y, x)`: `mask` `i8` (0 ocean, 1 land without ice, 2 grounded ice, 3 floating ice; 4 in the south is a lake under the ice, 4 in the north is land that is not part of the sheet); `surface`, `thickness`, `bed`, `geoid` `f32` meters above the geoid the file carries; `firn` `f32` meters, south only. -9999 is fill everywhere, with or without a fill attribute. `x` and `y` (`i32` meters) are read from the file and must be evenly spaced; the projection is the one of the sheet named (`south` or `north`), not read from attributes.

- Projection (`project`): ellipsoidal polar stereographic with a standard parallel (Snyder, Map Projections: A Working Manual, equations 21-33, 21-34, 15-9, 14-15), on the ellipsoid and with the angles of a parameter set (`Polar`: the two sheets on WGS84, and the two grids of the sea ice record below), with only `+ - * / sqrt` and the core library's deterministic `sin`, `cos`, `exp`; the one power, of a ratio between 0.84 and 1, goes through its logarithm by the series of `2 atanh((r - 1) / (r + 1))`. It matches fixed points to 1 mm.
- Top: `surface + geoid`, and in the south `+ firn` (the stored surface there has the air of the firn taken out; adding it back gives the real top), meters above the ellipsoid. Thickness: `thickness`, and in the south `+ firn`. Cells whose mask is 0 or 1 (or 4 in the north), or whose values are fill, hold no ice.
- Memory: the reader keeps a class (`u8`), a top (`f32`), and a thickness (`f32`) for every cell, 9 bytes a cell: about 1.6 GB for the south (177.8 million cells) and 1.7 GB for the north (187.5 million cells).
- Sampling (`IceSheet::sample`): none outside the grid. The class is the nearest cell's: 2 (and 4 in the south) land ice (class 5), 3 floating ice (class 6), otherwise no ice (class 0, distinct from outside the grid). Top and thickness are bilinear between the four cell centers around the point, over those that hold ice, their weights scaled to sum to 1.
- `water-tiler ice-sample FILE (south|north) LAT_DEG LON_DEG` prints the projected point and the sample, to check against the real files.

#### Cutting the ice sheets

`land-water-band` and `land-water-finish` take `--ice-south FILE` and `--ice-north FILE`, either, both, or neither. A place outside both grids is cut exactly as without them.

- Level 0: where the sheet's sample is land ice or floating ice, the sample is that class (5 or 6), fraction 255, surface the top above the ellipsoid in millimeters, depth the thickness in steps of 0.1 m (rounded, at least 1). This wins over whatever GLO-30 says there: a lake on the ice and the sea under a shelf read ice. Where the sheet has no ice, or outside its grid, the sample is GLO-30's, lake depth included.
- Coarse level 0 tiles: a tile is coarse when GLO-30 makes it uniform (all dry, all ocean, or no raw tile reaches it) and the sheets have ice at every level 4 sample center in the tile or within one level 4 sample of its edges. That test runs first and stops at the first center without ice, so the inside of a sheet costs 62 x 62 sheet samples a tile, not a million. A coarse tile is neither computed nor stored. A uniform tile that fails the test but has ice at some sample is stored.
- Level 4, sample by sample: the mean of level 3 where that level 3 tile is stored, the uniform value where it is all dry or all ocean, and in a coarse place the sheet's sample at the level 4 sample center (as at level 0). These samples depend on place alone; the finish computes them from the sheets for each level 4 tile before building levels 1 to 3 under it and uses them for both.
- Levels 1 to 3: a tile whose four children are coarse is coarse and not stored. A stored tile with a coarse child takes that quadrant's samples from level 4 by the sampler's rule in a coarse place (sample `(r, c)` of level `k` is level 4's `(r >> (4 - k), c >> (4 - k))`), so a stored tile and `water_tiles::fine::sample` agree.
- Levels 5 to 10 as without ice.
- A band loads only the sheets whose grids its latitudes can reach, computed from each grid's `x` and `y` (the south grid reaches 48.5 S at its corners; the north grid lies between 58.5 N and 84.2 N). The finish loads every sheet named.
- Memory: a sheet in memory is 9 bytes a cell, about 1.6 GB (south) and 1.7 GB (north). The peak of a band that reaches a sheet is that sheet plus what the band takes without ice; the peak of the finish with both sheets is about 3.3 GB plus what it takes without ice (per thread, one level 4 block: the coarse samples and five tiles of about 11 MB each). These are computed from the array sizes, not measured on the real files. Measured on the 15360 row test grid with a synthetic sheet of 141 x 141 cells (release build, 4 threads): a band took 4.6 s and peaked at 235 MB resident, the finish 0.4 s and 100 MB.

### Glaciers (Randolph Glacier Inventory 7.0)

The glacier outlines are measured; their thickness is estimated by this compiler (`plan.md`, sources). `water_tiler::glaciers` reads the outlines and puts one glacier on the fine grid with its thickness, and the band cut takes them with `--glaciers DIR` (below, cutting the glaciers).

- The data: one shapefile pair per region, `RGI2000-v7.0-G-<NN>_<name>.shp` and `.dbf`, 19 regions, 274,531 glaciers. The `.shp` holds PolygonZ records (shape type 15): a bounding box, the parts (rings: outer rings and holes, the rock islands), the points as longitude and latitude in degrees (WGS84), then Z and M values the reader skips. The `.dbf` is dBase III; the reader finds `rgi_id` and `area_km2` by name; other fields are not read. Record `i` of one file belongs to record `i` of the other.
- The reader (`read_region`) needs no library: both formats are a few fixed headers. A record of another shape type, a count mismatch between the two files, a missing field, or a value that is not a number is an error naming the file and the record. A null shape is skipped with its attributes. The area is converted to m2; the outline keeps the file's degrees.
- On the fine grid (`rasterize`): over the window of level 0 sample centers the bounding box reaches, a sample is inside when it is inside an odd number of the glacier's rings (ring direction is not used), found row by row in `f64`; a center exactly on an edge is inside when the edge is its west or north side. A box that crosses 180 degrees is an error (none does in the data).
- The estimate: the mean thickness from the area alone, by volume and area scaling (Bahr, Meier and Peckham 1997, Journal of Geophysical Research 102(B9), 20355 to 20362, with the constants of glaciers): volume `V = 0.034 A^1.375` with `V` in km3 and `A` the glacier's `area_km2` in km2, so the mean thickness is `h_mean = 34 A^0.375` meters. The largest glacier of the Alps (`RGI2000-v7.0-G-11-02596`, 81.78 km2) gets 177 m; its measured volume of about 15 km3 means about 180 m. (W3b1 used the slope relation of Haeberli and Hoelzle; on the real files it gave that glacier 63 m, because the inventory's slope is the mean over the whole surface, steep walls included, not the slope along the central line the relation wants. It is removed.) Within the glacier the thickness follows the distance `d` to the nearest sample outside (holes are outside): `h = k (1 - (1 - d / D)^2)`, `D` the largest `d`, `k` such that the mean over the glacier is `h_mean`, at least 0.1 m. The distance is the exact Euclidean distance transform (Felzenszwalb and Huttenlocher), samples as tall as the grid's latitude step on a sphere of 6,371,008.8 m and as wide as that times the cosine of the box's middle latitude.
- Its limits: a scaling law for whole glaciers. It is right in the mean over many glaciers but tens of percent off for any one, knows nothing of ice caps (which follow a different law), knows nothing of the bed, and puts the thickest ice where the outline is widest, not where the valley is deepest. A glacier with no area gets 0, so its samples take the floor of 0.1 m.
- Deterministic: `+ - * / sqrt floor` and the core library's `cos` and `exp`, sums in a fixed order, so a glacier's raster is the same bytes everywhere. The power is `exp(0.375 ln A)`, the logarithm taken as the projection does: `A` brought to a ratio between 0.75 and 1.5 by exact halvings or doublings, their count times `ln 2` plus the series of `2 atanh((r - 1) / (r + 1))` of the ratio.
- Memory and time: 13 bytes a sample of the window while a glacier is computed, 5 kept. Measured (release build): a synthetic glacier with a window of 13.2 million samples, 10.3 million inside, took 0.37 s and peaked at 168 MB resident.
- `water-tiler glacier SHP DBF RGI_ID` prints the region's count and area, then the glacier's id, area, box, and rings, `h_mean`, its window on the fine grid, the samples inside, `D`, and the largest thickness.

### Cutting the glaciers

`land-water-band ... --glaciers DIR` takes a directory of the inventory's region pairs (every `*.shp` with the `.dbf` of the same name; other files are ignored).

- Before the band's tiles are cut, every pair is read and every glacier whose bounding box reaches the band's latitudes (and the box, with `--box`) is rasterized once, whole, in parallel; the results are kept in a fixed order, by region file name, then record. Glaciers that do not reach the band are dropped as their region is read. Of each raster only its rows in the band are kept, as the thickness in steps of 0.1 m (`u16`, rounded, at least 1 inside, 0 outside). A glacier across two bands is rasterized whole in each, so the samples on both sides come from the same raster and agree along the border.
- A level 0 sample becomes land ice (class 5, fraction 255) when the ice sheets give no ice there (they win), GLO-30's mask says land there (a lake, a river, or the sea inside an outline stays what GLO-30 says: the outlines are from about 2000 and the mask is newer; where no raw tile is, the sample stays ocean), and it is inside a glacier's raster. Where rasters overlap, the first in the fixed order wins. Surface: the GLO-30 height of the sample's pixel plus the geoid, in millimeters, exactly as a lake's. Depth: the raster's thickness in steps.
- A tile that was uniform and now holds glacier samples is stored. The coarse test is unchanged.
- The setting: the entries file records `glaciers` and one SHA-256 over the glacier files (each `.shp` and `.dbf`, sorted by file name: the name, a 0 byte, the length as a little endian `u64`, the bytes). Renaming a file changes the setting.
- Memory: every glacier of the band is kept at 2 bytes a sample of its window's rows in the band; while one is rasterized it takes 13 bytes a sample of its whole window on its thread. A sample is 28.96 m tall and `28.96 cos(latitude)` m wide, so 1,000 km2 of glacier at 78 degrees is 5.7 million samples inside, 11 MB kept, more by how poorly the outlines fill their boxes. Computed from these sizes, not measured on the real files: a band holding 100,000 km2 of glacier at 78 degrees (more than the inventory puts in any one band: its largest regions, Arctic Canada North and the Antarctic periphery, hold about 105,000 and 133,000 km2 spread over several bands) with windows twice the glaciers' area would keep about 2.3 GB, and rasterizing one ice cap of 8,000 km2 at 80 degrees takes about 1 GB while it runs, on each thread working on one.
- Tested (`tests/glacier_cut.rs`) on a two band grid of 30720 rows with synthetic pairs: a glacier inside one tile, one across four tiles and both bands, two overlapping in two region files, one over a lake and the sea, one over no raw tile, and one inside a synthetic ice sheet's ice, every sample of every tile they reach against an independent computation; the same bytes on 1 and 4 threads and on a second run; the setting errors.

### Verifying a cut

`sample OUT KIND LAT LON` prints every channel of a kind (by its directory name) in SI units at one point, bilinear on its base level, from the tiles in `OUT`; for `tides` it also prints each constituent's amplitude and phase. Cut a box around each point below and compare. The tiles resample the source, so expect agreement to about the resampling of the two grids, not to the last digit.

| Kind | Point | Source value |
|---|---|---|
| `geoid` | 37 N, 241 E (`37 -119`) | -26.151 m |
| `geoid` | the +90 row | 14.8985 m |
| `sea-surface` | 0 N, 0 E | 17.418 m |
| `sea-surface` | 2.49 N, 78.74 E | -102.29 m |
| `tides` | M2 at 0 N, 180 E | 55.44 cm at 139.24 degrees |
| `tides` | M2 at 40 N, 30 W | 41.04 cm at 61.80 degrees |
| `water-optics` | 25 S, 120 W | chlorophyll 0.0166 mg/m^3 (1.66e-8 kg/m^3), attenuation 0.0202 per meter, `Rrs_443` (channel 4) 0.01503 per steradian |

For example:

```text
water-tiler geoid Und_min2.5x2.5_egm2008_isw=82_WGS84_TideFree_SE out --box 36,38,-120,-118
water-tiler sample out geoid 37 -119
```

`sh scripts/ci.sh` runs format, clippy, the zstd pin check, the WebAssembly builds, the module build, the Node determinism check, the core module determinism harness over `conformance/module`, `conformance/waves`, and `conformance/ice` (natively and under Node), the tests, and the dash check, and prints `ci: ok`.

## The core library, version 3 sheet tiles, and ENDS

All crates use `gx-core` and `gx-module-guest` at the core library's revision `962c1fa16792e0c9e037691008d0861b23483859` (the workspace `Cargo.toml`, the one the hub pins). The zstd crates stay locked as that checkout locks them (`scripts/ci.sh` checks).

**Sixteen bit albedo.** The water module and the ice module write sheet tiles of version 3 (`matter-format.md` section 13.3, `sheet::encode_v3`): albedo is three `u16` per vertex, `value / 65535`, computed as before and rounded to the nearest step (`water_module::optics::albedo16`). The sea sends back between a thousandth and a few hundredths of the light, which 8 bits held in two to eight steps. Clarity, roughness, and presence stay bytes. Empty tiles are unchanged (version 1) unless flagged ENDS.

**ENDS** (`matter-format.md` sections 12.4 and 13.5, `client-compute.md` section 2.4): an empty tile flagged ENDS tells the client that every tile below the key is empty too, so it stops asking below it. A key gets ENDS only when every tile below it would be answered empty without ENDS (`water_module::ends`):

- A key's widened box is the latitude and longitude box of its vertices `-1` to `65`: its square widened by one quad of its level on every side, all longitudes when it holds a pole. Latitude and longitude are monotone along a face's grid lines between grid vertices, so the box of the vertices holds the whole square and every vertex of every tile below.
- The state of a place is the fine grid's state map, compiled into the water module and used by the waves and ice modules through it as a library (the same file). A coarse place (an ice sheet) is never all dry.
- A key samples the fine pyramid on its own fine level, coarser than level 0, and a bilinear sample there reads cells up to two of that level's samples from the vertex. So the rules read the widened box grown by two samples of the key's fine level (`ends::reach_bounds`), on the coarsest level the map holds (a tile there is all dry only when every level 0 tile below it is). Reading level 0 tiles of the widened box alone would flag keys whose own border samples hold water.
- **water**: ENDS when every level 0 fine tile under that box is all dry. `gx_sources` lists nothing for the key.
- **waves**: the same rule (no sea, no waves), with the empty overlay tile of version 3 flagged ENDS. Beside it, a key whose own vertices (`0` to `64`, grown the same way) lie over all dry level 0 tiles only is the empty overlay tile and reads nothing, which is what makes every tile below an ENDS tile empty: the month's waves bleed over a coast by up to one coarse sample.
- **ice**: ENDS when every level 0 fine tile under that box is all dry; or when every one is all dry or all ocean and the whole widened box lies strictly between the two sea ice limits. The limits are data: `water-tiler sea-ice-limits OUT FILE` reads a cut of kind 5 and writes the lowest absolute latitude, north and south, of a base level sample that is valid and whose fitted amount is above 0 at some time of the year (the ice module's presence rule), each moved one base level sample toward the equator; a hemisphere with no such sample gets a limit past its pole. The file (`3GSL`, version 1, 24 bytes: magic, version `u16`, `u16` 0, north and south as `f64` radians, little endian; `water_tiles::sea_ice_limits`) is compiled into the ice module (`crates/ice-module/data/sea-ice-limits.3gsl`).
- Tests (`tests/ends.rs` of each module): for every key of levels 0 to 5 of faces 0 and 3 that gets ENDS, every descendant down to level 7 (all of a level when there are at most 64, otherwise 64 from a fixed generator and seed) compiles to an empty tile by the path without ENDS (`compile_plain`). On the fixture, 140 of the 384 level 3 keys get ENDS in each of the three modules. The fixture's sea ice reaches the equator, so its limits (`ice-module fixture-limits FILE`) leave no band and the ocean rule is tested with made-up limits.

**Data files a real build needs.** Before building the modules for a real layer, replace both committed data files, which are the fixture's, from the real cut whose manifest the layers use: `crates/water-module/data/fine-state.3gwm` from the cut's `tiles/fine/state.3gwm` (water, waves, and ice), and `crates/ice-module/data/sea-ice-limits.3gsl` from `water-tiler sea-ice-limits OUT FILE` over the cut of kind 5 (ice). A new cut is a new module version.

## The water module

`crates/water-module` builds `target/module/water.wasm` (`sh scripts/build-module.sh`, which prints its size and SHA-256): a module of ABI v2 (`client-compute.md` section 4.1) with no imports, for a sheet layer (`client-compute.md` section 2.2, `matter-format.md` section 13). `sh scripts/publish.sh MANIFEST_SHA256` uploads it and puts layer `water` with this config (hub address and keys from the environment only):

```json
{"module": "<hash>", "sourceManifest": "<manifest>", "attachment": [4], "sheet": true,
 "exclusive": false, "maxDepth": {"4": 21}, "spanSeconds": 0, "usesOrigin": false,
 "inputs": [{"layer": "system", "frames": [4]}]}
```

**The compiled state map.** The module carries the fine tiles' state map (`crates/water-module/data/fine-state.3gwm`, compiled in with `include_bytes!`), since `gx_sources` is passed no tiles and may list only ids the manifest lists (`client-compute.md` sections 4.1 and 5.2). The committed file is the fixture world's map on the real grids (`water-module fixture-state FILE` writes it; a test regenerates it and requires the same bytes). Before building the module for a real layer, copy `tiles/fine/state.3gwm` of the real cut over it; the map must be the one of the cut whose manifest the layer uses (`sourceManifest`). A new cut of the fine tiles is a new module version. `gx_sources` lists, over that map, only stored fine tiles, and coarse tiles only where they may be needed: a tile whose fine tiles are all dry (on levels 4 and up: built only from all dry tiles) lists nothing and is the empty sheet tile without reading anything (flagged ENDS when dry places lie all round it, above); `gx_compile` reads the same map and is given no map tile.

The frame is `GX_FRAME_ID` (default 4). The module reads that frame's record from its one frames slot and fills the frame the record names. A surface key of that frame gets a sheet tile or the empty sheet tile; a surface key of another frame the empty sheet tile; a cell key the empty section; `registry` the empty registry; a frame key the empty record. An empty record, or a number of records other than one, is a module failure with the reason.

### What each value is

Every vertex of the tile's `67 x 67` top grid (the border ring included) is placed on the WGS84 ellipsoid as the terrain and biome modules place it, and the fine tiles are sampled there (`water_tiles::fine::sample` over the state map) at the fine level for the tile's vertex spacing; the parent values use the parent's even vertices and the parent's levels.

| Value | Where it comes from |
|---|---|
| presence | `round(255 f)` of the sampled water fraction (fine tiles, Copernicus GLO-30 water body mask), 0 where the sample's class is land ice and where it is floating ice of unknown thickness (depth 0); a tile with no water at any vertex is the empty sheet tile |
| top, ocean vertex | mean sea surface above the ellipsoid, coarse kind 2 (DTU21), bilinear |
| top, under floating ice | the underside of the ice, the sample's `surface - depth` (BedMachine); material as at sea; no rhythm terms (the shelf holds the top still; the ice module moves the ice with the tide) |
| top, lake or river vertex | the fine sample's surface (GLO-30 elevation of the water plus the EGM2008 geoid) |
| top, dry vertex | the top of the nearest wet vertex of the grid (grid distance, ties to the lower row then the lower column), so the top stays level across a shore and the sheet ends where the ground rises through it |
| state, density, refractive index | fluid; 1025 kg/m^3 and 1.34 when most wet vertices are ocean, else 1000 kg/m^3 and 1.333 |
| albedo, ocean | `pi` times the remote sensing reflectance of the band, coarse kind 4 (MODIS-Aqua), clamped to 0 and 1 |
| clarity, ocean | the code (`matter-format.md` 13.3) of `k = k_w + m (K - K_w490)`, clamped below at `k_w`, with `K` the sampled Kd490 (coarse kind 4) |
| albedo and extinction, lake and river | 0.02, 0.05, 0.04 and 0.6, 0.25, 0.3 per meter (bands long to short): placeholders until fresh water has measured optics |
| roughness | 0.02 |
| radiating temperature | 288 K everywhere |
| rhythms | the 16 tidal constituents below, terms from coarse kind 3 (EOT20) at the vertices `(8p, 8q)` and the parent's at `(16p, 16q)`; a stored vertex under floating ice has all terms 0; any other stored vertex that is not ocean takes the terms of the nearest one that is; a tile with neither ocean nor water under floating ice has none |

A dry vertex takes the material of its nearest wet vertex too.

### Optics constants

Austin, R. W. and Petzold, T. J., "Spectral dependence of the diffuse attenuation coefficient of light in ocean waters", Optical Engineering 25(3) (1986): `K(l) = m(l) (K(490) - K_w(490)) + K_w(l)`. The relation and every number below are theirs, from Table 4 of the paper, read from the 1984 SPIE printing reproduced in SIO Ref. 87-18. Bands at their centers:

| Band | `m` | `k_w`, per meter |
|---|---|---|
| 650 nm | 0.7300 | 0.3559 |
| 550 nm | 0.5860 | 0.0640 |
| 450 nm | 1.4158 | 0.0176 |

`K_w490` = 0.0224 per meter. The paper gives the relation for an attenuation at 490 nm below 0.16 per meter; above that the module still applies it (see the known limits).

### Tides

The rhythms are the EOT20 constituents except `S1`, in ascending rate (degrees per hour, converted to radians per second): `SA` 0.0410686, `SSA` 0.0821373, `MM` 0.5443747, `MF` 1.0980331, `Q1` 13.3986609, `O1` 13.9430356, `P1` 14.9589314, `K1` 15.0410686, `J1` 15.5854433, `2N2` 27.8953548, `N2` 28.4397295, `M2` 28.9841042, `T2` 29.9589333, `S2` 30.0, `K2` 30.0821373, `M4` 57.9682084.

A sheet's time counts from the Unix epoch. With `R` and `Q` the in-phase and quadrature parts at a place and `V` the equilibrium argument at 1970-01-01 00:00 UTC, the height is `R cos(w t + V) + Q sin(w t + V)`, stored as `a = R cos V + Q sin V`, `b = Q cos V - R sin V`. `V` comes from the mean longitudes at `T = -0.3` Julian centuries from J2000: `s = 218.3164477 + 481267.88123421 T`, `h = 280.4664567 + 36000.76982779 T`, `p = 83.3532465 + 4069.0137287 T`, `p1 = 282.94 + 1.7192 T` (degrees); `SA` `h`, `SSA` `2h`, `MM` `s - p`, `MF` `2s`, `Q1` `h - 3s + p - 90`, `O1` `h - 2s - 90`, `P1` `-h - 90`, `K1` `h + 90`, `J1` `h + s - p + 90`, `2N2` `2h - 4s + 2p`, `N2` `2h - 3s + p`, `M2` `2h - 2s`, `T2` `-h + p1`, `S2` `0`, `K2` `2h`, `M4` `4h - 4s`. Cosine and sine come from the core library's deterministic math.

### Known limits

- No nodal corrections: the amplitudes of the lunar terms vary by a few percent, the diurnal ones by more, over 18.6 years.
- The radiating temperature is a constant 288 K until a later task has measured temperatures.
- Fresh water optics are placeholders.
- A river mouth may step by the difference between the geoid and the mean sea surface: rivers stand on the geoid, the sea on the mean sea surface.
- The ocean extinction applies Austin and Petzold's relation above an attenuation at 490 nm of 0.16 per meter too, where the paper does not give it.
- The state map says only whether a fine tile is all dry, all ocean, stored, or coarse (a coarse place lists the level 4 fine tile it reads), so a tile whose fine tiles may hold water (a stored one among them) lists the coarse tiles of kinds 2, 3, and 4 even when its only water is a lake or a river. A tile whose fine tiles are all dry lists nothing.

### Command

```text
water-module sources KEY
water-module describe KEY (--fixture | --tiles DIR)
water-module compile KEY (--fixture | --tiles DIR) --out FILE
water-module tile LAT_DEG LON_DEG LEVEL
water-module tide LAT_DEG LON_DEG UNIX_SECONDS (--fixture | --tiles DIR)
water-module bench RUNS KEY... (--fixture | --tiles DIR)
water-module conformance DIR
water-module fixture-state FILE
```

`sources` lists what `gx_sources` lists over the compiled map. `--tiles DIR` reads a directory `water-tiler` wrote (real cuts, or `synth` on small grids) over the directory's own `tiles/fine/state.3gwm` instead of the compiled map, and says so in its output; the grids are that map's, the coarse grid 1/16 as fine. `--fixture` uses the synthetic world on the real grids, made tile by tile in memory. `tide` prints the tide height in meters from the same terms a level 14 tile's stored vertex there carries. `fixture-state FILE` writes the fixture world's state map, the committed `data/fine-state.3gwm`. `conformance DIR` writes the vectors of `conformance/module` (17 cases listed in its `index.json`; the fixture's tides hold values only in K1 and M2 so the tiles compress); a test regenerates them and requires every file to match, and `scripts/ci.sh` runs them through the built module natively and under Node.

## The waves module

`crates/waves-module` builds `target/module/waves.wasm` (`scripts/build-module.sh`), the module of layer `waves`: an overlay whose `target` is the water layer and which carries only agitation (`matter-format.md` section 12, AGITATION and AGITATION_ONLY set; `rendering.md` section 7 item 13). It shares the frame, the geodesy, and the vertex placement of the water module (`crates/surface-geo`) and the coarse sampling of `water-tiles`.

The month: the layer runs with `spanSeconds` 2,629,746 (a twelfth of a mean year) and `usesOrigin` false, so span 0 starts at the Unix epoch and the month of the year is `span_index mod 12`, 0 being January. One source manifest holds the twelve months' kinds and the module reads kind `16 + (span_index mod 12)`; twelve spans are one year for ever, with no index of epochs.

- `gx_sources` for a surface key of the frame: the tiles of the month's kind that the key's vertices (0 to 64) need, at the level the water module's rule picks for a coarse kind (the coarsest level whose spacing is no larger than the tile's vertex spacing, never below level 6), and, for a key whose box does not lie wholly between the sea ice limits the ice module compiles in (above, ENDS), the tiles of the sea ice (coarse kind 5) at the level the ice module reads for the tile's presence. Nothing for a key over dry places only by the compiled state map (above, ENDS): no sea, no waves. The layer's source manifest therefore holds kind 5 beside the twelve months.
- `gx_compile`: per vertex, the month's kind sampled bilinear over the valid samples around it (weights scaled to sum to 1). Coverage 255 where the sample is valid and 0 elsewhere. Agitation height: the root mean square height, significant height / 4, as the nearest code of section 12.3 (0 where not valid or below the smallest code). Agitation length: the deep water wave length `g T^2 / (2 pi)`, `T` the period and `g` 9.80665 m/s^2, as the nearest code (at least 1). Agitation direction: the horizontal vector `east`, `north` turned into frame axes with the local east and north of the vertex, each part times 127 rounded, zero where not valid. Albedo, roughness, and every parent value are 0: stored, not composited. No waves under sea ice: where kind 5 is valid and its fitted amount is above 0 at one of nine evenly spaced moments of the span's month, first day to last (so where the ice module puts sea ice at some time in the month), the agitation height is 0 and everything else as elsewhere. The ice module's sea ice is a thin solid sheet on the water's top, and a top moving under it would show through it; a month with ice in part of it is still for the whole month. A key with no valid vertex gets the empty overlay tile; a key whose widened box lies over all dry places the empty overlay tile flagged ENDS (above).
- A surface key of another frame gets the empty overlay tile, a cell key the empty section, `registry` the empty registry, a frame key the empty record. `inputs`: the frame record, as the water module.

The layer config (`scripts/publish.sh waves SOURCE_MANIFEST_SHA256`):

```json
{"module": "<waves.wasm sha256>", "sourceManifest": "<the waves manifest>", "attachment": [4],
 "overlay": true, "target": "water", "exclusive": false, "maxDepth": {"4": 21},
 "spanSeconds": 2629746, "usesOrigin": false, "inputs": [{"layer": "system", "frames": [4]}]}
```

```text
waves-module sources KEY SPAN
waves-module describe KEY SPAN (--fixture | --tiles DIR)
waves-module compile KEY SPAN (--fixture | --tiles DIR) --out FILE
waves-module bench RUNS SPAN KEY... (--fixture | --tiles DIR)
waves-module conformance DIR
```

`conformance DIR` writes the vectors of `conformance/waves` (a sea key in January and in August, a coast, a key over land only (flagged ENDS), a cell key, a frame key, a key flagged ENDS, a key below it, and an empty key near the sea without ENDS; listed in its `index.json`); a test regenerates them and requires every file to match, and `scripts/ci.sh` runs them through the built module natively and under Node.

## The ice module

`crates/ice-module` builds `target/module/ice.wasm` (`sh scripts/build-module.sh`): a module of ABI v2 with no imports for the sheet layer `water-ice` (the ice layer), a solid sheet stacked after the water layer (`matter-format.md` section 13.1: what lies below a sheet is the highest of the base surface and the earlier sheets, so floating ice and sea ice lie on the water). `sh scripts/publish.sh ice MANIFEST_SHA256` uploads it and puts layer `water-ice` (`GX_ICE_LAYER` names another id; the script refuses one that does not sort after the water layer's) with the water layer's config:

```json
{"module": "<hash>", "sourceManifest": "<manifest>", "attachment": [4], "sheet": true,
 "exclusive": false, "maxDepth": {"4": 21}, "spanSeconds": 0, "usesOrigin": false,
 "inputs": [{"layer": "system", "frames": [4]}]}
```

The layer goes after `water` in the build's layer order, which is the order of the layer ids (above, layers). Its manifest holds the fine tiles and the coarse kinds 2, 3, and 5. It compiles in the water module's state map (`crates/water-module/data/fine-state.3gwm`), so the two modules are built for the same cut. The keys it answers, its frame, and its failures are the water module's. The vertices, the fine samples, the nearest fill, the parent values, the border ring, and the stored rhythm vertices are the water module's too (`water_module::sheet`), so the two sheets agree where they meet.

| Value | Where it comes from | Measured or estimated |
|---|---|---|
| presence, land and floating ice | `round(255 f)` where the fine sample's class is land ice (5) or floating ice (6) (BedMachine, glacier outlines) | measured extent |
| presence, sea ice | `round(255 f)` where the fine sample is ocean, coarse kind 5 is valid (bilinear valid at least one half), and the fitted amount `g` is above 0 at some time of the year: `mean + sqrt(a1^2 + b1^2) + sqrt(a2^2 + b2^2) > 0` | measured concentration |
| top, land and floating ice | the fine sample's `surface`, the top of the ice in the fine tiles (below, the ice sheets and the glaciers) | measured |
| top, sea ice | the mean sea surface (coarse kind 2, as the water module's top there) plus `F` times `mean`, `F = 0.1` the freeboard share | thickness estimated |
| top, elsewhere | at sea without ice, the same rule as sea ice (the mean sea surface plus `F` times `mean`, which lies at or under the water's top), so the top is one surface over the sea at every level; anywhere else the top of the nearest present vertex (presence decides) | |
| rhythms | the water module's 16 rates. Floating ice: the tide's terms at the vertex (coarse kind 3), as the water module computes them at sea: the shelf rises and falls with the sea under it. Sea ice: the tide's terms plus `F (a1, b1)` on `SA` and `F (a2, b2)` on `SSA`, the rates the sea ice terms were fitted with (`water_tiles::coarse::sea_ice`). Land ice: none. A stored vertex with no ice takes the terms of the nearest one with floating or sea ice; a tile with neither has no rhythms | tide measured, sea ice thickness estimated |
| state, density, refractive index | solid, 917 kg/m^3, 1.31 | constants |
| albedo | land and floating ice 0.80, 0.82, 0.84 (snow on ice); sea ice 0.75, 0.78, 0.80, ice under snow (bands long to short) | estimates |
| clarity | land and floating ice: an extinction of 20 per meter in every band (snow and bubbly ice hide what is below within centimeters). Sea ice: `ln 10 / (F H)` per meter, `H` the tiler's thickness at full cover (11.5 per meter in the north, 23 in the south), so a tenth of the light crosses the sheet at full cover and more where the ice covers less of the sea, down to none at its edge: open pack shows the water through it as floes with water between them do from far off, close pack is white | estimate |
| roughness | 0.6 | estimate |
| radiating temperature | 260 K | estimate |

Every material value is a constant until measured ones are cut. A vertex with no ice takes the material of its nearest present vertex. A key with no present vertex in its grid or its border ring is the empty sheet tile; a key whose fine tiles are all dry reads nothing; a key that gets ENDS (above) is the empty sheet tile flagged ENDS and reads nothing. `fixture-limits FILE` writes the fixture's sea ice limits, the committed `data/sea-ice-limits.3gsl` (a test requires the same bytes).

The freeboard: floating ice stands above the water by about a tenth of its thickness (`F = 0.1`, ice of 917 kg/m^3 on sea water of 1025 kg/m^3 with a little snow). Where `g` is below 0 the sea ice top lies below the water's top and the sheet has no matter there (`matter-format.md` 13.1), so the ice comes and goes with the year without a new tile.

### Known limits

- Sea ice is drawn where the mean year has more than 15 percent cover, as one sheet: no leads, no floes, no ridges. Its thickness is the tiler's estimate (2.0 m in the north and 1.0 m in the south at full cover), not a measurement.
- The material is constant; there is no snow season and no melt ponds.
- The ice's tide terms are the sea's at the vertex, also far inside a shelf where the real shelf flexes less near its grounding line.
- The water module's top under a shelf does not move with the tide, so the ice's underside and the water's top differ by the tide there.

### Command

```
ice-module sources KEY
ice-module describe KEY
ice-module compile KEY --out FILE
ice-module tile LAT_DEG LON_DEG LEVEL
ice-module bench RUNS KEY...
ice-module conformance DIR
ice-module fixture-limits FILE
```

Every command reads the water module's fixture tiles (land ice and floating ice laid over the fine world at 10.6 to 10.9 degrees north, 20.2 to 20.6 east, and the coarse world's made-up sea ice terms) over the compiled state map. `conformance DIR` writes the vectors of `conformance/ice` (inside land ice, across its edge, a floating front, sea with winter ice, sea with ice all year, sea without ice, all dry (flagged ENDS), a cell key, the registry, a frame key, another frame, a key flagged ENDS, a key below it, and an empty key near the sea without ENDS; listed in its `index.json`); a test regenerates them and requires every file to match, and `scripts/ci.sh` runs them through the built module natively and under Node.

## Data, licences, credits

The coarse kinds and the fine tiles are cut from these datasets (`plan.md`, data, licences, credits). No data is in this repository.

| Kind | Data | Licence | Credit or condition |
|---|---|---|---|
| 1 geoid | EGM2008 geoid (NGA) | no licence text on the page (archived copy read); a work of the United States government | Pavlis et al. 2012 |
| 2 sea surface | DTU21 mean sea surface | CC BY 4.0 | Andersen 2022, doi 10.11583/DTU.19383221.v2 |
| 3 tides | EOT20 tides | CC BY 4.0 | Hart-Davis et al. 2021, doi 10.17882/79489 and doi 10.5194/essd-13-3869-2021 |
| 4 water optics | Water colour and clarity: MODIS-Aqua chlorophyll and Kd490 (NASA) | no restrictions (NASA's default), citation asked | doi 10.5067/AQUA/MODIS/L3M/CHL/2022.0 and doi 10.5067/AQUA/MODIS/L3M/KD/2022.0 |
| 5 sea ice | Sea ice concentration (NOAA/NSIDC climate data record G02202 version 6, monthly) | "No constraints on data access or use", citation required | Meier et al. 2026, doi 10.7265/b18j-z797 |
| 16 to 27 waves | ERA5 monthly means, wave height, period, direction | CC BY 4.0 | "Contains modified Copernicus Climate Change Service information [year]. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.", doi 10.24381/cds.f17050d7 |
| fine tiles, depth | GLOBathy lake depth | CC0 1.0 (the data records; the paper is CC BY 4.0) | Khazaei et al. 2022, doi 10.6084/m9.figshare.c.5243309.v1 |
| fine tiles, ice sheets | BedMachine Antarctica version 4 and Greenland version 7 | no restrictions, citation required | Morlighem 2026, doi 10.5067/POJQI54A45HX and doi 10.5067/7U2049INNRMP |
| glaciers | Randolph Glacier Inventory 7.0 | CC BY 4.0 | RGI 7.0 Consortium 2023, doi 10.5067/f6jmovy5navz |
| glaciers, thickness | Glacier thickness | estimated by this compiler (above, glaciers) | |
| fine tiles | Copernicus DEM GLO-30 with its water body mask | the Copernicus DEM licence (its own text; use, change, and redistribution allowed, commercial too) | "produced using Copernicus WorldDEM-30 (c) DLR e.V. 2010-2014 and (c) Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved", and "The organisations in charge of the Copernicus programme by law or by delegation do not incur any liability for any use of the Copernicus WorldDEM-30"; both pass on to whoever receives the tiles |
