# 3gix-water-compiler

A 3GIX compiler that builds the water and ice of one frame as sheet layers, and the tool that cuts its source data into tiles. See the 3GIXHub architecture docs and `docs/build/water/plan.md` there.

This repository holds no data. Tests use a synthetic world written by the code, never real data.

## Layers

The compiler will build three layers on the frame the terrain layer fills, after `terrain` and `biome` (`plan.md`, the layers):

| Layer | Kind | What it emits | `spanSeconds` |
|---|---|---|---|
| `water` | sheet, fluid | top: the mean water surface above the ellipsoid; presence: the water mask; clarity and albedo of the water; rhythms: tides at sea, yearly level on rivers and lakes | 0 |
| `ice` | sheet, solid | top: the ice surface; presence: glaciers, ice sheets, ice shelves, sea ice; rhythm: the yearly growth and melt of sea ice | 0 |
| `waves` | overlay, `target` `water`, AGITATION_ONLY | agitation height, length, and direction of the sea state | one mean month, 2,629,746 s |

None of the modules exists yet. What exists today is the coarse tile format, its pyramid builder, and the readers that cut the four coarse datasets into it.

## Crates

- `crates/water-tiles`: the coarse tile container, the grid, bilinear sampling, the synthetic world, and the determinism digest. Builds for `wasm32-unknown-unknown`. Other compilers use this crate from this repository.
- `crates/water-tiler`: the native library and the `water-tiler` command: base level writer, pyramid builder, synthetic world, upload, and the readers of the EGM2008, DTU21, EOT20, and MODIS-Aqua files (built with HDF5 1.14 from source, `hdf5-metno` with `static` and `zlib`, so no system package is needed).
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

An unknown kind is an error. The SI value of a stored value is `value * step` (chlorophyll in kg/m^3, so its step is 1e-9; a valid channel's step is 1/255). Sampling (`water_tiles::sample::bilinear`) reads the four nearest sample centers of a level across tile edges, with the wrap and pole rules, from tiles the caller supplies; a missing tile is an error.

The digest in `conformance/tiles-digest.sha256` covers encoding, decoding, sampling, region listing, and level choice for every kind; `scripts/ci.sh` requires the native build and the WebAssembly build under Node to give it.

## Commands

```text
water-tiler finish <dir> [--grid ROWSxCOLS] [--threads N]
water-tiler synth <dir> [--grid ROWSxCOLS] [--threads N]
water-tiler upload <dir>
water-tiler geoid FILE OUT [--box LAT_MIN,LAT_MAX,LON_MIN,LON_MAX] [--grid ROWSxCOLS] [--threads N]
water-tiler sea-surface FILE OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
water-tiler tides DIR OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
water-tiler optics DIR OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
water-tiler sample OUT KIND LAT LON [--grid ROWSxCOLS]
```

- `finish`: for every kind whose base level tiles are in `<dir>`, builds the levels above its base level, then `manifest.bin` (the core manifest format, tile id to the SHA-256 of its bytes) and `summary.json` (tiles and bytes per kind and level, the manifest hash).
- `synth`: writes the base level tiles of the synthetic world for every kind, then runs `finish`. `--grid` cuts a smaller grid of the same layout.
- `upload`: uploads every tile the hub does not have, then the manifest. Reads `GX_HUB_URL` and `GX_API_KEY` from the environment only (see `.env.example`).

Output layout: `<dir>/tiles/{kind name}/{level}/{row}/{col}.3gwc`, `<dir>/manifest.bin`, `<dir>/summary.json`. The output is the same on any thread count, and a run resumes: a tile on disk with the right hash is not rewritten.

### Cutting the datasets

`geoid`, `sea-surface`, `tides`, and `optics` each read one dataset from local disk and write the base level tiles of its kind into `OUT`. Nothing is downloaded. With `--box` (degrees, longitudes either -180 to 180 or 0 to 360) only the base level tiles touching the box are written; `finish` builds the rest of a pyramid once its whole base level is there. A cut is deterministic and resumes as `finish` does. Each reader checks dimensions, types, the first and last coordinates, and the attributes named below before it cuts, and fails with the reason.

Resampling: every tile sample takes the source bilinearly interpolated in the source grid at the sample's center (sources wrap in longitude; rows past a source's first or last row repeat it), rounded half away from zero to the channel's step and saturated to its range. For tides and water optics every source point without a value first takes the values of the nearest point that has one (great circle distance, ties to the lower row of the file, then the lower column), and the valid channel is 255 where all four points of the bilinear stencil had values, 0 otherwise.

| Command | Kind | Expects | Published by |
|---|---|---|---|
| `geoid FILE OUT` | 1 | the EGM2008 2.5 arcminute grid of geoid heights, WGS84, tide free, little-endian, `Und_min2.5x2.5_egm2008_isw=82_WGS84_TideFree_SE` (149,368,328 bytes): 4321 Fortran records of 8640 `f32` between `i32` markers of 34560, row 0 at +90 degrees, column 0 at longitude 0, values at the grid points | NGA, the EGM2008 pages of its Office of Geomatics |
| `sea-surface FILE OUT` | 2 | `DTU21MSS_1min_WGS84.nc`: `lat` 10800 (`f64`, ascending), `lon` 21600 (`f64`, 0 to 360), cell centered; `mean_sea_surf_sol2` `i32` with `scale_factor` 0.0001, meters above the ellipsoid; global attributes `semi_major_axis` 6378137.0 and `inverse_flattening` 298.257223563 required | DTU Space, https://doi.org/10.11583/DTU.19383221.v2 |
| `tides DIR OUT` | 3 | `DIR/<C>_ocean_eot20.nc` for all 17 constituents `2N2, J1, K1, K2, M2, M4, MF, MM, N2, O1, P1, Q1, S1, S2, SA, SSA, T2`: `lat` 1441 (-90 first), `lon` 2881 (0 to 360, the last column ignored), `real` and `imag` in centimeters at the grid points; a point is missing where both are exactly 0 | https://doi.org/10.17882/79489 |
| `optics DIR OUT` | 4 | `AQUA_MODIS.<dates>.L3m.CU.<suite>.<product>.4km.nc`, one for each of `chlor_a`, `Kd_490`, `Rrs_667` (band 0), `Rrs_547` (band 1), `Rrs_443` (band 2): `lat` 4320 (north first), `lon` 8640 (-179.97917 first), 1/24 degree, cell centered; `chlor_a` `f32` mg/m^3, `Kd_490` `i16` with `scale_factor` 0.0002, each `Rrs_*` `i16` with `scale_factor` 0.000002 and `add_offset` 0.05; fill -32767 everywhere, a cell missing when any product is fill; a negative reflectance is stored as 0 | NASA Ocean Biology Processing Group (Earthdata login), https://doi.org/10.5067/AQUA/MODIS/L3M/CHL/2022.0 and https://doi.org/10.5067/AQUA/MODIS/L3M/KD/2022.0 |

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

`sh scripts/ci.sh` runs format, clippy, the zstd pin check, the WebAssembly builds, the Node determinism check, the tests, and the dash check, and prints `ci: ok`.

## Data, licences, credits

The coarse kinds are cut from these datasets (`plan.md`, data, licences, credits). No data is in this repository.

| Kind | Data | Licence | Credit or condition |
|---|---|---|---|
| 1 geoid | EGM2008 geoid (NGA) | no licence text on the page (archived copy read); a work of the United States government | Pavlis et al. 2012 |
| 2 sea surface | DTU21 mean sea surface | CC BY 4.0 | Andersen 2022, doi 10.11583/DTU.19383221.v2 |
| 3 tides | EOT20 tides | CC BY 4.0 | Hart-Davis et al. 2021, doi 10.17882/79489 and doi 10.5194/essd-13-3869-2021 |
| 4 water optics | Water colour and clarity: MODIS-Aqua chlorophyll and Kd490 (NASA) | no restrictions (NASA's default), citation asked | doi 10.5067/AQUA/MODIS/L3M/CHL/2022.0 and doi 10.5067/AQUA/MODIS/L3M/KD/2022.0 |
