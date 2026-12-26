# TCsim: full-track tropical cyclone simulation with MFPCA

**English** | [简体中文](README.zh-CN.md)

This repository implements the multivariate functional principal component
analysis (MFPCA) full-track simulation of

> Yang, C., Xu, J., & Yin, J. (2021). Stochastic simulation of tropical cyclones
> for risk assessment at one go: A multivariate functional PCA approach.
> *Earth and Space Science*, 8, e2021EA001748.
> https://doi.org/10.1029/2021EA001748

Each storm is represented by element functions along its lifetime (longitude,
latitude, maximum wind speed, minimum pressure when available, sine/cosine of
the day of year, zonal/meridional translation components, relative lifetime,
and optionally the radius of maximum wind). MFPCA gives a finite-dimensional
Karhunen–Loève representation. The
first `d` scores are a fixed effect taken from a historical storm and the
remaining scores are random normal effects. Annual storm counts are drawn from
a Conway–Maxwell–Poisson (CMP) regression, and simulated tracks are
post-processed into realistic best-track-like records.

## Requirements

R (tested with R 4.6.2) and:

```r
install.packages(c(
  "MFPCA", "funData", "fda", "foreach", "Matrix", "mice",
  "COMPoissonReg", "geosphere", "ncdf4", "maps"
))
```

`maps` is needed only for the track-comparison figures. All other packages are
needed for the simulation workflow.

## Dependency licenses

The workflow calls separately installed packages; their source code is not
vendored in this repository. The `License` fields of the versions used for the
current run are:

| Package | License field |
|---|---|
| MFPCA | GPL-2 |
| funData | GPL-2 |
| fda | GPL (>= 2) |
| foreach | Apache License 2.0 |
| Matrix | GPL (>= 2) |
| mice | GPL (>= 2) |
| COMPoissonReg | GPL-2 or GPL-3 |
| geosphere | GPL (>= 3) |
| ncdf4 | GPL (>= 3) |
| maps | GPL-2 |

R itself is distributed under GPL-2 or GPL-3. The mix includes GPL-2-only
packages (`MFPCA`, `funData`, `maps`) and GPL-3-or-later packages (`geosphere`,
`ncdf4`); if these were bundled into one combined work, the GPL-2-only and
GPL-3-only terms would not be mutually compatible. This repository therefore
keeps dependencies separate: users install them from CRAN, and the project code
is distributed separately. Check the current CRAN metadata and, if you copy or
modify code from a dependency (or from supplementary material), check that
source's license before redistributing it.

## Code layout

```text
bt_sim.R              entry point and command-line interface
R/config.R            defaults, basin coverage, pressure policy
R/data-prep.R         IBTrACS reading, QC, imputation, padding
R/mfpca-fit.R         MFPCA fit and automatic rank detection
R/ladle.R             ladle order determination
R/occurrence.R        CMP annual occurrence model
R/simulation.R        score simulation and track post-processing
R/netcdf-io.R         NetCDF output
R/plot-tracks.R       Figure 3-style track plotting functions
R/workflow.R          end-to-end workflow
scripts/plot_fig3.R   Figure 3-style plotting script
tests/test-helpers.R  base-R unit tests
figures/              README comparison figures
output/               generated simulations and diagnostics (not tracked)
```

## Basin coverage

By default, the pipeline uses the combined coverage of the USA HURDAT2 and JTWC
best-track archives. The basin is selected by the first two letters of
`USA_ATCF_ID` (the IBTrACS ATCF identifier), and the `USA_AGENCY` values in
IBTrACS are used to verify that a basin belongs to this coverage. The table
below describes this USA coverage only. In addition, `agency = "cma"` supports
the CMA best-track fields for the western North Pacific (see
"Data source (`agency`)" below): CMA records are selected by `BASIN == "WP"`
and identified by `SID`.

| Basin | ATCF prefix | USA archives in IBTrACS | `USA_AGENCY` values | Complete `USA_PRES` from | `USA_RMW` from |
|---|---|---|---|---|---|
| North Atlantic | `AL` | HURDAT2 | `hurdat_atl` | 1992 | 2001 |
| Eastern North Pacific | `EP` | HURDAT2 / JTWC | `hurdat_epa`, `jtwc_ep` | 2001 | 2001 |
| Central North Pacific | `CP` | HURDAT2 / JTWC | `hurdat_epa`, `jtwc_cp` | 2001 | 2001 |
| Western North Pacific | `WP` | JTWC | `jtwc_wp` | 2002 | 2001 |
| North Indian Ocean | `IO` | JTWC | `jtwc_io` | 2002 | 2001 |
| Southern Hemisphere | `SH` | JTWC | `jtwc_sh` | 2002 | 2002 |

For `agency = "usa"`, the first season with complete `USA_PRES` coverage is
taken from the v04r01 file (6-hourly main-track records, issue of April 2025),
and basins outside this table (for example `SL`) are rejected. In IBTrACS,
`USA_AGENCY` can be `atcf` or `cphc` on some individual segments; these are USA
sources and are retained. Interpolated 3-hourly records often have missing
`USA_AGENCY`, so the code does not drop records on missing agency values;
selection is by the ATCF prefix.

### Pressure (`PRS`) policy

`use_pressure` controls whether minimum central pressure enters MFPCA:

* `use_pressure = NULL` (default): include `PRS` only if `season_start` is at
  or after the basin's complete-pressure start; otherwise omit `PRS` and print
  a message.
* `use_pressure = TRUE`: require `season_start >= pressure_start`; an earlier
  start is an error.
* `use_pressure = FALSE`: never include `PRS`.

With `agency = "cma"`, `CMA_PRES` is available from 1980 with year-to-year gaps
that are closed by imputation; `PRS` is then included whenever
`season_start >= 1980` (see "Data source (`agency`)").

Thus the default AL run from 2001 includes pressure, while the default WP run
from 2001 has eight element functions and no pressure. To include WP pressure,
use `--season_start=2002` (or later) with `--use_pressure=TRUE`.

### Radius of maximum wind (`RMW`) policy

`USA_RMW` is available as an optional MFPCA variable; it is **off by default**
(`use_rmw = FALSE`). `USA_RMW` is measured in nautical miles and is available
only for periods with USA pressure data, but it is missing more often. The first
season with usable `USA_RMW` is listed in the basin table above. If
`use_rmw = TRUE`, `season_start` must be at or after that season; otherwise the
code stops and asks for a later start or `use_rmw = FALSE`.

When RMW is included:

* Missing RMW values are imputed together with the remaining model variables
  (`PRS`, `VX`/`VY`); wind and position gaps are never imputed (see
  "Missing-value handling" below). Imputation uses `mice` with
  `method = "rf"`, `m` imputations (default 5), and averages all completed
  data sets; the highest-wind and pressure (when included) variables are
  predictors, which captures the generally inverse RMW–wind relationship.
* After lysis, shorter tracks are padded with `rmw_fill`. By default this is
  `"last"`: each storm's final observed (or imputed) RMW is carried forward, so
  no common upper value is imposed on all storms. A fixed value in nmile (for
  example `1000`) remains available. This reflects the tendency for the radius
  to grow as a storm weakens and the track ends.
* By default the whole RMW pipeline runs on the log scale
  (`rmw_transform = "log"`): imputation, padding, MFPCA and simulation use
  `log(RMW)`, and the simulated values are exponentiated back. The log scale
  keeps RMW strictly positive without clamping, makes the strongly
  right-skewed radius approximately symmetric, and represents the
  multiplicative RMW–wind relationship more directly. `rmw_transform =
  "identity"` runs the same pipeline on the raw nmile scale. The default output
  file name records the scale: `_rmw` for the log scale and `_rmw_identity`
  for the identity scale (for example `output/tc_sim_AL_6h_rmw.nc` and
  `output/tc_sim_AL_6h_rmw_identity.nc`).
* Simulated RMW is rounded to the nearest integer and bounded below by
  `rmw_min` (default 5 nmile). There is **no upper bound by default**
  (`rmw_max = NULL`); `rmw_max = "auto"` caps the values at the basin's maximum
  imputed RMW, and a number caps at a fixed nmile value. With no cap, the
  log-scale pipeline can occasionally produce RMW above the observed maximum
  (for example 377 nmile versus an observed 230 nmile in a WP 3-hourly,
  5000-year run); use `"auto"` or a number when the observed range must be
  respected. All variables keep the best-track units: `rmw` and
  `rmw_min`/`rmw_max` are nmile, `mws` is kt, `pres` is hPa, and `lon`/`lat`
  are degrees. RMW is omitted from the NetCDF output when it is not included
  in the model.

Typical commands:

```r
Rscript bt_sim.R --use_rmw=TRUE
Rscript bt_sim.R --use_rmw=TRUE --rmw_fill=last --impute_m=5
Rscript bt_sim.R --use_rmw=TRUE --rmw_transform=identity
Rscript bt_sim.R --use_rmw=TRUE --rmw_fill=1000 --rmw_transform=log
Rscript bt_sim.R --use_rmw=TRUE --rmw_max=auto
Rscript bt_sim.R --use_rmw=TRUE --rmw_max=230
```

### Missing-value handling (imputation rule)

The rule is the same for every `agency`: **wind and position are never
imputed** — records with a missing `USA_WIND` (or `CMA_WIND`), `LON`, or `LAT`
are dropped outright during data preparation, and the program stops if such
gaps ever reach the imputation step. Gaps in the remaining model variables
(`PRS`, `RMW`, `VX`/`VY`) are imputed with mice (`method = "rf"`, `m`
imputations averaged, default 5), and **only the missing cells are written**:
observed values are unchanged by the imputation. When no model variable has
missing values, the imputation step is skipped automatically. In the USA data
such wind gaps occur only at the track tail, so the drop merely shortens the
track and the equally spaced time grid is preserved; a few CMA storms have
internal wind gaps, and dropping them opens time holes (2 storms with 18/60 h
gaps in the current sample) — such irregularly spaced storms are dropped
entirely, because MFPCA uses the record index as the time axis.

## Data source (`agency`)

`agency` selects the best-track source. The default `usa` uses the American
fields (HURDAT2/JTWC, the behaviour described above); `agency = "cma"` uses
the China Meteorological Administration (CMA) fields and is defined only for
the western North Pacific (`basin` is forced to `WP`):

* The extracted fields are `SID`, `TRACK_TYPE`, `SEASON`, `ISO_TIME`, `LON`,
  `LAT`, `CMA_CAT`, `CMA_WIND`, `CMA_PRES`, `STORM_SPEED`, `STORM_DIR`; the
  `SID` replaces `USA_ATCF_ID` as the storm identifier.
* The modelling sample keeps `TRACK_TYPE == "main"` storms whose life history
  reaches `CMA_CAT >= 2`; `CMA_CAT = 9` (unknown) does not count.
* CMA winds are 2-minute means, still in knots. Two wind thresholds are
  derived from the data instead of the American constants: `mws_min` is the
  minimum `CMA_WIND` in the modelling sample (15 kt for the current sample),
  and the simulated-segment LMI threshold is the minimum wind at
  `CMA_CAT == 2` (26 kt for the current sample), the wind proxy of "reaching
  category 2". Simulated winds are rounded to the nearest integer, not to a
  5-kt step (`mws_round = 1`).
* CMA has no RMW: `use_rmw = TRUE` together with `agency = "cma"` is an error.
* `CMA_PRES` is present from 1980 (the start of the input file) with
  year-to-year gaps: `use_pressure` defaults to including `PRS` when
  `season_start >= 1980`, and the gaps are closed by imputation (imputation is
  skipped automatically when the model variables are complete).
* Default output names carry a `_cma` marker, e.g.
  `output/tc_sim_WP_6h_cma.nc`; `--obs_output` writes `..._cma_obs.nc` whose
  `mws`/`pres`/`cat` hold the raw `CMA_WIND`/`CMA_PRES`/`CMA_CAT`.

```r
Rscript bt_sim.R --agency=cma
```

## Temporal resolution

`time_resolution` selects 3 or 6 hourly records; the default is 6. In IBTrACS,
the 3-hourly data are interpolated from the mostly 6-hourly source reports:
positions are spline-interpolated and non-positional variables (wind,
pressure, etc.) are linearly interpolated; WMO wind and pressure reports are not
interpolated (IBTrACS v04r01 Technical Details, Sections 3 and 6). A 3-hourly run therefore
has roughly twice as many records per track, a larger B-spline basis, and much
longer MFPCA/bootstrap computations. Use it only when the extra time resolution
is needed. MFPCA may warn that there are more than 1000 univariate
eigenfunctions; this is expected for 3-hourly data.

## Quick start

From the repository root, place the IBTrACS CSV in the root (or pass
`--input`), then:

```r
Rscript bt_sim.R
```

The default output is `output/tc_sim_AL_6h.nc` (basin and resolution in the
file name; if RMW is included the suffix is `_rmw` on the default log scale,
or `_rmw_identity` with `--rmw_transform=identity`, e.g.
`output/tc_sim_AL_6h_rmw.nc`). Examples:

```r
# 100-year test, 20 ladle bootstrap replicates
Rscript bt_sim.R --nyears=100 --nboot=20 --output=output/tc_sim_AL_6h_test.nc

# 3-hourly data (slower)
Rscript bt_sim.R --time_resolution=3

# Western North Pacific without pressure (the paper's WNP setup)
Rscript bt_sim.R --basin=WP --season_start=1980 --season_end=2018 --use_pressure=FALSE

# Western North Pacific with pressure from 2002 onward
Rscript bt_sim.R --basin=WP --season_start=2002 --use_pressure=TRUE

# Optional radius of maximum wind (USA_RMW)
Rscript bt_sim.R --basin=AL --use_rmw=TRUE

# CMA fields (WP only; life history reaches CMA_CAT >= 2)
Rscript bt_sim.R --agency=cma
```

## Command-line options

The values in the Option column are examples; omitting an option uses the
default value in the Default column (which matches `default_config()` in
`R/config.R`).

| Option (example) | Default | Meaning |
|---|---|---|
| `--input=PATH` | `ibtracs.since1980.list.v04r01.csv` | IBTrACS CSV path |
| `--output=PATH` | `output/tc_sim_<BASIN>_<res>h[_rmw|_rmw_identity].nc` | NetCDF output path |
| `--obs_output=auto` | `NULL` (not written) | Raw observation NetCDF path; `auto` uses `output/tc_sim_<BASIN>_<res>h[_rmw]_obs.nc` |
| `--basin=AL` | `AL` | Basin prefix: `AL`, `EP`, `CP`, `WP`, `IO`, `SH` |
| `--agency=usa` | `usa` | Data source: `usa` (HURDAT2/JTWC) or `cma` (WP only; see below) |
| `--season_start=2001` | `2001` | First season |
| `--season_end=2025` | `NULL` (latest available) | Last season |
| `--use_pressure=TRUE` | `NULL` (automatic) | Include/require `PRS` (`FALSE` excludes it) |
| `--use_rmw=TRUE` | `FALSE` | Include `USA_RMW` as an MFPCA variable |
| `--time_resolution=6` | `6` | 3 or 6 hourly records |
| `--min_track_length=2` | `2` | Minimum observed-track records after first valid wind |
| `--min_segment_length=2` | `2` | Minimum number of records in a simulated segment |
| `--nyears=1000` | `1000` | Number of simulated years |
| `--nboot=206` | `NULL` (current sample: 206) | Ladle bootstrap replicates (`floor(n / 2)`) |
| `--p=rank` | `rank` | Ladle `p` rule: `rank` or `basis` |
| `--fixed_rank=14` | `NULL` (ladle estimate) | Override the ladle estimate of `d` |
| `--impute_m=5` | `5` | Number of mice imputations; all are averaged |
| `--pressure_fill=auto` | `NULL` (`auto`) | Post-lysis pressure: basin maximum or hPa value |
| `--rmw_transform=log` | `log` | RMW pipeline scale: `identity` or `log` |
| `--rmw_fill=last` | `last` | Post-lysis RMW padding: `last` or a number in nmile |
| `--rmw_min=5` | `5` | Minimum simulated RMW in nmile |
| `--rmw_max=NULL` | `NULL` (no cap) | Maximum simulated RMW: `NULL` (no cap), `auto` (basin maximum), or nmile value |
| `--seed=7654321` | component-specific (see below) | Reset imputation, ladle, occurrence, and simulation seeds |
| `--no_impute=TRUE` | `FALSE` | Disable imputation and fail if missing values remain |
| `--diagnostics=FALSE` | `TRUE` | Disable diagnostics output |
| `--plot_ladle=FALSE` | `TRUE` | Disable the ladle plot |
| `--save_model=FALSE` | `TRUE` | Disable the fitted model RDS |
| `--verbose=FALSE` | `TRUE` | Disable progress messages |

The individual default seeds are `1234567` for imputation, `7654321` for the
ladle bootstrap, `2345678` for the occurrence simulation, and `7654321` for
the track simulation. Passing `--seed` sets all four to the same value.

Relative paths are resolved relative to the directory containing `bt_sim.R`.
The full configuration is in `R/config.R`.

## Output

The NetCDF file uses `(rec, num)` for time and storm, and `(nchar, num)` for the
storm identifier:

| Variable | Units | Description |
|---|---|---|
| `sid` | | Storm ID (`simulation_year-segment_index`) |
| `year` | years | Simulation year (non-leap) |
| `date` | days | Day of year, 1–365 |
| `hour` | hours | UTC hour (`0, 6, 12, 18` for 6-hourly; every 3 h for 3-hourly) |
| `lon`, `lat` | degrees | Centre coordinates |
| `mws` | knots | Maximum sustained wind speed |
| `pres` | hPa | Minimum sea-level pressure (omitted if `PRS` is not modelled) |
| `rmw` | nmile | Radius of maximum wind, integer (omitted if `RMW` is not modelled) |
| `spd` | knots | Storm translation speed |
| `dir` | degrees | Storm translation direction (clockwise from north) |

Simulated segments shorter than `min_segment_length` (default 2 records) are
dropped. Speed uses forward/backward differences at the first/last record and
centred differences in the interior; direction is computed toward the next
record, except the last record, which uses a backward difference from the
previous record. A two-record segment therefore has complete speed and
direction. This is a separate setting from the observed-track
`min_track_length`.

For output `output/tc_sim_AL_6h.nc` (or `..._rmw.nc` / `..._rmw_identity.nc`),
the diagnostic files in the same directory are prefixed with the output stem: `_ladle_curve.csv`, `_model_summary.txt`,
`_sessionInfo.txt`, `_ladle_plot.png`, and (by default) `_model.rds`. The model
RDS is needed by the track-comparison plotting script.

With `--obs_output` (a path or `auto`), the raw, unimputed observation records
of the modelling sample are also written to a NetCDF file (`..._obs.nc`). The
record set matches the modelling sample (same basin, period, resolution,
first-wind trimming, and LMI filtering) and the variables match the simulation
output (`sid`, `year`, `date`, `hour`, `lon`, `lat`, `mws`, `pres`, `spd`,
`dir`, plus `rmw` when RMW is modelled), but every gap is kept as `NA`: nothing
is imputed or filled after lysis. This file supports imputation diagnostics and
provides the most original observational basis for evaluating simulated
tracks.

## Track comparison figures

The repository includes a Figure 3-style plotting program. It overlays observed
best tracks (red) with fitted tracks (blue, top panel) and with simulated tracks
(blue, bottom panel). The simulation and model files are read from
`output/tc_sim_<BASIN>_<res>h[_rmw|_rmw_identity].nc` and the corresponding
`_model.rds`.

```r
# AL comparison figure (uses saved model and simulation)
Rscript scripts/plot_fig3.R --basin=AL

# WP comparison figure
Rscript scripts/plot_fig3.R --basin=WP

# both basins
Rscript scripts/plot_fig3.R --basin=all

# a model that included RMW
Rscript scripts/plot_fig3.R --basin=AL --use_rmw=TRUE

# a model that included RMW on the raw nmile scale
Rscript scripts/plot_fig3.R --basin=AL --use_rmw=TRUE --rmw_transform=identity
```

The program writes `figures/fig3_AL.png` and `figures/fig3_WP.png`. The axes
follow Yang et al. (2021): AL covers 110°W–10°E and 10–70°N; WP covers
100°E–180°E and 0–50°N. WP tracks that cross the date line are clipped at the
180°E boundary. In the upper panels the observed and fitted tracks nearly
coincide, so the red observations largely cover the blue fitted lines, as in
the paper's Figure 3.

![AL observed, fitted, and simulated tracks](figures/fig3_AL.png)

![WP observed, fitted, and simulated tracks](figures/fig3_WP.png)

The figures shown here use the current IBTrACS v04r01 sample (AL: 2001–2025,
6-hourly, 412 storms, pressure included; WP: 2001–2025, 6-hourly, 609 storms,
no pressure) and 1,000 simulated years for each basin.

## Differences from Yang et al. (2021)

This implementation follows the model in the paper but makes the following
choices explicit and configurable:

* **Data version and period.** The code uses IBTrACS v04r01 (through 2025) by
  default and starts in 2001; the paper used 1980–2019 for AL and 1980–2018 for
  WP. All periods are configurable.
* **Basin coverage.** For `agency = "usa"`, only the HURDAT2/JTWC basins listed
  above are accepted; `agency = "cma"` selects the WP basin from the CMA
  fields.
* **Pressure availability.** `PRS` is included only when the requested period
  starts at or after the basin's complete-pressure start; otherwise it is
  omitted. The paper used pressure for AL and excluded it for WP.
* **Temporal resolution.** Both 6-hourly (default) and interpolated 3-hourly
  records are supported. The paper used 6-hourly data.
* **Radius of maximum wind.** `USA_RMW` is an optional MFPCA variable, off by
  default. When enabled, missing values are multiply imputed with all mice
  imputations averaged, and post-lysis padding uses each storm's final RMW by
  default (`rmw_fill = "last"`); a fixed radius can also be specified. The RMW
  pipeline runs on the log scale by default (`rmw_transform = "log"`; use
  `"identity"` for the raw scale). Simulated RMW is written as an integer and
  bounded below by `rmw_min` (5 nmile); there is no upper bound by default
  (`rmw_max = NULL`), with `"auto"` and fixed nmile caps available.
* **LMI threshold.** The text threshold of 34 kt is implemented as 35 kt because
  USA winds and simulated MWS are multiples of 5 kt; `lmi_threshold` is
  configurable. For `agency = "cma"`, the threshold is the minimum wind at
  `CMA_CAT == 2` in the modelling sample (34 kt for the current sample), and
  simulated winds are rounded to the nearest integer.
* **Post-lysis pressure.** Pressure after lysis is, by default, the maximum
  imputed `USA_PRES` in the basin's modelling sample; it can be overridden with
  `pressure_fill` (or `--pressure_fill`). The paper used 1021.36 hPa from the
  Knaff–Zehr wind–pressure relationship. For the current samples, the basin
  maxima are AL 1024, EP 1021, CP 1018 and WP/IO/SH 1014 hPa. (`agency = "cma"`
  uses the maximum imputed `CMA_PRES` instead.)
* **Occurrence sample.** Annual counts are computed from the same LMI-filtered
  track sample and include zero-count seasons.
* **Date post-processing.** The paper notes that inverse-trigonometric dates
  need not be strictly regular; this implementation regularises them to regular
  time steps by default. Set `regularize_dates = FALSE` to retain the raw
  inverse-trigonometric days.
* **Ladle implementation.** MFPCA eigenvectors are converted from the
  coefficient-space representation to function-space orthonormal coordinates
  before computing bootstrap subspace overlaps; `p = "rank"` is the default
  (the number of nonzero covariance eigenvalues), and bootstrap resampling uses
  sampling with replacement. The bootstrap sample size is `floor(n / 2)`, as in
  Luo and Li (2016). This is an MFPCA-specific implementation of the published
  method, not a copy of the supplement's multi-method R function.
* **Reproducibility and outputs.** Each stochastic step has its own seed; output
  names include the basin and time resolution; diagnostics and the fitted model
  are written separately for each basin.
* **CMP occurrence model.** Implemented with `COMPoissonReg::glm.cmp`, following
  Sellers and Shmueli (2010).

## Validation

On the current AL sample (2001–2025, 412 storms, 96 six-hourly records, nine
element functions, `M+ = 882`, covariance rank 411), 206 bootstrap replicates
(seed 7654321) give a ladle estimate of `d = 14`. The paper's 1980–2019 AL
sample (513 storms) reports `d = 22`; the difference is due to the period and
sample size, not to a different method. On the WP sample (2001–2025, 609
storms, eight element functions, rank 402), 304 bootstrap replicates give
`d = 21`; the paper's 1980–2018 WP sample (1,035 storms) reports `d = 22`.

An AL run with RMW included uses ten element functions (`M+ = 980`, rank 411),
the default log-scale RMW pipeline (`rmw_transform = "log"`), per-storm
`rmw_fill = "last"`, automatic `pressure_fill` (1024 hPa), `m = 5` imputations,
`rmw_min = 5`, no upper bound (the `rmw_max = NULL` default) and 206 bootstrap
replicates. It gives `d = 15` and the simulated RMW distribution is close to
the observations:

| RMW statistic | Observed | Simulated |
|---|---:|---:|
| median | 40 | 38 |
| 90th percentile | 90 | 79 |
| 99th percentile | 150 | 146 |
| maximum | 400 | 759 |
| records at 5 nmile | 0.9% | 0.41% |

Without a cap, 29 of 523,113 simulated records exceed the observed maximum of
400 nmile (the largest is 759 nmile); `rmw_max = "auto"` (or `--rmw_max=400`)
truncates exactly those records to 400 nmile. The simulated log(RMW) skewness
is -0.27, matching the observed -0.27, and the correlation between simulated
`mws` and `rmw` is -0.40 (log-scale -0.53), compared with -0.42 (-0.57) in the
observations. The raw-scale option (`rmw_transform = "identity"`) gives similar
quantiles but piles up 8.6% of records at the 5 nmile lower bound. An earlier
sensitivity test with a fixed `rmw_fill = 1000` produced a much heavier tail
(maximum 1447 nmile and 13.7% of records above 400 nmile) and is not the
default.

The WP run with RMW included uses nine element functions (no pressure,
`M+ = 738`, rank 445, 304 bootstrap replicates, log-scale defaults) and gives
`d = 14`. Simulated RMW has median 29 vs 30, 90th percentile 54 vs 50, 99th
percentile 86 vs 100 and maximum 263 vs 230 nmile (default: no upper bound;
`rmw_max = "auto"` would cap at 230 nmile), and only 0.23% sit at the 5 nmile
floor. Correlations are -0.56 (-0.65 on the log scale) against -0.57 (-0.69)
in the observations.

The helper tests are:

```r
Rscript tests/test-helpers.R
```

## Limitations

* Random-forest multiple imputation with averaged completed data sets is a
  pragmatic choice for missing values; the averaging preserves a single
  completed data set for MFPCA but does not propagate imputation uncertainty
  through the principal-component or order-selection steps.
* The optional RMW variable is sensitive to the post-lysis padding. The default
  per-storm `"last"` padding reproduces the observed RMW distribution well on
  the current AL sample, but a fixed value such as 1000 nmile can produce a
  substantially heavier tail; treat fixed-value RMW runs as sensitivity tests.
* The ladle choice `p = "rank"` versus `p = "basis"` is a finite-sample
  sensitivity choice. `p = "basis"` can place the minimum at the upper search
  boundary for the current sample; the default follows the nonzero-eigenvalue
  convention.
* The 3-hourly option is interpolated source data and is computationally much
  more expensive than the 6-hourly default.
* Pressure is omitted rather than reconstructed with a wind–pressure
  relationship for basins/time periods without pressure. If pressure is needed
  there, apply an appropriate WPR after simulation.
* One basin is fitted at a time. Separate runs are required for AL, WP, etc.
* The IBTrACS file is updated over time; record the file version and download
  date with the results.

## References

* Happ, C., & Greven, S. (2018). Multivariate functional principal component
  analysis for data observed on different (dimensional) domains. *Journal of
  the American Statistical Association*, 113(522), 649–659.
  https://doi.org/10.1080/01621459.2016.1273115
* Knapp, K. R., et al. (2010). The International Best Track Archive for Climate
  Stewardship (IBTrACS). *Bulletin of the American Meteorological Society*,
  91(3), 363–376.
* Luo, W., & Li, B. (2016). Combining eigenvalues and variation of eigenvectors
  for order determination. *Biometrika*, 103(4), 875–887.
  https://doi.org/10.1093/biomet/asw051
* Sellers, K. F., & Shmueli, G. (2010). A flexible regression model for count
  data. *Annals of Applied Statistics*, 4(2), 943–961.
  https://doi.org/10.1214/09-AOAS306
* Yang, C., Xu, J., & Yin, J. (2021). Stochastic simulation of tropical cyclones
  for risk assessment at one go: A multivariate functional PCA approach.
  *Earth and Space Science*, 8, e2021EA001748.
  https://doi.org/10.1029/2021EA001748
* IBTrACS version 4r01 Technical Details (NOAA/NCEI, updated April 2025).

## License

The project code is released under the MIT License (see [LICENSE](LICENSE)).
Copyright (c) 2026 Chi Yang.
The separately installed R packages
remain under their own licenses, listed in the dependency table above; the MIT
license does not alter those terms. The IBTrACS data, reference PDFs, and
simulated outputs have their own terms and should not be committed without
checking them.
