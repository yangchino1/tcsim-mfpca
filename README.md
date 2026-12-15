# TCsim: full-track tropical cyclone simulation with MFPCA

This repository implements the multivariate functional principal component
analysis (MFPCA) full-track simulation of

> Yang, C., Xu, J., & Yin, J. (2021). Stochastic simulation of tropical cyclones
> for risk assessment at one go: A multivariate functional PCA approach.
> *Earth and Space Science*, 8, e2021EA001748.
> https://doi.org/10.1029/2021EA001748

Each storm is represented by element functions along its lifetime (longitude,
latitude, maximum wind speed, minimum pressure when available, sine/cosine of
the day of year, zonal/meridional translation components, and relative
lifetime). MFPCA gives a finite-dimensional Karhunen–Loève representation. The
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

Only the combined coverage of the USA HURDAT2 and JTWC best-track archives is
supported. The basin is selected by the first two letters of `USA_ATCF_ID`
(the IBTrACS ATCF identifier); the `USA_AGENCY` values in IBTrACS are used to
verify that a basin belongs to this coverage.

| Basin | ATCF prefix | USA archives in IBTrACS | `USA_AGENCY` values | Complete `USA_PRES` from |
|---|---|---|---|---|
| North Atlantic | `AL` | HURDAT2 | `hurdat_atl` | 1992 |
| Eastern North Pacific | `EP` | HURDAT2 / JTWC | `hurdat_epa`, `jtwc_ep` | 2001 |
| Central North Pacific | `CP` | HURDAT2 / JTWC | `hurdat_epa`, `jtwc_cp` | 2001 |
| Western North Pacific | `WP` | JTWC | `jtwc_wp` | 2002 |
| North Indian Ocean | `IO` | JTWC | `jtwc_io` | 2002 |
| Southern Hemisphere | `SH` | JTWC | `jtwc_sh` | 2002 |

The first season with complete `USA_PRES` coverage is taken from the v04r01
file (6-hourly main-track records, issue of April 2025). Basins outside this
table (for example `SL`) are rejected. In IBTrACS, `USA_AGENCY` can be `atcf`
or `cphc` on some individual segments; these are USA sources and are retained.
Interpolated 3-hourly records often have missing `USA_AGENCY`, so the code does
not drop records on missing agency values; selection is by the ATCF prefix.

### Pressure (`PRS`) policy

`use_pressure` controls whether minimum central pressure enters MFPCA:

* `use_pressure = NULL` (default): include `PRS` only if `season_start` is at
  or after the basin's complete-pressure start; otherwise omit `PRS` and print
  a message.
* `use_pressure = TRUE`: require `season_start >= pressure_start`; an earlier
  start is an error.
* `use_pressure = FALSE`: never include `PRS`.

Thus the default AL run from 2001 includes pressure, while the default WP run
from 2001 has eight element functions and no pressure. To include WP pressure,
use `--season_start=2002` (or later) with `--use_pressure=TRUE`.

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
file name). Examples:

```r
# 100-year test, 20 ladle bootstrap replicates
Rscript bt_sim.R --nyears=100 --nboot=20 --output=output/tc_sim_AL_6h_test.nc

# 3-hourly data (slower)
Rscript bt_sim.R --time_resolution=3

# Western North Pacific without pressure (the paper's WNP setup)
Rscript bt_sim.R --basin=WP --season_start=1980 --season_end=2018 --use_pressure=FALSE

# Western North Pacific with pressure from 2002 onward
Rscript bt_sim.R --basin=WP --season_start=2002 --use_pressure=TRUE
```

## Command-line options

| Option | Meaning |
|---|---|
| `--input=PATH` | IBTrACS CSV path |
| `--output=PATH` | NetCDF output path (default `output/tc_sim_<BASIN>_<res>h.nc`) |
| `--basin=AL` | Basin prefix: `AL`, `EP`, `CP`, `WP`, `IO`, `SH` |
| `--season_start=2001` | First season |
| `--season_end=2025` | Last season (default: latest available) |
| `--use_pressure=TRUE` | Include/require `PRS` (`FALSE` excludes it; unset = automatic) |
| `--time_resolution=6` | 3 or 6 hourly records |
| `--nyears=1000` | Number of simulated years |
| `--nboot=206` | Ladle bootstrap replicates (default `floor(n / 2)`) |
| `--p=rank` | Ladle `p` rule: `rank` (default) or `basis` |
| `--fixed_rank=14` | Override the ladle estimate of `d` |
| `--seed=7654321` | Reset imputation, ladle, occurrence, and simulation seeds |
| `--no_impute=TRUE` | Fail instead of imputing missing values |
| `--diagnostics=FALSE` | Do not write diagnostics |
| `--plot_ladle=FALSE` | Do not write the ladle plot |
| `--save_model=FALSE` | Do not write the fitted model RDS |
| `--verbose=FALSE` | Suppress progress messages |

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
| `spd` | knots | Storm translation speed |
| `dir` | degrees | Storm translation direction (clockwise from north) |

For output `output/tc_sim_AL_6h.nc`, the diagnostic files in the same directory
are prefixed with `tc_sim_AL_6h`: `_ladle_curve.csv`, `_model_summary.txt`,
`_sessionInfo.txt`, `_ladle_plot.png`, and (by default) `_model.rds`. The model
RDS is needed by the track-comparison plotting script.

## Track comparison figures

The repository includes a Figure 3-style plotting program. It overlays observed
best tracks (red) with fitted tracks (blue, top panel) and with simulated tracks
(blue, bottom panel). The simulation and model files are read from
`output/tc_sim_<BASIN>_<res>h.nc` and `output/tc_sim_<BASIN>_<res>h_model.rds`.

```r
# AL comparison figure (uses saved model and simulation)
Rscript scripts/plot_fig3.R --basin=AL

# WP comparison figure
Rscript scripts/plot_fig3.R --basin=WP

# both basins
Rscript scripts/plot_fig3.R --basin=all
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
* **Basin coverage.** Only the HURDAT2/JTWC basins listed above are accepted.
* **Pressure availability.** `PRS` is included only when the requested period
  starts at or after the basin's complete-pressure start; otherwise it is
  omitted. The paper used pressure for AL and excluded it for WP.
* **Temporal resolution.** Both 6-hourly (default) and interpolated 3-hourly
  records are supported. The paper used 6-hourly data.
* **LMI threshold.** The text threshold of 34 kt is implemented as 35 kt because
  USA winds and simulated MWS are multiples of 5 kt; `lmi_threshold` is
  configurable.
* **Post-lysis pressure.** Pressure after lysis is 1021.36 hPa (Knaff–Zehr MSLP),
  matching the paper.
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

The helper tests are:

```r
Rscript tests/test-helpers.R
```

## Limitations

* Single random-forest imputation is a pragmatic choice for missing values;
  for basins with substantial missing pressure or wind, multiple imputation or
  a temporal model would be preferable.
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
Copyright (c) 2026 Chi Yang, Faculty of Geographical Science, Beijing Normal University.
The separately installed R packages
remain under their own licenses, listed in the dependency table above; the MIT
license does not alter those terms. The IBTrACS data, reference PDFs, and
simulated outputs have their own terms and should not be committed without
checking them.
