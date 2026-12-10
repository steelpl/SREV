# SREV: Square Root of Error Variance for multi-model projections

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=steelpl/SREV&file=examples/example1_single_cell.m)

![SREV in three steps: 45 projections disagree, measure their spread at each percentile, split the spread into model, scenario and ensemble shares](docs/figures/srev_banner.png)

*SREV in three steps, on the synthetic example: (1) 5 models x 3 scenarios
x 3 members give 45 different projections; (2) their spread is measured at
each percentile of daily rainfall; (3) the spread is split into model,
scenario and ensemble shares. Towards the maximum, the scenario and
ensemble shares grow (here the ensemble share is mostly sampling noise of
the maximum; see `docs/METHOD.md`). Drawn by `docs/make_banner.m`.*

MATLAB code for the Square Root of Error Variance (SREV) uncertainty
decomposition used in

> Kim, S., Eghdamirad, S., Sharma, A., and Kim, J. H. (2020).
> Quantification of uncertainty in projections of extreme daily
> precipitation. *Earth and Space Science*, 7(8), e2019EA001052.
> https://doi.org/10.1029/2019EA001052

SREV measures the spread of an ensemble of projections at a given
percentile and splits it into **model**, **scenario** and **ensemble**
(initialisation) components. Working in percentile space lets the
uncertainty vary with magnitude, so extremes (P95 to P100) and the mean
can be compared directly.

## About the paper

Kim et al. (2020) applied SREV to 45 CMIP5 daily precipitation
projections (5 GCMs x 3 RCPs x 3 ensemble members, 2006 to 2100,
regridded to 2.5 deg) and assessed uncertainty in the 95th, 99th, 99.9th
and 100th percentiles over global land. Two findings motivate the
percentile-based approach:

- Relative uncertainty is higher in dry regions (e.g. the Sahara, the
  Middle East, parts of Australia) than in wet regions, and depends on
  the region rather than on the amount of mean precipitation.
- Scenario and ensemble (initialisation) components contribute more to
  the uncertainty of the maximum daily precipitation than to that of
  mean or less extreme precipitation, where the model component
  dominates.

The SREV metric was introduced by Woldemeskel et al. (2012) for monthly
CMIP3 projections and extended in Woldemeskel et al. (2014, 2016) and
Eghdamirad et al. (2016).

The original analysis code was not available; this is a fresh
implementation from Section 2.2 of the R2 manuscript, verified against
the equations (see `docs/METHOD.md` and `tests/`).

## Quick start

**In the browser (no installation).** Click **Open in MATLAB Online**
above, sign in with a MathWorks account (a free account is enough) and
accept the clone into MATLAB Drive. `examples/example1_single_cell.m`
opens; press **Run**. It takes about 20 s and shows the figure below;
`examples/example2_grid.m` takes about 30 s. The free basic version of
MATLAB Online allows 20 hours per month, 15 minutes of continuous
computation and a 15-minute idle timeout, which these examples fit
easily.

**In a local MATLAB (R2016b or later).** Clone or download the
repository and run

```matlab
run('examples/example1_single_cell.m')
run('examples/example2_grid.m')
addpath('tests'); run_tests
```

**In your own code:**

```matlab
addpath('src');

% P: daily series at one grid cell, [nT nM nS nE] (time x model x scenario x ensemble)
pct = [95 99 99.9 100];
X = srev_percentiles(P, pct);      % [nM nS nE nP]
R = srev_components(X);            % Eqs. (1)-(4)

R.M, R.S, R.E, R.T                 % SREV by source and total (mm/day)
R.relT                             % relative total SREV = SREV_T / mean
C = srev_contribution(R);          % share of each source (%)
```

For gridded data, fill `X` cell by cell as `[nM nS nE nP nLat nLon]` and
call `srev_components(X)` once; every output field is then
`[nP nLat nLon]` (see `examples/example2_grid.m`).

## Functions (`src/`)

| Function | Purpose |
|---|---|
| `srev_percentiles` | Percentiles of each projection, `[nT nM nS nE]` to `[nM nS nE nP]` |
| `srev_quantile` | Toolbox-free percentile matching MATLAB `prctile` |
| `srev_components` | Model, scenario, ensemble and total SREV, relative SREV, Eqs. (1)-(4) |
| `srev_contribution` | Percentage share of each source (variance or linear) |
| `srev_to_timeseries` | Assign SREV to every time step through its percentile |
| `srev_area_mean` | cos(latitude)-weighted regional mean with a mask |

## Requirements

Base MATLAB only (R2016b or later, for implicit expansion); no toolbox.
`matlab.codetools.requiredFilesAndProducts` on both examples and the
tests lists MATLAB alone. Percentiles use `srev_quantile`, a short
implementation of the `prctile` definition, so the Statistics and
Machine Learning Toolbox is not needed. GNU Octave 8.4 also runs
everything (its random numbers differ, so the synthetic example values
differ slightly from those below).

## Examples (`examples/`)

Both examples use synthetic daily precipitation from
`make_synthetic_projections.m` (5 models x 3 scenarios x 3 members), not
CMIP data.

**`example1_single_cell.m`**: one cell, 95 years. Prints SREV for P95,
P99, P99.9, P100 and the mean; plots relative SREV against percentile,
source shares, absolute SREV in the upper tail and annual maxima with
their SREV.

```
Stat     Mean(mm)    relM    relS    relE    relT |   M(%)   S(%)   E(%)
P95         17.35   0.527   0.081   0.017   0.533 |   97.6    2.3    0.1
P99         37.56   0.382   0.105   0.022   0.397 |   92.7    7.0    0.3
P99.9       71.97   0.317   0.127   0.041   0.344 |   84.9   13.7    1.4
P100       150.47   0.337   0.232   0.170   0.443 |   57.8   27.5   14.7
Mean         3.22   0.637   0.081   0.016   0.642 |   98.3    1.6    0.1
```

(MATLAB R2025b.) The ensemble members here differ only by random seed,
so the ensemble share at P100 (15 percent) is sampling noise of the
maximum. See `docs/METHOD.md`, Section 3.2.

![Example 1](docs/figures/example1_single_cell.png)

**`example2_grid.m`**: 10 x 16 cells at 2.5 deg, 30 years, dry west and
wet east. Shows the gridded call, maps in the layout of Figure 1 and
regional aggregation with `srev_area_mean`.

![Example 2](docs/figures/example2_grid.png)

## Tests and checks

```matlab
addpath('tests'); run_tests
```

11 checks, including an exact additive case (each component equals the
standard deviation of its effect), literal loops over Eqs. (1)-(3),
trailing-dimension consistency, the `prctile` definition and the
time-series mapping.

Checks on MATLAB R2025b Update 5 (Windows), 8 December 2026:

| Check | Result |
|---|---|
| `run_tests` | 11 of 11 passed, 0.5 s |
| `srev_quantile` vs `prctile` (450 random cases with ties, NaN, n = 1 to 34675) | max abs difference 1.1e-14 |
| `requiredFilesAndProducts` (both examples and tests) | MATLAB only |
| `example1_single_cell` (95 years, 45 series) | 20.5 s |
| `example2_grid` (160 cells, 30 years) | 31.1 s |

The same tests pass in GNU Octave 8.4.

## Using CMIP data

1. Regrid all projections to one grid (conservative remapping, e.g.
   `cdo remapcon2`).
2. Use a balanced set: every model has every scenario and member.
3. Read each file with `ncread`, loop over cells, and fill
   `X(:, :, :, :, r, c) = srev_percentiles(P, pct)`, where `P` is
   `[nT nM nS nE]` for that cell. Align calendars first (365-day, 360-day
   and Gregorian models differ in length; pad with NaN).

## Notes

Implementation choices where the manuscript is not explicit
(percentile definition, contribution formula, dry days), the
no-interaction assumption, and the effect of sampling noise on every
component are documented in `docs/METHOD.md`. Open items are in
`TODO.md`.

## Citation

If you use this code, please cite the paper:

> Kim, S., Eghdamirad, S., Sharma, A., and Kim, J. H. (2020).
> Quantification of uncertainty in projections of extreme daily
> precipitation. *Earth and Space Science*, 7(8), e2019EA001052.
> https://doi.org/10.1029/2019EA001052

```bibtex
@article{Kim2020SREV,
  author  = {Kim, Seokhyeon and Eghdamirad, Sajjad and Sharma, Ashish and Kim, Joong Hoon},
  title   = {Quantification of Uncertainty in Projections of Extreme Daily Precipitation},
  journal = {Earth and Space Science},
  year    = {2020},
  volume  = {7},
  number  = {8},
  pages   = {e2019EA001052},
  doi     = {10.1029/2019EA001052}
}
```

and the original SREV method:

> Woldemeskel, F. M., Sharma, A., Sivakumar, B., and Mehrotra, R.
> (2012). An error estimation method for precipitation and temperature
> projections for future climates. *Journal of Geophysical Research:
> Atmospheres*, 117. https://doi.org/10.1029/2012JD018062

```bibtex
@article{Woldemeskel2012SREV,
  author  = {Woldemeskel, F. M. and Sharma, A. and Sivakumar, B. and Mehrotra, R.},
  title   = {An Error Estimation Method for Precipitation and Temperature Projections for Future Climates},
  journal = {Journal of Geophysical Research: Atmospheres},
  year    = {2012},
  volume  = {117},
  doi     = {10.1029/2012JD018062}
}
```

Related references cited in `docs/METHOD.md`:

- Woldemeskel, F. M., Sharma, A., Sivakumar, B., and Mehrotra, R.
  (2014). A framework to quantify GCM uncertainties for use in impact
  assessment studies. *Journal of Hydrology*, 519, 1453-1465.
  https://doi.org/10.1016/j.jhydrol.2014.09.025
- Woldemeskel, F. M., Sharma, A., Sivakumar, B., and Mehrotra, R.
  (2016). Quantification of precipitation and temperature uncertainties
  simulated by CMIP3 and CMIP5 models. *Journal of Geophysical Research:
  Atmospheres*, 121(1), 3-17. https://doi.org/10.1002/2015JD023719
- Eghdamirad, S., Johnson, F., Woldemeskel, F., and Sharma, A. (2016).
  Quantifying the sources of uncertainty in upper air climate variables.
  *Journal of Geophysical Research: Atmospheres*, 121(8), 3859-3874.
  https://doi.org/10.1002/2015JD024341
- Jones, P. W. (1999). First- and second-order conservative remapping
  schemes for grids in spherical coordinates. *Monthly Weather Review*,
  127(9), 2204-2210.

GitHub also reads `CITATION.cff` for the "Cite this repository" button.


## License

MIT License. See [LICENSE](LICENSE).
