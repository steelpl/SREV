# SREV method notes

This note maps the manuscript to the code, lists the implementation
choices where the manuscript is not explicit, and records the
assumptions and caveats that matter when interpreting the output.

Source: Kim, S., Eghdamirad, S., Sharma, A., and Kim, J. H. (2020),
Quantification of uncertainty in projections of extreme daily
precipitation, Earth and Space Science, 7(8), e2019EA001052,
doi:10.1029/2019EA001052 (Section 2.2; revision R2 manuscript used here).
The SREV metric itself is from Woldemeskel et al. (2012, 2014, 2016).

## 1. Workflow and code

| Step | Manuscript (Section 2.2) | Code |
|---|---|---|
| 0 | Regrid all projections to a common 2.5 deg grid | not included (preprocessing; see 3.4) |
| 1 | Convert each projection to percentiles at each cell | `srev_percentiles`, `srev_quantile` |
| 2 | SREV by source at each percentile, Eqs. (1) to (3) | `srev_components` (fields `M`, `S`, `E`) |
| 3 | Total SREV, Eq. (4) | `srev_components` (field `T`) |
| 4 | Relative SREV = SREV / mean of all projections | `srev_components` (fields `relM` ... `relT`) |
| 5 | Transfer SREV back to time via the percentile of each value | `srev_to_timeseries` |
| 6 | Regional aggregation (22 Giorgi and Francisco regions) | `srev_area_mean` (user supplies masks) |
| 7 | Share of each source (Figures 5 and S3c) | `srev_contribution` |

Notation: model i = 1..nM, scenario j = 1..nS, ensemble member
k = 1..nE, percentile p. With x(i,j,k,p) the p-th percentile of
projection (i,j,k):

- Eq. (1) SREV_M^2 = sum over j,k,i of (x - mean over i)^2 / (nS nE (nM - 1))
- Eq. (2) SREV_S^2 = sum over k,i,j of (x - mean over j)^2 / (nE nM (nS - 1))
- Eq. (3) SREV_E^2 = sum over i,j,k of (x - mean over k)^2 / (nM nS (nE - 1))
- Eq. (4) SREV_T^2 = SREV_M^2 + SREV_S^2 + SREV_E^2

Each component is the pooled within-group standard deviation along one
factor. The code is checked against literal loops over Eqs. (1) to (3)
in `tests/run_tests.m`.

## 2. Implementation choices (not stated in the manuscript)

1. **Percentile definition.** The manuscript does not name one. The code
   uses MATLAB's `prctile` default (sorted values at 100(r - 0.5)/n,
   linear interpolation, end values held), implemented without the
   Statistics Toolbox. P100 is the series maximum, as in the paper.
2. **Dry days.** Percentiles are taken over all days, so low percentiles
   are zero in dry climates and their relative SREV is undefined (NaN).
   For wet-day percentiles, set dry days to NaN before calling
   `srev_percentiles`.
3. **Contribution formula.** Figures 5 and S3c report the share of each
   source without a formula. The default here is the variance share
   SREV_x^2 / SREV_T^2, which follows from Eq. (4) and sums to 100. The
   alternative `'linear'` share SREV_x / (SREV_M + SREV_S + SREV_E) is
   available. Check which one the original code used.
4. **Figure 1, left column.** The text reads "the mean values of the
   precipitation more than the percentiles", which could mean the mean of
   exceedances. The worked example in the same paragraph (mean of the 45
   maxima) indicates the ensemble mean of the percentile value, which is
   what `R.mean` returns.
5. **Regional relative SREV.** "Average relative SREV for each region"
   is implemented as the area-weighted mean of cell-wise ratios
   (`srev_area_mean(R.relT, ...)`). The ratio of regional means is a
   different quantity and gives different values in heterogeneous
   regions.
6. **Back-transfer to time.** The manuscript does not say which series
   defines the percentile of each time step. `srev_to_timeseries` works on
   any one series (a projection or the ensemble mean); ties such as dry
   days share their mean rank.

## 3. Assumptions and caveats

### 3.1 No interaction (Eq. 4)

Eq. (4) adds the three components as if the sources were independent.
The manuscript acknowledges this (Section 3.3) and cites interaction
shares of 13 to 23 percent from Eghdamirad et al. (2016).

### 3.2 Sampling noise enters every component

Each projection is one finite realisation. If x(i,j,k) = mu + a_i + b_j
+ c_k + e(i,j,k), with e independent noise of variance s^2, then the
expected squared component is the variance of its effect plus s^2 for
every source:

- E[SREV_M^2] = var(a) + s^2
- E[SREV_S^2] = var(b) + s^2
- E[SREV_E^2] = var(c) + s^2

A Monte Carlo check (20000 replicates, var(a) = 10.3, var(b) = 4.08,
var(c) = 0, s = 1) gave 10.30, 5.08 and 1.00, matching these
expressions. Two consequences:

- Eq. (4) counts the noise three times. In that check, mean SREV_T^2 was
  16.4 while the mean variance of the 45 values was 11.4.
- For P100 the noise is large, because a 95-year maximum is a single
  order statistic. In `examples/example1_single_cell.m` the ensemble
  members differ only by random seed (no initialisation effect), yet the
  ensemble share rises from 0.1 percent at P95 to 15 percent at P100
  (MATLAB R2025b; 19 percent with the Octave random stream).
  Part of the higher scenario and ensemble uncertainty at P100 reported
  in the paper may therefore be sampling noise rather than a scenario or
  initialisation signal. Separating the two needs a noise estimate, for
  example from a block bootstrap of each series or from a balanced
  three-way ANOVA with replicate members (see TODO.md).

### 3.3 Other assumptions (from Woldemeskel et al., 2012)

GCMs are treated as independent, with consistent non-exceedance
probabilities and equal uncertainty at a given percentile. The design
must be balanced: every model has every scenario and member. Missing
combinations give NaN.

### 3.4 Regridding

The manuscript says projections were regridded to 2.5 deg by
"second-order spline interpolation" but cites Jones (1999), which
describes first- and second-order conservative remapping. These are
different operations, and they treat extremes differently (conservative
remapping preserves area totals; spline interpolation does not). The
package does not regrid. For new work, conservative remapping such as
`cdo remapcon2,r144x72` is the closer match to the citation.

### 3.5 Bias correction

The paper used raw projections. Bias correction mainly changes the model
component (Woldemeskel et al., 2016); the code applies to corrected data
unchanged.
