# TODO

1. **Run in MATLAB.** `tests/run_tests` and both examples were run in GNU
   Octave 8.4 only. Check that MATLAB gives the same numbers and that the
   figures lay out cleanly.
2. **Reproduce a published figure with the 45 CMIP5 projections.**
   CanESM2, CSIRO-Mk3-6-0, HadGEM2-ES, IPSL-CM5A-LR, MIROC5 x RCP2.6,
   4.5, 8.5 x r1i1p1, r2i1p1, r3i1p1, 2006 to 2100, regridded to 2.5 deg.
   Compare global maps of relative total SREV with Figure 1 and regional
   values with Figure 2. If the original scripts survive (Sajjad's
   `Daily-SREV` folder, paths in the figure file names), use them to
   confirm:
   - the percentile definition;
   - the contribution formula behind Figure 5 (variance share or linear
     share; `srev_contribution`);
   - the regridding method (spline interpolation as written, or
     conservative remapping as cited).
3. **Separate sampling noise from the source signals.** Every component
   carries the noise variance of the percentile estimate, which is large
   at P100 (docs/METHOD.md, Section 3.2). Options: block bootstrap of
   each series to estimate the noise variance and subtract it, or a
   balanced three-way ANOVA with replicate members that estimates main
   effects, interactions and residual explicitly. Decide whether to add
   this as `srev_anova` or as a noise-corrected option in
   `srev_components`.
4. **Giorgi and Francisco (2000) region masks.** Add the 22 region boxes
   as a helper once checked against the original paper.
5. **CMIP6 application.** The manuscript suggests it (Section 3.3);
   models x SSPs x members can be passed unchanged if the set is
   balanced.
