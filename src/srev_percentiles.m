function X = srev_percentiles(P, pct)
%SREV_PERCENTILES Percentiles of each projection (step 1 of SREV).
%
%   X = SREV_PERCENTILES(P, pct) converts daily (or any time step) series
%   of every projection to percentile space at one grid cell.
%
%   Input
%     P    array of size [nT nM nS nE]: time x model x scenario x ensemble.
%          NaN values (missing days, calendar padding) are ignored.
%     pct  vector of percentiles in [0, 100], e.g. [95 99 99.9 100].
%          100 gives the maximum of each series, as in Kim et al. (2020).
%
%   Output
%     X    array of size [nM nS nE nP], ready for SREV_COMPONENTS.
%
%   Percentiles follow MATLAB's PRCTILE definition (see SREV_QUANTILE),
%   so the Statistics Toolbox is not required.
%
%   For the mean-precipitation case of the Supporting Information, use
%   X = reshape(mean(P, 1, 'omitnan'), nM, nS, nE) instead.
%
%   See also SREV_COMPONENTS, SREV_QUANTILE.

sz = size(P);
sz(end+1:4) = 1;
if numel(sz) > 4
    error('srev_percentiles:size', ...
        'P must be [nT nM nS nE]; loop over grid cells for gridded data.');
end
nT = sz(1); nM = sz(2); nS = sz(3); nE = sz(4); %#ok<NASGU>
pct = pct(:).';
nP = numel(pct);

P = reshape(P, sz(1), nM * nS * nE);
Q = zeros(nM * nS * nE, nP);
for c = 1:size(P, 2)
    Q(c, :) = srev_quantile(P(:, c), pct);
end
X = reshape(Q, nM, nS, nE, nP);
end
