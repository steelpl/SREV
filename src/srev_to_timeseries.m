function [u, pctOfX] = srev_to_timeseries(x, pctGrid, srevCurve)
%SREV_TO_TIMESERIES Transfer SREV from percentile space back to time.
%
%   [u, pctOfX] = SREV_TO_TIMESERIES(x, pctGrid, srevCurve) assigns to
%   every time step of the series x the SREV of the percentile that the
%   value represents (final step in Section 2.2 of Kim et al., 2020).
%
%   Input
%     x          vector, one simulated series (e.g. one projection or the
%                ensemble mean). NaN values stay NaN.
%     pctGrid    increasing vector of percentiles at which SREV was
%                computed, e.g. 0:0.5:100. Include 100 if the upper tail
%                matters.
%     srevCurve  SREV at pctGrid (absolute or relative; any field of the
%                SREV_COMPONENTS output evaluated on pctGrid).
%
%   Output
%     u          SREV for every time step, same size as x
%     pctOfX     percentile of every time step, same size as x
%
%   Each value is mapped to a percentile with the same plotting position
%   as SREV_QUANTILE, 100*(r-0.5)/n, with tied values (e.g. dry days)
%   sharing their mean rank. SREV between grid points is interpolated
%   linearly and held constant beyond the grid ends.

pctGrid = pctGrid(:);
srevCurve = srevCurve(:);
if numel(pctGrid) ~= numel(srevCurve)
    error('srev_to_timeseries:size', ...
        'pctGrid and srevCurve must have the same number of elements.');
end
if any(diff(pctGrid) <= 0)
    error('srev_to_timeseries:grid', 'pctGrid must be strictly increasing.');
end

u = nan(size(x));
pctOfX = nan(size(x));
ok = ~isnan(x);
v = x(ok);
v = v(:);
n = numel(v);
if n == 0
    return
end

[vs, order] = sort(v);
% mean rank for ties
[~, firstIdx, grp] = unique(vs, 'first');
[~, lastIdx] = unique(vs, 'last');
meanRank = (firstIdx + lastIdx) / 2;
r = meanRank(grp);
pctSorted = 100 * (r - 0.5) / n;
pctV = zeros(n, 1);
pctV(order) = pctSorted;

uV = interp1(pctGrid, srevCurve, pctV, 'linear');
uV(pctV <= pctGrid(1)) = srevCurve(1);
uV(pctV >= pctGrid(end)) = srevCurve(end);

u(ok) = uV;
pctOfX(ok) = pctV;
end
