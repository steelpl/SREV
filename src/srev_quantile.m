function q = srev_quantile(x, pct)
%SREV_QUANTILE Percentiles of a vector without the Statistics Toolbox.
%
%   q = SREV_QUANTILE(x, pct) returns the pct-th percentiles (0-100) of
%   the vector x, ignoring NaN. The definition matches MATLAB's PRCTILE
%   default: the sorted values are placed at 100*((1:n)-0.5)/n, values in
%   between are linearly interpolated, and values below the first or above
%   the last position take the minimum or maximum. pct = 100 is therefore
%   the maximum and pct = 0 the minimum.
%
%   Returns NaN for every pct if x has no finite values.

x = x(:);
x = sort(x(~isnan(x)));
pct = pct(:).';
n = numel(x);
q = nan(size(pct));
if n == 0
    return
end
if any(pct < 0 | pct > 100)
    error('srev_quantile:range', 'Percentiles must lie in [0, 100].');
end
if n == 1
    q(:) = x;
    return
end
pos = 100 * ((1:n)' - 0.5) / n;
q = interp1(pos, x, pct, 'linear');
q(pct <= pos(1)) = x(1);
q(pct >= pos(end)) = x(end);
end
