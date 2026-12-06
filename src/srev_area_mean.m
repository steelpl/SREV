function m = srev_area_mean(F, lat, mask)
%SREV_AREA_MEAN Area-weighted regional mean of a gridded field.
%
%   m = SREV_AREA_MEAN(F, lat, mask) averages F over the cells where mask
%   is true, weighting each cell by cos(latitude). Used for the regional
%   aggregation of Figures 2, 4 and 5 (e.g. the 22 Giorgi and Francisco
%   (2000) land regions, supplied by the user as masks).
%
%   Input
%     F     array [nLat nLon ...]; trailing dimensions (e.g. percentiles)
%           are averaged separately.
%     lat   vector of length nLat (degrees), or a [nLat nLon] array
%     mask  logical [nLat nLon]; default all true
%
%   Output
%     m     mean over the masked cells for every trailing index, ignoring
%           NaN cells; size [1 x prod(trailing dims)] reshaped to the
%           trailing dimensions when there are two or more.

sz = size(F);
nLat = sz(1); nLon = sz(2);
rest = sz(3:end);
if nargin < 3 || isempty(mask)
    mask = true(nLat, nLon);
end
if isvector(lat)
    W = repmat(cosd(lat(:)), 1, nLon);
else
    W = cosd(lat);
end
if ~isequal(size(W), [nLat nLon]) || ~isequal(size(mask), [nLat nLon])
    error('srev_area_mean:size', 'lat and mask must match the first two dimensions of F.');
end

F = reshape(F, nLat * nLon, []);
w = W(:) .* mask(:);
m = zeros(1, size(F, 2));
for c = 1:size(F, 2)
    f = F(:, c);
    ok = ~isnan(f) & w > 0;
    m(c) = sum(w(ok) .* f(ok)) / sum(w(ok));
end
if numel(rest) >= 2
    m = reshape(m, rest);
end
end
