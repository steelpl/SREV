function R = srev_components(X, varargin)
%SREV_COMPONENTS Square Root of Error Variance (SREV) by source.
%
%   R = SREV_COMPONENTS(X) computes the model (M), scenario (S) and
%   ensemble (E) SREV components and the total SREV following Eqs. (1)-(4)
%   of Kim et al. (2020, Earth and Space Science) and Woldemeskel et al.
%   (2012, JGR Atmospheres).
%
%   Input
%     X   numeric array of size [nM nS nE ...], where the first three
%         dimensions index model (i), scenario (j) and ensemble member (k).
%         Any trailing dimensions (percentile, lat, lon, ...) are kept, so
%         X is typically the percentile array returned by SREV_PERCENTILES,
%         e.g. [nM nS nE nP] or [nM nS nE nP nLat nLon].
%         The design must be balanced (every i,j,k combination present).
%         A NaN anywhere in a cell's [nM nS nE] block gives NaN for that
%         cell.
%
%   Name-value options
%     'MinMean'  relative SREV is set to NaN where the mean of all
%                projections is <= MinMean (default 0). Use a small
%                positive value (e.g. 0.1 mm) to mask near-dry percentiles.
%
%   Output (struct; every field has the size of the trailing dimensions)
%     R.M, R.S, R.E   SREV components (units of X), Eqs. (1)-(3)
%     R.T             total SREV, Eq. (4)
%     R.mean          mean of all nM*nS*nE projections
%     R.relM, R.relS, R.relE, R.relT
%                     relative SREV = SREV / mean (dimensionless)
%     R.n             [nM nS nE]
%
%   Eq. (1): SREV_M = sqrt( sum_{j,k,i} (x_ijk - mean_i x_ijk)^2
%                           / (nS*nE*(nM-1)) )
%   Eq. (2): SREV_S, deviation from the scenario mean of each (i,k),
%            divided by nE*nM*(nS-1)
%   Eq. (3): SREV_E, deviation from the ensemble mean of each (i,j),
%            divided by nM*nS*(nE-1)
%   Eq. (4): SREV_T = sqrt(SREV_M^2 + SREV_S^2 + SREV_E^2)
%
%   Eq. (4) assumes no interaction between the three sources; see
%   docs/METHOD.md.
%
%   See also SREV_PERCENTILES, SREV_CONTRIBUTION, SREV_TO_TIMESERIES.

p = inputParser;
p.FunctionName = 'srev_components';
addRequired(p, 'X', @(v) isnumeric(v) && ~isempty(v));
addParameter(p, 'MinMean', 0, @(v) isnumeric(v) && isscalar(v));
parse(p, X, varargin{:});
minMean = p.Results.MinMean;

sz = size(X);
if numel(sz) < 3
    sz(end+1:3) = 1;
end
nM = sz(1); nS = sz(2); nE = sz(3);
if any([nM nS nE] < 2)
    error('srev_components:size', ...
        ['Each of the first three dimensions (model, scenario, ensemble) ' ...
         'needs at least 2 members; got [%d %d %d].'], nM, nS, nE);
end
rest = sz(4:end);
N = prod(rest);
X = reshape(double(X), nM, nS, nE, N);

% Eq. (1): spread across models for each scenario-ensemble pair
dM = X - mean(X, 1);
ssM = sum(sum(sum(dM.^2, 1), 2), 3);
srevM = sqrt(ssM ./ (nS * nE * (nM - 1)));

% Eq. (2): spread across scenarios for each ensemble-model pair
dS = X - mean(X, 2);
ssS = sum(sum(sum(dS.^2, 1), 2), 3);
srevS = sqrt(ssS ./ (nE * nM * (nS - 1)));

% Eq. (3): spread across ensemble members for each model-scenario pair
dE = X - mean(X, 3);
ssE = sum(sum(sum(dE.^2, 1), 2), 3);
srevE = sqrt(ssE ./ (nM * nS * (nE - 1)));

% Eq. (4)
srevT = sqrt(srevM.^2 + srevS.^2 + srevE.^2);

mu = mean(mean(mean(X, 1), 2), 3);

outSize = rest;
if isempty(outSize)
    outSize = [1 1];
elseif numel(outSize) == 1
    outSize = [outSize 1];
end
shape = @(v) reshape(v, outSize);

R.M = shape(srevM);
R.S = shape(srevS);
R.E = shape(srevE);
R.T = shape(srevT);
R.mean = shape(mu);

bad = ~(R.mean > minMean);
rel = @(v) local_rel(v, R.mean, bad);
R.relM = rel(R.M);
R.relS = rel(R.S);
R.relE = rel(R.E);
R.relT = rel(R.T);
R.n = [nM nS nE];
end

function r = local_rel(v, mu, bad)
r = v ./ mu;
r(bad) = NaN;
end
