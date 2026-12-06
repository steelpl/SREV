function [P, info] = make_synthetic_projections(nT, varargin)
%MAKE_SYNTHETIC_PROJECTIONS Synthetic daily precipitation for SREV demos.
%
%   [P, info] = MAKE_SYNTHETIC_PROJECTIONS(nT, ...) returns P of size
%   [nT nM nS nE] (time x model x scenario x ensemble) in mm/day for one
%   grid cell. The data only illustrate the workflow; they are not CMIP
%   output.
%
%   Generator (toolbox-free):
%     wet day      with probability pWet_i (model dependent)
%     wet amount   Weibull(scale_ijk(t), shape_j(t)) by inverse transform
%     scale_ijk(t) = scale0 * exp(a_i) * (1 + trend_j * t/nT)
%                    * exp(ensembleOffset * z_k)
%     shape_j(t)   = shape0 - tailTrend_j * t/nT  (heavier tail in time)
%   Ensemble members differ only by their random seed unless
%   ensembleOffset > 0, i.e. by default the ensemble component reflects
%   internal (sampling) variability alone.
%
%   Name-value options (defaults in brackets)
%     'nM' [5], 'nS' [3], 'nE' [3]
%     'pWet'           [0.35]   mean wet-day probability
%     'scale0'         [7]      Weibull scale (mm/day)
%     'shape0'         [0.8]    Weibull shape (<1 gives a heavy tail)
%     'modelSpread'    [0.25]   half-range of the log-scale model offsets
%     'trend'          [0 0.08 0.20]  scale increase by nT, per scenario
%     'tailTrend'      [0 0.03 0.08]  shape decrease by nT, per scenario
%     'ensembleOffset' [0]      log-scale offset sd between members
%     'seed'           [1]

ip = inputParser;
addParameter(ip, 'nM', 5);
addParameter(ip, 'nS', 3);
addParameter(ip, 'nE', 3);
addParameter(ip, 'pWet', 0.35);
addParameter(ip, 'scale0', 7);
addParameter(ip, 'shape0', 0.8);
addParameter(ip, 'modelSpread', 0.25);
addParameter(ip, 'trend', [0 0.08 0.20]);
addParameter(ip, 'tailTrend', [0 0.03 0.08]);
addParameter(ip, 'ensembleOffset', 0);
addParameter(ip, 'seed', 1);
parse(ip, varargin{:});
o = ip.Results;

nM = o.nM; nS = o.nS; nE = o.nE;
if numel(o.trend) ~= nS || numel(o.tailTrend) ~= nS
    error('make_synthetic_projections:nS', 'trend and tailTrend need nS elements.');
end
set_seed(o.seed);

a = linspace(-o.modelSpread, o.modelSpread, nM);          % model offsets
pw = min(max(o.pWet * (1 + 0.6 * a / max(o.modelSpread, eps)), 0.02), 0.95);
z = randn(1, nE);                                         % member offsets
tt = (1:nT)' / nT;

P = zeros(nT, nM, nS, nE);
for i = 1:nM
    for j = 1:nS
        sc0 = o.scale0 * exp(a(i)) * (1 + o.trend(j) * tt);
        sh = o.shape0 - o.tailTrend(j) * tt;
        for k = 1:nE
            sc = sc0 * exp(o.ensembleOffset * z(k));
            wet = rand(nT, 1) < pw(i);
            amt = sc .* (-log(rand(nT, 1))) .^ (1 ./ sh);
            P(:, i, j, k) = wet .* amt;
        end
    end
end
info = o;
info.modelOffset = a;
info.pWetByModel = pw;
end

function set_seed(s)
if exist('rng', 'file') || exist('rng', 'builtin')
    rng(s);
else
    rand('seed', s); randn('seed', s); %#ok<RAND>
end
end
