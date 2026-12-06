function results = run_tests()
%RUN_TESTS Verification tests for the SREV functions.
%
%   results = RUN_TESTS() runs all checks and prints PASS/FAIL. Errors at
%   the end if any check fails. Works in MATLAB (R2016b or later) and
%   GNU Octave (6 or later); no toolbox is required.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
addpath(fullfile(here, '..', 'examples'));

tests = {
    @t_additive_exact
    @t_bruteforce_equations
    @t_total_eq4
    @t_trailing_dims
    @t_relative_and_minmean
    @t_quantile_matlab_definition
    @t_percentiles_nan_and_shape
    @t_contribution
    @t_timeseries_mapping
    @t_area_mean
    @t_size_errors
    };

results = struct('name', {}, 'pass', {}, 'msg', {});
for t = 1:numel(tests)
    name = func2str(tests{t});
    try
        tests{t}();
        results(end+1) = struct('name', name, 'pass', true, 'msg', ''); %#ok<AGROW>
        fprintf('PASS  %s\n', name);
    catch err
        results(end+1) = struct('name', name, 'pass', false, 'msg', err.message); %#ok<AGROW>
        fprintf('FAIL  %s: %s\n', name, err.message);
    end
end
nFail = sum(~[results.pass]);
fprintf('\n%d of %d tests passed.\n', numel(results) - nFail, numel(results));
if nFail > 0
    error('run_tests:failed', '%d test(s) failed.', nFail);
end
end

%% ------------------------------------------------------------------------
function t_additive_exact
% x_ijk = mu + a_i + b_j + c_k (no interaction): each component equals the
% sample standard deviation of its effect, and Eq. (4) is exact.
a = [-3 -1 0 2 5]; b = [0 1.5 4]; c = [-0.4 0.1 0.6];
[A, B, Cc] = ndgrid(a, b, c);
X = 10 + A + B + Cc;
R = srev_components(X);
assert_close(R.M, std(a), 1e-12, 'SREV_M');
assert_close(R.S, std(b), 1e-12, 'SREV_S');
assert_close(R.E, std(c), 1e-12, 'SREV_E');
assert_close(R.mean, 10 + mean(a) + mean(b) + mean(c), 1e-12, 'mean');
end

function t_bruteforce_equations
% Vectorised code against literal loops over Eqs. (1)-(3).
set_seed(7);
nM = 4; nS = 3; nE = 5;
X = 20 + 5 * randn(nM, nS, nE);
ssM = 0; ssS = 0; ssE = 0;
for j = 1:nS
    for k = 1:nE
        xb = mean(X(:, j, k));
        for i = 1:nM, ssM = ssM + (X(i, j, k) - xb)^2; end
    end
end
for k = 1:nE
    for i = 1:nM
        xb = mean(X(i, :, k));
        for j = 1:nS, ssS = ssS + (X(i, j, k) - xb)^2; end
    end
end
for i = 1:nM
    for j = 1:nS
        xb = mean(X(i, j, :));
        for k = 1:nE, ssE = ssE + (X(i, j, k) - xb)^2; end
    end
end
R = srev_components(X);
assert_close(R.M, sqrt(ssM / (nS * nE * (nM - 1))), 1e-12, 'Eq1');
assert_close(R.S, sqrt(ssS / (nE * nM * (nS - 1))), 1e-12, 'Eq2');
assert_close(R.E, sqrt(ssE / (nM * nS * (nE - 1))), 1e-12, 'Eq3');
end

function t_total_eq4
set_seed(8);
R = srev_components(rand(5, 3, 3, 6));
assert_close(R.T, sqrt(R.M.^2 + R.S.^2 + R.E.^2), 1e-12, 'Eq4');
end

function t_trailing_dims
% [nM nS nE nP nLat nLon] gives the same values as cell-by-cell calls.
set_seed(9);
X = 5 + rand(5, 3, 3, 4, 2, 3);
R = srev_components(X);
assert(isequal(size(R.T), [4 2 3]), 'output size');
for p = 1:4
    for r = 1:2
        for c = 1:3
            Rc = srev_components(X(:, :, :, p, r, c));
            assert_close(R.M(p, r, c), Rc.M, 1e-12, 'trailing M');
            assert_close(R.relT(p, r, c), Rc.relT, 1e-12, 'trailing relT');
        end
    end
end
R1 = srev_components(X(:, :, :, :, 1, 1));
assert(isequal(size(R1.T), [4 1]), 'column output for [nM nS nE nP]');
end

function t_relative_and_minmean
X = zeros(2, 2, 2, 2);
X(:, :, :, 2) = reshape(1:8, 2, 2, 2);
R = srev_components(X);
assert(isnan(R.relT(1)), 'zero mean gives NaN relative SREV');
assert_close(R.relT(2), R.T(2) / R.mean(2), 1e-12, 'relative SREV');
R2 = srev_components(X, 'MinMean', 10);
assert(all(isnan(R2.relT)), 'MinMean masks small means');
end

function t_quantile_matlab_definition
% Hand-checked values of MATLAB's PRCTILE definition for x = 1:10.
x = 1:10;
q = srev_quantile(x, [0 5 25 50 95 100]);
assert_close(q, [1 1 3 5.5 10 10], 1e-12, 'prctile(1:10)');
assert_close(srev_quantile([4 NaN 2], [0 50 100]), [2 3 4], 1e-12, 'NaN ignored');
assert(all(isnan(srev_quantile([NaN NaN], 50))), 'all NaN');
end

function t_percentiles_nan_and_shape
set_seed(10);
P = rand(100, 5, 3, 2);
P(1:5, 2, 1, 1) = NaN;
X = srev_percentiles(P, [50 100]);
assert(isequal(size(X), [5 3 2 2]), 'shape [nM nS nE nP]');
assert_close(X(2, 1, 1, 2), max(P(6:end, 2, 1, 1)), 1e-12, 'P100 is max');
assert_close(X(3, 2, 2, 1), srev_quantile(P(:, 3, 2, 2), 50), 1e-12, 'P50');
end

function t_contribution
set_seed(11);
R = srev_components(rand(5, 3, 3, 4));
C = srev_contribution(R);
assert_close(C.M + C.S + C.E, 100 * ones(4, 1), 1e-10, 'variance shares sum');
L = srev_contribution(R, 'linear');
assert_close(L.M + L.S + L.E, 100 * ones(4, 1), 1e-10, 'linear shares sum');
assert_close(L.M, 100 * R.M ./ (R.M + R.S + R.E), 1e-12, 'linear share');
end

function t_timeseries_mapping
x = [0 0 0 0 1 2 3 4 5 10]';
g = [0 50 100];
u = srev_to_timeseries(x, g, [1 1 1]);
assert_close(u, ones(10, 1), 1e-12, 'constant curve');
[u, p] = srev_to_timeseries(x, g, [0 50 100]);   % SREV = percentile
assert_close(p(10), 95, 1e-12, 'max at (n-0.5)/n');
assert_close(p(1:4), 20 * ones(4, 1), 1e-12, 'ties share the mean rank');
assert_close(u, p, 1e-12, 'linear interpolation');
y = srev_to_timeseries([NaN; 2; 1], g, [0 50 100]);
assert(isnan(y(1)) && y(2) > y(3), 'NaN kept and order respected');
end

function t_area_mean
lat = [0; 60];
F = cat(3, [1 1; 3 3], [2 2; 2 2]);
m = srev_area_mean(F, lat);
w = [1; 0.5];
assert_close(m, [(1 * w(1) + 3 * w(2)) / sum(w), 2], 1e-12, 'cos(lat) weights');
m2 = srev_area_mean(F, lat, logical([1 0; 0 0]));
assert_close(m2, [1 2], 1e-12, 'mask');
end

function t_size_errors
threw = false;
try
    srev_components(rand(5, 3, 1, 4));
catch
    threw = true;
end
assert(threw, 'single ensemble member must raise an error');
end

%% helpers ----------------------------------------------------------------
function assert_close(a, b, tol, what)
a = double(a(:)); b = double(b(:));
if numel(a) ~= numel(b) || any(abs(a - b) > tol * max(1, abs(b)))
    error('%s: expected [%s], got [%s]', what, num2str(b.'), num2str(a.'));
end
end

function set_seed(s)
if exist('rng', 'file') || exist('rng', 'builtin')
    rng(s);
else
    rand('seed', s); randn('seed', s); %#ok<RAND>
end
end
