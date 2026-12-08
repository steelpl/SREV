%EXAMPLE1_SINGLE_CELL SREV for one grid cell (5 GCMs x 3 RCPs x 3 members).
%
% Reproduces the workflow of Kim et al. (2020) at a single cell with
% synthetic daily precipitation over 95 years (2006-2100):
%   1. percentiles of every projection (95, 99, 99.9, 100 and the mean)
%   2. SREV by source, Eqs. (1)-(4), and relative SREV
%   3. contribution of each source
%   4. SREV as a function of percentile and back in time for one series
%
% Run from the repository root or from examples/.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
addpath(here);
outDir = fullfile(here, 'output');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 1. Synthetic projections: 95 years of daily values
nT = 95 * 365;
[P, info] = make_synthetic_projections(nT, 'seed', 2020);
[~, nM, nS, nE] = size(P);
fprintf('Projections: %d models x %d scenarios x %d members, %d days\n', ...
    nM, nS, nE, nT);

%% 2. Percentile space and SREV
pct = [95 99 99.9 100];
X = srev_percentiles(P, pct);             % [nM nS nE nP]
R = srev_components(X);                   % fields of size [nP 1]

Xmean = reshape(mean(P, 1), nM, nS, nE);  % mean daily precipitation (SI)
Rmean = srev_components(Xmean);

%% 3. Contributions (variance shares, sum to 100)
C = srev_contribution(R);
Cmean = srev_contribution(Rmean);

labels = [arrayfun(@(v) sprintf('P%-5g', v), pct, 'UniformOutput', false), {'Mean'}];
mu   = [R.mean;  Rmean.mean];
relM = [R.relM;  Rmean.relM];
relS = [R.relS;  Rmean.relS];
relE = [R.relE;  Rmean.relE];
relT = [R.relT;  Rmean.relT];
cM = [C.M; Cmean.M]; cS = [C.S; Cmean.S]; cE = [C.E; Cmean.E];

fprintf('\n%-7s %9s %7s %7s %7s %7s | %6s %6s %6s\n', 'Stat', 'Mean(mm)', ...
    'relM', 'relS', 'relE', 'relT', 'M(%)', 'S(%)', 'E(%)');
for r = 1:numel(labels)
    fprintf('%-7s %9.2f %7.3f %7.3f %7.3f %7.3f | %6.1f %6.1f %6.1f\n', ...
        labels{r}, mu(r), relM(r), relS(r), relE(r), relT(r), cM(r), cS(r), cE(r));
end

%% 4. SREV as a function of percentile, and transferred back to time
pctGrid = [50:0.5:99.5, 99.6:0.1:99.9, 100];
Rg = srev_components(srev_percentiles(P, pctGrid));

x = P(:, 1, 3, 1);                        % model 1, scenario 3, member 1
[u, pOfX] = srev_to_timeseries(x, pctGrid, Rg.T);

% annual maximum and the SREV attached to it
nY = nT / 365;
xa = reshape(x, 365, nY);
ua = reshape(u, 365, nY);
[amax, iMax] = max(xa, [], 1);
uAtMax = ua(sub2ind(size(ua), iMax, 1:nY));
years = 2006:(2006 + nY - 1);

%% Figure (skipped with a warning where no graphics backend is available)
try
fig = figure('Visible', figure_visibility(), 'Position', [100 100 1000 850]);

pos = {[0.07 0.57 0.36 0.36], [0.55 0.57 0.40 0.36], [0.07 0.08 0.36 0.36], [0.53 0.08 0.40 0.36]};
axes('Position', pos{1});
col = [0 0.45 0.74; 0.85 0.33 0.10; 0.93 0.69 0.13];
hold on;
h1 = plot(pctGrid, Rg.relM, 'Color', col(1, :));
h2 = plot(pctGrid, Rg.relS, 'Color', col(2, :));
h3 = plot(pctGrid, Rg.relE, 'Color', col(3, :));
h4 = plot(pctGrid, Rg.relT, 'k', 'LineWidth', 1.2);
hold off;
xlabel('Percentile'); ylabel('Relative SREV (-)');
i90 = find(pctGrid >= 91, 1);                % label lines directly
text(91, Rg.relT(i90), ' Total / Model', 'VerticalAlignment', 'bottom');
text(91, Rg.relS(i90), ' Scenario', 'Color', col(2, :), 'VerticalAlignment', 'bottom');
text(91, Rg.relE(i90), ' Ensemble', 'Color', col(3, :), 'VerticalAlignment', 'bottom');
title('(a) Relative SREV by percentile'); xlim([90 100]); grid on;
yl = max(Rg.relT(pctGrid >= 90)); ylim([0 1.15 * yl]);

axes('Position', pos{2});
hb = bar([cM cS cE], 'stacked');
for q = 1:3, set(hb(q), 'FaceColor', col(q, :)); end
set(gca, 'XTick', 1:numel(labels), 'XTickLabel', labels);
ylabel('Contribution (%)'); ylim([0 125]); set(gca, 'YTick', 0:20:100);
legend(hb, 'Model', 'Scenario', 'Ensemble', 'Location', 'north', 'Orientation', 'horizontal');
title('(b) Contribution of each source');

axes('Position', pos{3});
semilogx(max(100 - pctGrid, 1e-3), Rg.T, 'k', 'LineWidth', 1.2);
set(gca, 'XDir', 'reverse');
xlabel('100 - percentile (log)'); ylabel('Total SREV (mm/day)');
title('(c) Absolute total SREV'); grid on;

axes('Position', pos{4});
errorbar(years, amax, uAtMax, '.');
xlabel('Year'); ylabel('Annual max (mm/day)');
title('(d) Annual max +/- total SREV'); grid on; xlim([2005 2101]);

print(fig, fullfile(outDir, 'example1_single_cell.png'), '-dpng', '-r120');
fprintf('\nFigure saved: %s\n', fullfile(outDir, 'example1_single_cell.png'));
catch err
    warning('example1:figure', 'Figure not produced: %s', err.message);
end

save(fullfile(outDir, 'example1_results.mat'), 'pct', 'R', 'Rmean', 'C', 'Cmean', 'pctGrid', 'Rg', 'info');
