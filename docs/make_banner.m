%MAKE_BANNER Draw the README banner (docs/figures/srev_banner.png).
%
% Three steps of SREV on the synthetic projections of
% examples/example1_single_cell.m (5 models x 3 scenarios x 3 members,
% 95 years of daily values):
%   1. the 45 projections disagree (P99.9 of daily rainfall)
%   2. each projection is converted to percentiles; the spread across
%      projections is measured at every percentile
%   3. the spread is split into model, scenario and ensemble shares
%
% Run from the repository root or from docs/.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'), fullfile(here, '..', 'examples'));

%% Data (same seed as example1_single_cell)
nT = 95 * 365;
P = make_synthetic_projections(nT, 'seed', 2020);
[~, nM, nS, nE] = size(P);

pctGrid = [90:0.25:99.75, 99.8:0.05:99.95, 99.96:0.01:99.99, 99.995, 100];
X = srev_percentiles(P, pctGrid);                  % [nM nS nE nP]
Xc = reshape(X, nM * nS * nE, numel(pctGrid));
pct = [95 99 99.9 100];
R = srev_components(srev_percentiles(P, pct));
C = srev_contribution(R);

%% Style
cM = [0.16 0.38 0.62];      % model
cS = [0.89 0.47 0.16];      % scenario
cE = [0.95 0.77 0.25];      % ensemble
cScen = [0.99 0.80 0.55; 0.95 0.60 0.25; 0.75 0.35 0.05];  % RCP2.6 / 4.5 / 8.5, orange ramp
fs = 13;

vis = figure_visibility();
fig = figure('Visible', vis, 'Color', 'w', 'Units', 'pixels', 'Position', [50 50 1500 520]);
set(fig, 'PaperPositionMode', 'auto');

%% Panel 1: the 45 projections disagree, by model, scenario and member
ax1 = axes('Position', [0.05 0.16 0.25 0.66]);
hold(ax1, 'on');
k999 = find(abs(pctGrid - 99.9) < 1e-9, 1);
V = reshape(X(:, :, :, k999), nM, nS, nE);
if exist('gobjects', 'builtin') || exist('gobjects', 'file')
    hs = gobjects(1, nS);
else
    hs = zeros(1, nS);          % Octave
end
for i = 1:nM
    for j = 1:nS
        for k = 1:nE
            x = i + (j - 2) * 0.24 + (k - 2) * 0.065;
            hs(j) = plot(ax1, x, V(i, j, k), 'o', 'MarkerSize', 6, ...
                'MarkerFaceColor', cScen(j, :), 'MarkerEdgeColor', 'w', 'LineWidth', 0.5);
        end
    end
    plot(ax1, i + [-0.4 0.4], mean(mean(V(i, :, :)), 3) * [1 1], '-', 'Color', cM, 'LineWidth', 1.5);
end
hold(ax1, 'off');
xlim(ax1, [0.45 nM + 0.55]);
ylim(ax1, [0 max(V(:)) * 1.15]);
set(ax1, 'FontSize', fs - 2, 'Box', 'off', 'TickDir', 'out', 'XTick', 1:nM, ...
    'XTickLabel', arrayfun(@(i) sprintf('GCM%d', i), 1:nM, 'UniformOutput', false));
ylabel(ax1, 'P99.9 daily rainfall (mm/day)');
legend(ax1, hs, {'RCP2.6', 'RCP4.5', 'RCP8.5'}, 'Location', 'northwest', ...
    'Orientation', 'horizontal', 'Box', 'off', 'FontSize', fs - 3);
text(ax1, 0, 1.15, '1  45 projections disagree', 'Units', 'normalized', ...
    'FontSize', fs + 1, 'FontWeight', 'bold');
text(ax1, 0, 1.055, '5 models x 3 scenarios x 3 members (dots)', 'Units', 'normalized', ...
    'FontSize', fs - 2, 'Color', [0.35 0.35 0.35]);

%% Panel 2: spread at every percentile (log exceedance axis)
ax2 = axes('Position', [0.39 0.16 0.25 0.66]);
ex = 100 - pctGrid;
ex(ex <= 0) = 100 / nT;                          % the maximum, plotted at 1/n
lo = min(Xc, [], 1); hi = max(Xc, [], 1);
hold(ax2, 'on');
fill(ax2, [ex fliplr(ex)], [lo fliplr(hi)], [0.86 0.89 0.93], 'EdgeColor', 'none');
plot(ax2, ex, Xc.', '-', 'Color', [0.70 0.74 0.79], 'LineWidth', 0.5);
plot(ax2, ex, mean(Xc, 1), 'k-', 'LineWidth', 2);
for p = pct
    k = find(abs(pctGrid - p) < 1e-9, 1);
    plot(ax2, [ex(k) ex(k)], [lo(k) hi(k)], '-', 'Color', cM, 'LineWidth', 2.5);
end
hold(ax2, 'off');
set(ax2, 'XScale', 'log', 'XDir', 'reverse');
xlim(ax2, [ex(end) * 0.8 10]); ylim(ax2, [0 max(hi) * 1.05]);
set(ax2, 'FontSize', fs - 2, 'Box', 'off', 'TickDir', 'out', ...
    'XTick', [ex(end) 0.1 1 10], 'XTickLabel', {'max', 'P99.9', 'P99', 'P90'}, ...
    'XMinorTick', 'off');
xlabel(ax2, 'Percentile of daily rainfall'); ylabel(ax2, 'Rainfall (mm/day)');
text(ax2, 0, 1.15, '2  Measure the spread', 'Units', 'normalized', ...
    'FontSize', fs + 1, 'FontWeight', 'bold');
text(ax2, 0, 1.055, 'SREV at each percentile (blue bars)', 'Units', 'normalized', ...
    'FontSize', fs - 2, 'Color', [0.35 0.35 0.35]);

%% Panel 3: who causes the spread
ax3 = axes('Position', [0.73 0.16 0.21 0.66]);
hb = bar(ax3, [C.M C.S C.E], 0.65, 'stacked', 'EdgeColor', 'none');
set(hb(1), 'FaceColor', cM); set(hb(2), 'FaceColor', cS); set(hb(3), 'FaceColor', cE);
labels = {'P95', 'P99', 'P99.9', 'max'};
set(ax3, 'XTickLabel', labels, 'FontSize', fs - 2, 'Box', 'off', 'TickDir', 'out', ...
    'YTick', 0:25:100);
ylim(ax3, [0 100]); xlim(ax3, [0.4 numel(pct) + 0.6]);
ylabel(ax3, 'Share of spread (%)');
xlabel(ax3, 'More extreme  \rightarrow');
text(ax3, 0, 1.15, '3  Split it by source', 'Units', 'normalized', ...
    'FontSize', fs + 1, 'FontWeight', 'bold');
text(ax3, 0, 1.055, 'model, scenario, ensemble', 'Units', 'normalized', ...
    'FontSize', fs - 2, 'Color', [0.35 0.35 0.35]);
% direct labels on the right of the last bar
n = numel(pct);
yy = cumsum([C.M(n) C.S(n) C.E(n)]) - [C.M(n) C.S(n) C.E(n)] / 2;
names = {'Model', 'Scenario', 'Ensemble'};
cols = [cM; cS; cE];
for q = 1:3
    text(ax3, n + 0.42, yy(q), names{q}, 'Color', cols(q, :) * 0.85, ...
        'FontSize', fs - 1, 'FontWeight', 'bold', 'VerticalAlignment', 'middle');
end

%% Arrows between panels
annotation(fig, 'arrow', [0.302 0.336], [0.49 0.49], 'LineWidth', 2, ...
    'Color', [0.5 0.5 0.5], 'HeadWidth', 12, 'HeadLength', 10);
annotation(fig, 'arrow', [0.646 0.680], [0.49 0.49], 'LineWidth', 2, ...
    'Color', [0.5 0.5 0.5], 'HeadWidth', 12, 'HeadLength', 10);

%% Footnote
annotation(fig, 'textbox', [0.05 0.0 0.9 0.06], 'String', ...
    'Synthetic daily rainfall, 2006 to 2100 (examples/example1_single_cell.m). Method: Kim et al. (2020), Earth and Space Science.', ...
    'Interpreter', 'none', 'EdgeColor', 'none', 'FontSize', fs - 4, 'Color', [0.45 0.45 0.45], ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');

out = fullfile(here, 'figures', 'srev_banner.png');
print(fig, out, '-dpng', '-r150');
fprintf('Banner saved: %s\n', out);
