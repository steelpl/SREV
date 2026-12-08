%EXAMPLE2_GRID Gridded SREV maps and regional aggregation.
%
% Mirrors the global workflow of Kim et al. (2020) on a small synthetic
% 2.5 degree grid: projections are processed cell by cell (as one would
% when reading CMIP files), percentiles are stored in an array of size
% [nM nS nE nP nLat nLon], SREV is computed in one call, and relative
% SREV and source contributions are averaged over two regions with
% cos(latitude) weights.
%
% The grid has a dry west and a wet east. The model spread is set larger
% in the dry part, so relative SREV should be higher there (the paper's
% dry-region finding is built in here, not discovered).

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
addpath(here);
outDir = fullfile(here, 'output');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% Grid and spatially varying climate
lat = (20:2.5:42.5)';                     % 10 rows
lon = 100:2.5:137.5;                      % 16 columns
nLat = numel(lat); nLon = numel(lon);
wetness = repmat((lon - lon(1)) / (lon(end) - lon(1)), nLat, 1);  % 0 west, 1 east

nT = 30 * 365;                            % 30 years keeps the demo fast
pct = [95 99 99.9 100];
nM = 5; nS = 3; nE = 3; nP = numel(pct);

%% Step 1: percentiles, cell by cell
X = nan(nM, nS, nE, nP, nLat, nLon);
Xmean = nan(nM, nS, nE, nLat, nLon);
tic;
for r = 1:nLat
    for c = 1:nLon
        w = wetness(r, c);
        P = make_synthetic_projections(nT, ...
            'pWet', 0.10 + 0.40 * w, ...
            'scale0', 4 + 6 * w, ...
            'modelSpread', 0.40 - 0.25 * w, ...
            'seed', 1000 * r + c);
        X(:, :, :, :, r, c) = srev_percentiles(P, pct);
        Xmean(:, :, :, r, c) = reshape(mean(P, 1), nM, nS, nE);
    end
end
fprintf('Percentiles for %d cells in %.1f s\n', nLat * nLon, toc);

%% Step 2: SREV for every percentile and cell in one call
R = srev_components(X);                   % fields [nP nLat nLon]
Rmean = srev_components(Xmean);           % fields [nLat nLon]
C = srev_contribution(R);

%% Step 3: regional aggregation (cos(lat) weights)
regions = struct('name', {'Dry west', 'Wet east'}, ...
    'mask', {repmat(lon <= 110, nLat, 1), repmat(lon >= 127.5, nLat, 1)});

perm = @(F) permute(F, [2 3 1]);         % [nP nLat nLon] -> [nLat nLon nP]
fprintf('\n%-9s %-6s %9s %7s %7s %7s %7s | %6s %6s %6s\n', 'Region', 'Stat', ...
    'Mean(mm)', 'relM', 'relS', 'relE', 'relT', 'M(%)', 'S(%)', 'E(%)');
for g = 1:numel(regions)
    msk = regions(g).mask;
    mu   = srev_area_mean(perm(R.mean), lat, msk);
    relM = srev_area_mean(perm(R.relM), lat, msk);
    relS = srev_area_mean(perm(R.relS), lat, msk);
    relE = srev_area_mean(perm(R.relE), lat, msk);
    relT = srev_area_mean(perm(R.relT), lat, msk);
    cM = srev_area_mean(perm(C.M), lat, msk);
    cS = srev_area_mean(perm(C.S), lat, msk);
    cE = srev_area_mean(perm(C.E), lat, msk);
    for p = 1:nP
        fprintf('%-9s P%-5g %9.2f %7.3f %7.3f %7.3f %7.3f | %6.1f %6.1f %6.1f\n', ...
            regions(g).name, pct(p), mu(p), relM(p), relS(p), relE(p), relT(p), ...
            cM(p), cS(p), cE(p));
    end
    fprintf('%-9s %-6s %9.2f %7s %7s %7s %7.3f\n', regions(g).name, 'Mean', ...
        srev_area_mean(Rmean.mean, lat, msk), '', '', '', ...
        srev_area_mean(Rmean.relT, lat, msk));
end

save(fullfile(outDir, 'example2_results.mat'), 'lat', 'lon', 'pct', 'R', 'Rmean', 'C', 'regions');

%% Figure in the layout of Figure 1 (left: mean, right: relative total SREV)
try
    fig = figure('Visible', figure_visibility(), 'Position', [100 100 900 900]);
    for p = 1:nP
        subplot(nP, 2, 2 * p - 1);
        imagesc(lon, lat, squeeze(R.mean(p, :, :))); axis xy; colorbar;
        title(sprintf('Mean of P%g (mm/day)', pct(p)));
        subplot(nP, 2, 2 * p);
        imagesc(lon, lat, squeeze(R.relT(p, :, :))); axis xy; colorbar;
        title(sprintf('Relative total SREV, P%g', pct(p)));
    end
    print(fig, fullfile(outDir, 'example2_grid.png'), '-dpng', '-r120');
    fprintf('\nFigure saved: %s\n', fullfile(outDir, 'example2_grid.png'));
catch err
    warning('example2:figure', 'Figure not produced: %s', err.message);
end
