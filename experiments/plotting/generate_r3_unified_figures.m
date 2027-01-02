function generate_r3_unified_figures()
%GENERATE_R3_UNIFIED_FIGURES Regenerate all 7 formerly-archived Section 5 figures
%   from unified MATLAB R2026b data (r3_unified_all.mat & r3_memory_krylov.csv).
%   Enforces strict zero-occlusion and concise-legend rules.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
resultsDir = fullfile(root, 'data', 'results');
if exist(fullfile(fileparts(root), '01_Paper'), 'dir')
    pdfDir = fullfile(fileparts(root), '01_Paper', 'figures');
else
    pdfDir = fullfile(root, 'figures');
end
pngDir = fullfile(root, 'figures_png');
if ~exist(pdfDir, 'dir'), mkdir(pdfDir); end
if ~exist(pngDir, 'dir'), mkdir(pngDir); end

load(fullfile(resultsDir, 'r3_unified_all.mat'), 'u');
memTbl = readtable(fullfile(resultsDir, 'r3_memory_krylov.csv'));

% Consistent publication palette
cDbl = [0.00, 0.35, 0.70]; % deep blue
cBlk = [0.85, 0.33, 0.10]; % vermilion
cTrm = [0.47, 0.67, 0.19]; % olive green
cEga = [0.49, 0.18, 0.56]; % purple
cEba = [0.15, 0.15, 0.15]; % charcoal
cBdf = [0.93, 0.69, 0.13]; % ochre
cRos = [0.30, 0.75, 0.93]; % sky blue
cO15 = [0.64, 0.08, 0.18]; % crimson
cO23 = [0.55, 0.35, 0.17]; % brown
cO45 = [0.00, 0.60, 0.50]; % teal

set(groot, 'defaultAxesFontName', 'Times New Roman');
set(groot, 'defaultAxesFontSize', 9.0);
set(groot, 'defaultTextFontName', 'Times New Roman');
set(groot, 'defaultTextFontSize', 9.0);
set(groot, 'defaultAxesLineWidth', 0.8);

% =========================================================================
% 1. timing_scaling.pdf (supplementary diagnostic; values reported in Table 5.2) — 8 sizes, Primary / Reproduction
% =========================================================================
u2 = u.expU2;
lm = prod(u2.sizes, 2);
labels = {'Term', 'Block', 'Doubling', 'EGA-exp', 'EBA-exp'};
colors = {cTrm, cBlk, cDbl, cEga, cEba};
markers = {'^', 's', 'o', 'd', 'v'};
lstyles = {'-', '-', '-', '--', '-.'};

fig1 = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.2 3.3]);
tl1 = tiledlayout(fig1, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
camps = {'primary', 'reproduction'};
ctitles = {'(a) Primary campaign', '(b) Reproduction campaign'};
hLeg = gobjects(1, 5);
for ci = 1:2
    ax = nexttile(tl1, ci); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    data = u2.(camps{ci});
    for mi = 1:5
        tvec = nan(numel(lm), 1);
        isTle = false(numel(lm), 1);
        for si = 1:numel(lm)
            rec = data{si, mi};
            if strcmp(rec.status, 'OK')
                tvec(si) = rec.medTime;
            elseif strcmp(rec.status, 'TLE')
                isTle(si) = true;
            end
        end
        ok = isfinite(tvec) & tvec > 0;
        mfc = colors{mi};
        if mi ~= 3, mfc = 'none'; end
        h = loglog(ax, lm(ok), tvec(ok), 'LineStyle', lstyles{mi}, 'Marker', markers{mi}, ...
            'Color', colors{mi}, 'LineWidth', 1.4, 'MarkerSize', 5.2, 'MarkerFaceColor', mfc);
        if ci == 1, hLeg(mi) = h; end
        if any(isTle)
            loglog(ax, lm(isTle), 300 * ones(nnz(isTle), 1), '^', ...
                'Color', colors{mi}, 'MarkerSize', 7.0, 'MarkerFaceColor', colors{mi}, 'LineStyle', 'none');
        end
    end
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xlabel(ax, 'Product dimension lm');
    if ci == 1, ylabel(ax, 'Median solve time (s)'); end
    title(ax, ctitles{ci}, 'FontWeight', 'normal');
    xlim(ax, [200, 5.5e5]); ylim(ax, [1e-4, 800]);
    yticks(ax, 10.^(-4:2:2));
end
lg1 = legend(hLeg, labels, 'Orientation', 'horizontal', 'NumColumns', 5, 'Box', 'off', 'FontSize', 8.5);
lg1.Layout.Tile = 'north';
exportBoth(fig1, pdfDir, pngDir, 'timing_scaling');

% =========================================================================
% 2. memory_scaling.pdf (supplementary diagnostic; values reported in Table 5.3) — Peak & Increase, Primary / Repro
% =========================================================================
fig2 = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.2 4.6]);
tl2 = tiledlayout(fig2, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
mKeys = {'term', 'block', 'doubling', 'ega_exp', 'eba_exp'};
sizeVals = [160, 320, 640];
sizeLabels = {'160\times128', '320\times256', '640\times512'};
hLeg2 = gobjects(1, 5);
for row = 1:2
    for ci = 1:2
        ax = nexttile(tl2, (row - 1) * 2 + ci); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        for mi = 1:5
            sub = memTbl(strcmp(memTbl.campaign, camps{ci}) & strcmp(memTbl.method, mKeys{mi}), :);
            yv = nan(1, 3);
            isTle = false(1, 3);
            for si = 1:3
                idx = find(sub.l == sizeVals(si), 1);
                if ~isempty(idx)
                    if row == 1
                        yv(si) = sub.peak_mib(idx) / 1024;
                    else
                        yv(si) = sub.delta_mib(idx);
                    end
                    isTle(si) = strcmpi(sub.status{idx}, 'TLE');
                end
            end
            mfc = colors{mi};
            if mi ~= 3, mfc = 'none'; end
            h = plot(ax, 1:3, yv, 'LineStyle', lstyles{mi}, 'Marker', markers{mi}, ...
                'Color', colors{mi}, 'LineWidth', 1.35, 'MarkerSize', 5.2, 'MarkerFaceColor', mfc);
            if row == 1 && ci == 1, hLeg2(mi) = h; end
            if any(isTle)
                plot(ax, find(isTle), yv(isTle), '^', 'Color', colors{mi}, ...
                    'MarkerSize', 7.0, 'MarkerFaceColor', colors{mi}, 'LineStyle', 'none');
            end
        end
        xticks(ax, 1:3); xticklabels(ax, sizeLabels); xlim(ax, [0.75, 3.25]);
        if row == 1
            if ci == 1, ylabel(ax, 'Peak working set (GiB)'); end
            title(ax, ctitles{ci}, 'FontWeight', 'normal');
            ylim(ax, [0.72, 1.12]);
        else
            xlabel(ax, 'Problem size');
            if ci == 1, ylabel(ax, 'Working-set increase (MiB)'); end
            ylim(ax, [0, max(memTbl.delta_mib) * 1.25 + 15]);
        end
    end
end
lg2 = legend(hLeg2, labels, 'Orientation', 'horizontal', 'NumColumns', 5, 'Box', 'off', 'FontSize', 8.5);
lg2.Layout.Tile = 'north';
exportBoth(fig2, pdfDir, pngDir, 'memory_scaling');

% =========================================================================
% 3. q_sensitivity.pdf (Fig. 5.1) — 4 rows x 3 cols
% =========================================================================
u3 = u.expU3;
scNames = {'real_normal', 'complex_normal', 'mod_nonnormal'};
scTitles = {'(a) Real normal 40\times30', '(b) Complex normal 40\times30', '(c) Moderate nonnormal 20\times16'};
fig3 = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.4 6.6]);
tl3 = tiledlayout(fig3, 4, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
hLeg3 = gobjects(1, 4);
for col = 1:3
    sr = u3.(scNames{col}).shift;
    xr = sr.qGrid / sr.qRef;
    xStar = sr.qStar / sr.qRef;

    % Row 1: spectral factor phi(q)
    ax1 = nexttile(tl3, col); hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
    semilogx(ax1, xr, sr.phi, '-', 'Color', cDbl, 'LineWidth', 1.4);
    xline(ax1, 1.0, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0);
    xline(ax1, xStar, '--', 'Color', cBlk, 'LineWidth', 1.0);
    set(ax1, 'XScale', 'log'); xlim(ax1, [1e-2, 1e2]); ylim(ax1, [0, 1.05]);
    if col == 1, ylabel(ax1, '\phi(q)'); end
    title(ax1, scTitles{col}, 'FontWeight', 'normal');

    % Row 2: truncation order n
    ax2 = nexttile(tl3, 3 + col); hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
    loglog(ax2, xr, max(sr.order, 1), '-', 'Color', cDbl, 'LineWidth', 1.4);
    xline(ax2, 1.0, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0);
    xline(ax2, xStar, '--', 'Color', cBlk, 'LineWidth', 1.0);
    set(ax2, 'XScale', 'log', 'YScale', 'log'); xlim(ax2, [1e-2, 1e2]);
    ylim(ax2, [10, max(sr.order) * 2.5]);
    if col == 1, ylabel(ax2, 'Order n'); end

    % Row 3: median solve time (ms) for Block & Doubling (P/R)
    ax3 = nexttile(tl3, 6 + col); hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on');
    hbP = loglog(ax3, xr, 1e3 * sr.block_med_p, 's-', 'Color', cBlk, 'LineWidth', 1.2, 'MarkerSize', 3.5);
    hbR = loglog(ax3, xr, 1e3 * sr.block_med_r, 's--', 'Color', cBlk, 'LineWidth', 1.0, 'MarkerSize', 3.5, 'MarkerFaceColor', 'none');
    hdP = loglog(ax3, xr, 1e3 * sr.doubling_med_p, 'o-', 'Color', cDbl, 'LineWidth', 1.3, 'MarkerSize', 3.5, 'MarkerFaceColor', cDbl);
    hdR = loglog(ax3, xr, 1e3 * sr.doubling_med_r, 'o--', 'Color', cDbl, 'LineWidth', 1.0, 'MarkerSize', 3.5, 'MarkerFaceColor', 'none');
    xline(ax3, 1.0, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0);
    xline(ax3, xStar, '--', 'Color', cBlk, 'LineWidth', 1.0);
    set(ax3, 'XScale', 'log', 'YScale', 'log'); xlim(ax3, [1e-2, 1e2]);
    yAll = 1e3 * [sr.block_med_p, sr.doubling_med_p, sr.block_med_r, sr.doubling_med_r];
    ylim(ax3, [min(yAll)*0.7, max(yAll)*1.6]);
    if col == 1
        ylabel(ax3, 'Time (ms)');
        hLeg3 = [hdP, hdR, hbP, hbR];
    end

    % Row 4: RFD_F error
    ax4 = nexttile(tl3, 9 + col); hold(ax4, 'on'); grid(ax4, 'on'); box(ax4, 'on');
    loglog(ax4, xr, max(sr.doubling_rfd, 1e-16), 'o-', 'Color', cDbl, 'LineWidth', 1.2, 'MarkerSize', 3.5, 'MarkerFaceColor', cDbl);
    loglog(ax4, xr, max(sr.block_rfd, 1e-16), 's--', 'Color', cBlk, 'LineWidth', 1.1, 'MarkerSize', 3.5);
    xline(ax4, 1.0, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0);
    xline(ax4, xStar, '--', 'Color', cBlk, 'LineWidth', 1.0);
    set(ax4, 'XScale', 'log', 'YScale', 'log'); xlim(ax4, [1e-2, 1e2]); ylim(ax4, [1e-16, 1e-5]);
    yticks(ax4, 10.^(-16:5:-6));
    xlabel(ax4, 'q / q_{ref}');
    if col == 1, ylabel(ax4, 'RFD_F'); end
end
lg3 = legend(hLeg3, {'Doubling (P)', 'Doubling (R)', 'Block (P)', 'Block (R)'}, ...
    'Orientation', 'horizontal', 'NumColumns', 4, 'Box', 'off', 'FontSize', 8.5);
lg3.Layout.Tile = 'north';
exportBoth(fig3, pdfDir, pngDir, 'q_sensitivity');

% =========================================================================
% 4. tolerance_sensitivity.pdf (supplementary diagnostic; values summarized in Section 5.3) — 3 rows x 3 cols
% =========================================================================
fig4 = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.4 5.2]);
tl4 = tiledlayout(fig4, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
hLeg4 = gobjects(1, 3);
for col = 1:3
    tr = u3.(scNames{col}).tol;
    xt = tr.tols;

    % Row 1: Order n
    ax1 = nexttile(tl4, col); hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
    semilogx(ax1, xt, tr.order, 'o-', 'Color', cDbl, 'LineWidth', 1.4, 'MarkerSize', 4.5, 'MarkerFaceColor', cDbl);
    set(ax1, 'XScale', 'log', 'XDir', 'reverse');
    xlim(ax1, [5e-13, 2e-4]); ylim(ax1, [0, max(tr.order)*1.25]);
    if col == 1, ylabel(ax1, 'Order n'); end
    title(ax1, scTitles{col}, 'FontWeight', 'normal');

    % Row 2: RFD_F error
    ax2 = nexttile(tl4, 3 + col); hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
    h1 = loglog(ax2, xt, max(tr.term_rfd, 1e-16), '^-', 'Color', cTrm, 'LineWidth', 1.2, 'MarkerSize', 4.8);
    h2 = loglog(ax2, xt, max(tr.block_rfd, 1e-16), 's--', 'Color', cBlk, 'LineWidth', 1.2, 'MarkerSize', 4.8);
    h3 = loglog(ax2, xt, max(tr.doubling_rfd, 1e-16), 'o:', 'Color', cDbl, 'LineWidth', 1.4, 'MarkerSize', 5.0, 'MarkerFaceColor', cDbl);
    set(ax2, 'XScale', 'log', 'YScale', 'log', 'XDir', 'reverse');
    xlim(ax2, [5e-13, 2e-4]); ylim(ax2, [1e-16, 1e-1]);
    yticks(ax2, 10.^(-16:5:-1));
    if col == 1
        ylabel(ax2, 'RFD_F');
        hLeg4 = [h3, h2, h1];
    end

    % Row 3: Median time (ms) — Primary solid, Repro dashed
    ax3 = nexttile(tl4, 6 + col); hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on');
    plot(ax3, xt, 1e3 * tr.term_med_p, '^-', 'Color', cTrm, 'LineWidth', 1.2, 'MarkerSize', 4.5);
    plot(ax3, xt, 1e3 * tr.term_med_r, '^--', 'Color', cTrm, 'LineWidth', 0.9, 'MarkerSize', 4.0);
    plot(ax3, xt, 1e3 * tr.block_med_p, 's-', 'Color', cBlk, 'LineWidth', 1.2, 'MarkerSize', 4.5);
    plot(ax3, xt, 1e3 * tr.block_med_r, 's--', 'Color', cBlk, 'LineWidth', 0.9, 'MarkerSize', 4.0);
    plot(ax3, xt, 1e3 * tr.doubling_med_p, 'o-', 'Color', cDbl, 'LineWidth', 1.3, 'MarkerSize', 4.5, 'MarkerFaceColor', cDbl);
    plot(ax3, xt, 1e3 * tr.doubling_med_r, 'o--', 'Color', cDbl, 'LineWidth', 0.9, 'MarkerSize', 4.0);
    set(ax3, 'XScale', 'log', 'XDir', 'reverse');
    xlim(ax3, [5e-13, 2e-4]);
    yt = 1e3 * [tr.term_med_p, tr.block_med_p, tr.doubling_med_p, tr.term_med_r, tr.block_med_r, tr.doubling_med_r];
    ylim(ax3, [max(0, min(yt)*0.75), max(yt)*1.25]);
    xlabel(ax3, 'Series tolerance \epsilon');
    if col == 1, ylabel(ax3, 'Time (ms)'); end
end
lg4 = legend(hLeg4, {'Doubling', 'Block', 'Term'}, 'Orientation', 'horizontal', 'NumColumns', 3, 'Box', 'off', 'FontSize', 8.5);
lg4.Layout.Tile = 'north';
exportBoth(fig4, pdfDir, pngDir, 'tolerance_sensitivity');

% =========================================================================
% 5-7. Standard error-history figures (Figs. 5.6, 5.7, 5.8)
% =========================================================================
histSpecs = {
    'N1',  'normal_ss_error_history';
    'NN1', 'normal_nonnormal_ss_error_history';
    'M1',  'nonnormal_ss_error_history';
};
for si = 1:3
    tag = histSpecs{si, 1};
    fname = histSpecs{si, 2};
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.0 3.05]);
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    tLabels = {'(a) T = 1', '(b) T = 10'};
    hNames = {}; hObjs = gobjects(0);
    for hi = 1:2
        Tval = 1; if hi == 2, Tval = 10; end
        hr = u.expU5.errHist.(sprintf('%s_T%d', tag, Tval));
        ax = nexttile(tl, hi); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        cand = {
            'Doubling', hr.doubling, cDbl, 'o-', true;
            'Block',    hr.block,    cBlk, 's-', false;
            'Term',     hr.term,     cTrm, '^-', false;
            'Matrix-BDF2', hr.bdf,   cBdf, 'v-.', false;
            'Matrix-ROS2', hr.ros,   cRos, 'p-.', false;
            'ode15s',   hr.ode15s,   cO15, 'd--', false;
            'ode23tb',  hr.ode23tb,  cO23, '+:', false;
            'ode45',    hr.ode45,    cO45, 'x:', false;
        };
        for ci = 1:size(cand, 1)
            yv = cand{ci, 2};
            if all(~isfinite(yv)), continue; end
            mfc = 'none';
            if cand{ci, 5}, mfc = cand{ci, 3}; end
            h = semilogy(ax, hr.t, max(yv, 1e-16), cand{ci, 4}, 'Color', cand{ci, 3}, ...
                'LineWidth', 1.25, 'MarkerSize', 3.8, 'MarkerFaceColor', mfc);
            if hi == 1
                hObjs(end+1) = h; %#ok<AGROW>
                hNames{end+1} = cand{ci, 1}; %#ok<AGROW>
            end
        end
        set(ax, 'YScale', 'log');
        xlabel(ax, 'Time t');
        if hi == 1, ylabel(ax, 'Relative error'); end
        title(ax, tLabels{hi}, 'FontWeight', 'normal');
        ylim(ax, [1e-16, 1e1]);
        yticks(ax, 10.^(-16:4:0));
    end
    lg = legend(hObjs, hNames, 'Orientation', 'horizontal', 'NumColumns', 4, 'Box', 'off', 'FontSize', 8.0);
    lg.Layout.Tile = 'north';
    exportBoth(fig, pdfDir, pngDir, fname);
end

fprintf('All 7 unified R2026b figures exported to %s and %s\n', pdfDir, pngDir);
end

function exportBoth(fig, pdfDir, pngDir, baseName)
exportgraphics(fig, fullfile(pdfDir, [baseName '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(pngDir, [baseName '.png']), 'Resolution', 300);
close(fig);
end
