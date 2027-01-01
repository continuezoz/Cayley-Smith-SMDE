function generate_r3_figures()
%GENERATE_R3_FIGURES Export vector PDFs and 300-dpi PNG previews for JFI R2.
%   Strict zero-occlusion and concise-legend rules enforced.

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

load(fullfile(resultsDir, 'r3_results.mat'), 'results');
cPath = fullfile(resultsDir, 'r3_consensus.mat');
hasConsensus = exist(cPath, 'file') > 0;
if hasConsensus
    tmpC = load(cPath, 'res');
    cres = tmpC.res;
end

% Consistent publication palette (colorblind-safe, grayscale-distinct markers)
cDbl = [0.00, 0.35, 0.70]; % deep blue
cBlk = [0.85, 0.33, 0.10]; % vermilion
cTrm = [0.47, 0.67, 0.19]; % olive green
cSyl = [0.15, 0.15, 0.15]; % charcoal
cAdi = [0.49, 0.18, 0.56]; % purple
cBdf = [0.93, 0.69, 0.13]; % ochre
cRos = [0.30, 0.75, 0.93]; % sky blue
cOde = [0.64, 0.08, 0.18]; % crimson

set(groot, 'defaultAxesFontName', 'Times New Roman');
set(groot, 'defaultAxesFontSize', 9.5);
set(groot, 'defaultTextFontName', 'Times New Roman');
set(groot, 'defaultTextFontSize', 9.5);
set(groot, 'defaultAxesLineWidth', 0.8);

% =========================================================================
% Fig 1: Work-Precision Diagrams (2 panels)
% =========================================================================
fig1 = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.2 3.35]);
tl1 = tiledlayout(fig1, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

panelNames = {'sym_100x80', 'complex_nonsym_100x80'};
panelTitles = {'(a) Symmetric 100\times80', '(b) Non-symmetric complex 100\times80'};
hAll = [];
for p = 1:2
    ax = nexttile(tl1, p); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    if hasConsensus
        d = cres.expD_wp.(panelNames{p});
        sylErr = d.sylE;
    else
        d = results.exp2.(panelNames{p});
        sylErr = d.sylRes;
    end
    h1 = loglog(ax, d.trmT, max(d.trmE, 1e-16), '^-', 'Color', cTrm, 'LineWidth', 1.3, 'MarkerSize', 5.0);
    h2 = loglog(ax, d.blkT, max(d.blkE, 1e-16), 's-', 'Color', cBlk, 'LineWidth', 1.3, 'MarkerSize', 5.0);
    h3 = loglog(ax, d.dblT, max(d.dblE, 1e-16), 'o-', 'Color', cDbl, 'LineWidth', 1.6, 'MarkerSize', 5.5, 'MarkerFaceColor', cDbl);
    h4 = loglog(ax, d.adiT, max(d.adiE, 1e-16), 'd--', 'Color', cAdi, 'LineWidth', 1.2, 'MarkerSize', 4.8);
    h5 = loglog(ax, d.bdfT, max(d.bdfE, 1e-16), 'v-.', 'Color', cBdf, 'LineWidth', 1.2, 'MarkerSize', 4.8);
    h6 = loglog(ax, d.rosT, max(d.rosE, 1e-16), 'p-.', 'Color', cRos, 'LineWidth', 1.2, 'MarkerSize', 5.5);
    validOde = isfinite(d.odeT) & isfinite(d.odeE);
    h7 = loglog(ax, d.odeT(validOde), max(d.odeE(validOde), 1e-16), 'x:', 'Color', cOde, 'LineWidth', 1.3, 'MarkerSize', 6.5);
    h8 = loglog(ax, d.sylT, max(sylErr, 1e-16), 'kh', 'MarkerSize', 8.5, 'MarkerFaceColor', cSyl, 'LineStyle', 'none');
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xlabel(ax, 'Median solve time (s)');
    if p == 1, ylabel(ax, 'Relative error (RFD_F)'); end
    title(ax, panelTitles{p}, 'FontWeight', 'normal');
    ylim(ax, [1e-16, 1e1]);
    xlim(ax, [min([d.dblT, d.sylT])*0.6, max([d.odeT(validOde), d.rosT, d.trmT])*1.8]);
    yticks(ax, 10.^(-16:4:0));
    if p == 1
        hAll = [h3, h2, h1, h8, h4, h5, h6, h7];
    end
end
lg1 = legend(hAll, {'Doubling', 'Block', 'Term', 'Sylvester+expm', 'ADI+expm', 'Matrix-BDF2', 'Matrix-ROS2', 'ODE'}, ...
    'Orientation', 'horizontal', 'NumColumns', 4, 'Box', 'off', 'FontSize', 8.5);
lg1.Layout.Tile = 'north';
exportBoth(fig1, pdfDir, pngDir, 'r3_work_precision');

% =========================================================================
% Fig 2: Multi-size Scaling & Stage Breakdown (3 panels)
% =========================================================================
fig2 = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.4 3.45]);
tl2 = tiledlayout(fig2, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): Symmetric total time scaling (equal-accuracy solvers only)
axA = nexttile(tl2, 1); hold(axA, 'on'); grid(axA, 'on'); box(axA, 'on');
if hasConsensus
    symArr = cres.expC_sym;
    nsArr = cres.expC_nonsym;
else
    symArr = results.exp1a;
    nsArr = results.exp1b;
end
[lA, tDblA, tBlkA, tSylA, tAdiA, ~] = extractTotalTimes(symArr);
p1 = loglog(axA, lA, tDblA, 'o-', 'Color', cDbl, 'LineWidth', 1.5, 'MarkerSize', 5, 'MarkerFaceColor', cDbl);
p2 = loglog(axA, lA, tBlkA, 's-', 'Color', cBlk, 'LineWidth', 1.3, 'MarkerSize', 5);
p3 = loglog(axA, lA, tSylA, 'h-', 'Color', cSyl, 'LineWidth', 1.3, 'MarkerSize', 5.5, 'MarkerFaceColor', cSyl);
p4 = loglog(axA, lA, tAdiA, 'd--', 'Color', cAdi, 'LineWidth', 1.2, 'MarkerSize', 4.5);
set(axA, 'XScale', 'log', 'YScale', 'log');
xlabel(axA, 'Row dimension l');
ylabel(axA, 'Median time (s)');
title(axA, '(a) Symmetric total time', 'FontWeight', 'normal');
xlim(axA, [80, 1250]); ylim(axA, [1.5e-3, 18]);

% Panel (b): Non-symmetric stationary SOLVE time (equal-accuracy solvers only)
axB = nexttile(tl2, 2); hold(axB, 'on'); grid(axB, 'on'); box(axB, 'on');
[lB, sDblB, sBlkB, sSylB, sAdiB, ~] = extractSolveTimes(nsArr);
loglog(axB, lB, sDblB, 'o-', 'Color', cDbl, 'LineWidth', 1.5, 'MarkerSize', 5, 'MarkerFaceColor', cDbl);
loglog(axB, lB, sBlkB, 's-', 'Color', cBlk, 'LineWidth', 1.3, 'MarkerSize', 5);
loglog(axB, lB, sSylB, 'h-', 'Color', cSyl, 'LineWidth', 1.3, 'MarkerSize', 5.5, 'MarkerFaceColor', cSyl);
loglog(axB, lB, sAdiB, 'd--', 'Color', cAdi, 'LineWidth', 1.2, 'MarkerSize', 4.5);
set(axB, 'XScale', 'log', 'YScale', 'log');
xlabel(axB, 'Row dimension l');
ylabel(axB, 'Stationary solve (s)');
title(axB, '(b) Non-symmetric solve time', 'FontWeight', 'normal');
xlim(axB, [80, 1250]); ylim(axB, [8e-4, 3.0]);

% Panel (c): Median stage breakdown at non-symmetric 1000x800
axC = nexttile(tl2, 3); hold(axC, 'on'); grid(axC, 'on'); box(axC, 'on');
recNS = nsArr{end}; % 1000x800
if isfield(recNS.methods.doubling, 'stages')
    md = recNS.methods.doubling.stages;
    mb = recNS.methods.block.stages;
    ms = recNS.methods.sylvester.stages;
    ma = recNS.methods.adi.stages;
    Bdata = [
        md.t_eig_med + md.t_shift_med, md.t_lu_med, md.t_ser_med, md.t_expm_med + md.t_prop_med;
        mb.t_eig_med + mb.t_shift_med, mb.t_lu_med, mb.t_ser_med, mb.t_expm_med + mb.t_prop_med;
        0,                             ms.t_lu_med, 0,            ms.t_expm_med + ms.t_prop_med;
        ma.t_eig_med + ma.t_shift_med, ma.t_lu_med, ma.t_ser_med, ma.t_expm_med + ma.t_prop_med;
    ];
else
    md = recNS.methods.doubling.info;
    mb = recNS.methods.block.info;
    ms = recNS.methods.sylvester.info;
    ma = recNS.methods.adi.info;
    Bdata = [
        md.t_eig + md.t_shift, md.t_cayley_lu, md.t_series, md.t_expm + md.t_prop;
        mb.t_eig + mb.t_shift, mb.t_cayley_lu, mb.t_series, mb.t_expm + mb.t_prop;
        0,                     ms.t_solve,     0,           ms.t_expm + ms.t_prop;
        ma.t_eig + ma.t_shift, ma.t_factor,    ma.t_iter,   ma.t_expm + ma.t_prop;
    ];
end
hb = bar(axC, 1:4, Bdata, 'stacked', 'BarWidth', 0.58);
barCols = {[0.20 0.50 0.80], [0.90 0.48 0.15], [0.25 0.68 0.40], [0.65 0.65 0.68]};
for k = 1:4, hb(k).FaceColor = barCols{k}; hb(k).EdgeColor = 'none'; end
xticks(axC, 1:4); xticklabels(axC, {'Doubl.', 'Block', 'Sylv.', 'ADI'});
ylabel(axC, 'Median time (s)');
title(axC, '(c) 1000\times800 stage split', 'FontWeight', 'normal');
ylim(axC, [0, max(sum(Bdata, 2)) * 1.42]);
legend(axC, {'eig+q', 'LU/Schur', 'Series/it', 'expm+prop'}, ...
    'Location', 'north', 'Box', 'off', 'FontSize', 6.4, 'NumColumns', 2);

lg2 = legend([p1, p2, p3, p4], {'Doubling', 'Block', 'Sylvester+expm', 'ADI+expm'}, ...
    'Orientation', 'horizontal', 'NumColumns', 4, 'Box', 'off', 'FontSize', 8.5);
lg2.Layout.Tile = 'north';
exportBoth(fig2, pdfDir, pngDir, 'r3_scaling_and_breakdown');

% =========================================================================
% Fig 3: Cold-Process Memory Scaling (if CSV exists)
% =========================================================================
memCsv = fullfile(resultsDir, 'r3_memory.csv');
if exist(memCsv, 'file')
    Tmem = readtable(memCsv);
    fig3 = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 5.6 3.05]);
    axM = axes(fig3); hold(axM, 'on'); grid(axM, 'on'); box(axM, 'on');
    szLabels = {'320\times256', '640\times512', '1000\times800'};
    szLs = [320, 640, 1000];
    mList = {'doubling', 'block', 'sylvester', 'adi', 'bdf2', 'ros2'};
    mDisp = {'Doubling', 'Block', 'Sylvester+expm', 'ADI+expm', 'Matrix-BDF2', 'Matrix-ROS2'};
    mCols = [cDbl; cBlk; cSyl; cAdi; cBdf; cRos];
    Ymat = NaN(numel(szLs), numel(mList));
    for si = 1:numel(szLs)
        for mi = 1:numel(mList)
            idx = (Tmem.l == szLs(si)) & strcmp(Tmem.method, mList{mi});
            if any(idx)
                Ymat(si, mi) = Tmem.delta_mib(find(idx, 1));
            end
        end
    end
    hbM = bar(axM, 1:numel(szLs), Ymat, 'grouped', 'BarWidth', 0.8);
    for mi = 1:numel(mList)
        hbM(mi).FaceColor = mCols(mi, :);
        hbM(mi).EdgeColor = 'none';
    end
    xticks(axM, 1:numel(szLs)); xticklabels(axM, szLabels);
    ylabel(axM, 'Working-set increase (MiB)');
    xlabel(axM, 'Matrix dimensions (l \times m)');
    ylim(axM, [0, max(Ymat(:), [], 'omitnan') * 1.25]);
    legend(axM, mDisp, 'Location', 'northoutside', 'NumColumns', 3, 'Box', 'off', 'FontSize', 8.2);
    exportBoth(fig3, pdfDir, pngDir, 'r3_memory_scaling');
end

% =========================================================================
% Fig 4: Rounding-Error & Conditioning Sensitivity across q / q*
% =========================================================================
fig4 = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 6.8 3.2]);
tl4 = tiledlayout(fig4, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

rn = results.exp3.round_normal;
rnn = results.exp3.round_nonnormal;
rnRes = rn.res;
if isfield(rn, 'res_cont'), rnRes = rn.res_cont; end
rnnOff = rnn.res;
rnnCont = rnn.res;
if isfield(rnn, 'res_off'), rnnOff = rnn.res_off; end
if isfield(rnn, 'res_cont'), rnnCont = rnn.res_cont; end

ax4a = nexttile(tl4, 1); hold(ax4a, 'on'); grid(ax4a, 'on'); box(ax4a, 'on');
q1 = loglog(ax4a, rn.ratios, rnRes, 'o-', 'Color', cDbl, 'LineWidth', 1.4, 'MarkerSize', 4.5, 'MarkerFaceColor', cDbl);
q2 = loglog(ax4a, rnn.ratios, rnnOff, 's--', 'Color', cBlk, 'LineWidth', 1.3, 'MarkerSize', 4.5);
q3 = loglog(ax4a, rnn.ratios, rnnCont, 'd-', 'Color', cAdi, 'LineWidth', 1.4, 'MarkerSize', 4.5, 'MarkerFaceColor', cAdi);
xline(ax4a, 1, 'k--', 'LineWidth', 0.9);
set(ax4a, 'XScale', 'log', 'YScale', 'log');
xlabel(ax4a, 'Shift ratio q / q^*');
ylabel(ax4a, 'Stationary residual r_n');
title(ax4a, '(a) Residual sensitivity', 'FontWeight', 'normal');
xlim(ax4a, [1e-4, 1e4]); ylim(ax4a, [1e-15, 1e7]);

ax4b = nexttile(tl4, 2); hold(ax4b, 'on'); grid(ax4b, 'on'); box(ax4b, 'on');
loglog(ax4b, rn.ratios, rn.kQA, 'o-', 'Color', cDbl, 'LineWidth', 1.4, 'MarkerSize', 4.5, 'MarkerFaceColor', cDbl);
loglog(ax4b, rnn.ratios, rnn.kQA, 's-', 'Color', cBlk, 'LineWidth', 1.4, 'MarkerSize', 4.5);
xline(ax4b, 1, 'k--', 'LineWidth', 0.9);
set(ax4b, 'XScale', 'log', 'YScale', 'log');
xlabel(ax4b, 'Shift ratio q / q^*');
ylabel(ax4b, '\kappa_2(qI - A)');
title(ax4b, '(b) Cayley matrix conditioning', 'FontWeight', 'normal');
xlim(ax4b, [1e-4, 1e4]); ylim(ax4b, [5e-1, 5e7]);

lg4 = legend([q1, q2, q3], {'Normal', 'Bidiag-Strong (unassisted)', 'Bidiag-Strong (continued)'}, ...
    'Orientation', 'horizontal', 'NumColumns', 3, 'Box', 'off', 'FontSize', 8.2);
lg4.Layout.Tile = 'north';
exportBoth(fig4, pdfDir, pngDir, 'r3_nonnormal_rounding');

% =========================================================================
% Fig 5: Six-Mode Flexible Antenna Two-Switch & Closed-Loop LQR (3x2)
% =========================================================================
ant = results.exp5;
tAll = ant.tAll;
cl = ant.cl;
tPost = cl.tPost;
fig5 = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.2 6.0]);
tl5 = tiledlayout(fig5, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): Mode 1 displacement across Switch 1 (t = 0 s)
idxZ1 = (tAll >= -20) & (tAll <= 60);
ax5a = nexttile(tl5, 1); hold(ax5a, 'on'); grid(ax5a, 'on'); box(ax5a, 'on');
la1 = plot(ax5a, tAll(idxZ1), ant.etaAll_as(1, idxZ1), '--', 'Color', cBlk, 'LineWidth', 1.25);
la2 = plot(ax5a, tAll(idxZ1), ant.etaAll_smde(1, idxZ1), '-', 'Color', cDbl, 'LineWidth', 1.4);
xline(ax5a, 0, 'k:', 'LineWidth', 0.9);
xlabel(ax5a, 'Time t (s)'); ylabel(ax5a, 'Mode-1 disp. a_1');
title(ax5a, '(a) Mode 1 across switch 1 (t = 0 s)', 'FontWeight', 'normal');
xlim(ax5a, [-20, 60]);

% Panel (b): Mode 3 displacement across Switch 2 (t = 300 s)
idxZ2 = (tAll >= 280) & (tAll <= 360);
ax5b = nexttile(tl5, 2); hold(ax5b, 'on'); grid(ax5b, 'on'); box(ax5b, 'on');
plot(ax5b, tAll(idxZ2), ant.etaAll_as(5, idxZ2), '--', 'Color', cBlk, 'LineWidth', 1.25);
plot(ax5b, tAll(idxZ2), ant.etaAll_smde(5, idxZ2), '-', 'Color', cDbl, 'LineWidth', 1.4);
xline(ax5b, 300, 'k:', 'LineWidth', 0.9);
xlabel(ax5b, 'Time t (s)'); ylabel(ax5b, 'Mode-3 disp. a_3');
title(ax5b, '(b) Mode 3 across switch 2 (t = 300 s)', 'FontWeight', 'normal');
xlim(ax5b, [280, 360]);
a3Max = max(abs([ant.etaAll_as(5, idxZ2), ant.etaAll_smde(5, idxZ2)]));
if a3Max > 0
    ylim(ax5b, [-1.15 * a3Max, 1.15 * a3Max]);
end

% Panel (c): Closed-loop attitude tracking error e_y(t) (piecewise across t=300+)
ax5c = nexttile(tl5, 3); hold(ax5c, 'on'); grid(ax5c, 'on'); box(ax5c, 'on');
tSeg = [ant.t1, NaN, ant.t2];
plot(ax5c, tSeg, [cl.ey_as1, NaN, cl.ey_as2_full], '--', 'Color', cBlk, 'LineWidth', 1.2);
plot(ax5c, tSeg, [cl.ey_sm1, NaN, cl.ey_sm2_full], '-', 'Color', cDbl, 'LineWidth', 1.4);
xline(ax5c, 0, 'k:', 'LineWidth', 0.9);
xline(ax5c, 300, 'k:', 'LineWidth', 0.9);
xlabel(ax5c, 'Time t (s)'); ylabel(ax5c, 'Tracking error e_y(t)');
title(ax5c, '(c) Closed-loop output tracking error', 'FontWeight', 'normal');
xlim(ax5c, [-12, 600]);
eyPad = cl.max_ey_as * 1.15;
ylim(ax5c, [-eyPad, eyPad]);

% Panel (d): Closed-loop feedback control correction du_fb(t) (piecewise incl. t=300+ spike)
ax5d = nexttile(tl5, 4); hold(ax5d, 'on'); grid(ax5d, 'on'); box(ax5d, 'on');
plot(ax5d, tSeg, [cl.du_as1, NaN, cl.du_as2_full], '--', 'Color', cBlk, 'LineWidth', 1.15);
plot(ax5d, tSeg, [cl.du_sm1, NaN, cl.du_sm2_full], '-', 'Color', cDbl, 'LineWidth', 1.4);
xline(ax5d, 0, 'k:', 'LineWidth', 0.9);
xline(ax5d, 300, 'k:', 'LineWidth', 0.9);
xlabel(ax5d, 'Time t (s)'); ylabel(ax5d, 'Feedback input \Deltau_{fb}(t)');
title(ax5d, '(d) Closed-loop feedback control spike', 'FontWeight', 'normal');
xlim(ax5d, [-12, 600]);
duPad = cl.max_du_as * 1.15;
ylim(ax5d, [-duPad, duPad]);

% Panel (e): Closed-loop physical six-mode vibration energy over [0, 600] s
ax5e = nexttile(tl5, 5); hold(ax5e, 'on'); grid(ax5e, 'on'); box(ax5e, 'on');
plot(ax5e, tPost, cl.E_as_cl, '--', 'Color', cBlk, 'LineWidth', 1.05);
plot(ax5e, tPost, cl.E_sm_cl, '-', 'Color', cDbl, 'LineWidth', 1.2);
xline(ax5e, 300, 'k:', 'LineWidth', 0.9);
xlabel(ax5e, 'Time t (s)'); ylabel(ax5e, 'Vibration energy $\mathcal{E}(t)$', 'Interpreter', 'latex');
title(ax5e, '(e) Closed-loop six-mode vibration energy', 'FontWeight', 'normal');
xlim(ax5e, [0, 600]);
ylim(ax5e, [0, max([cl.E_as_cl, cl.E_sm_cl]) * 1.15]);

% Panel (f): Free-transient energy amplitude decay on log scale (Regimes 1 & 2)
ax5f = nexttile(tl5, 6); hold(ax5f, 'on'); grid(ax5f, 'on'); box(ax5f, 'on');
semilogy(ax5f, ant.t1, max(sqrt(ant.Ee1), 1e-8), '-', 'Color', cDbl, 'LineWidth', 1.3);
semilogy(ax5f, ant.t2(2:end), max(sqrt(ant.Ee2), 1e-8), '-', 'Color', cDbl, 'LineWidth', 1.3);
xline(ax5f, 300, 'k:', 'LineWidth', 0.9);
xlabel(ax5f, 'Time t (s)'); ylabel(ax5f, 'Transient amp. $\mathcal{E}_e^{1/2}$', 'Interpreter', 'latex');
title(ax5f, '(f) Free-transient decay (log scale)', 'FontWeight', 'normal');
set(ax5f, 'YScale', 'log');
xlim(ax5f, [0, 600]); ylim(ax5f, [1e-3, 1e-1]);

lg5 = legend([la1, la2], {'Algebraic-map replacement (AS)', 'SMDE transition'}, ...
    'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 8.8);
lg5.Layout.Tile = 'north';
exportBoth(fig5, pdfDir, pngDir, 'r3_antenna_multiswitch');

fprintf('All R2 figures exported to %s and %s\n', pdfDir, pngDir);
end

function [ls, tDbl, tBlk, tSyl, tAdi, tBdf] = extractTotalTimes(cellArr)
n = numel(cellArr);
ls = zeros(1,n); tDbl = NaN(1,n); tBlk = NaN(1,n); tSyl = NaN(1,n); tAdi = NaN(1,n); tBdf = NaN(1,n);
for k = 1:n
    r = cellArr{k}; ls(k) = r.l; m = r.methods;
    if isfield(m,'doubling'), tDbl(k) = m.doubling.t_median; end
    if isfield(m,'block'),    tBlk(k) = m.block.t_median; end
    if isfield(m,'sylvester'),tSyl(k) = m.sylvester.t_median; end
    if isfield(m,'adi'),      tAdi(k) = m.adi.t_median; end
    if isfield(m,'bdf2'),     tBdf(k) = m.bdf2.t_median; end
end
end

function [ls, sDbl, sBlk, sSyl, sAdi, sBdf] = extractSolveTimes(cellArr)
n = numel(cellArr);
ls = zeros(1,n); sDbl = NaN(1,n); sBlk = NaN(1,n); sSyl = NaN(1,n); sAdi = NaN(1,n); sBdf = NaN(1,n);
for k = 1:n
    r = cellArr{k}; ls(k) = r.l; m = r.methods;
    if isfield(m,'doubling'), sDbl(k) = m.doubling.t_solve_median; end
    if isfield(m,'block'),    sBlk(k) = m.block.t_solve_median; end
    if isfield(m,'sylvester'),sSyl(k) = m.sylvester.t_solve_median; end
    if isfield(m,'adi'),      sAdi(k) = m.adi.t_solve_median; end
    if isfield(m,'bdf2'),     sBdf(k) = m.bdf2.t_solve_median; end
end
end

function exportBoth(fig, pdfDir, pngDir, baseName)
exportgraphics(fig, fullfile(pdfDir, [baseName '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(pngDir, [baseName '.png']), 'Resolution', 300);
close(fig);
end
