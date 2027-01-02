function run_r3_unify_all(runMode)
%RUN_R3_UNIFY_ALL Unified MATLAB R2026b experiment suite for Sections 5.1-5.3, 5.6, 5.7.
%   runMode: 'all' (default), 'u123', 'u12_ega', 'u45', 'u5', 'u5_small', 'u5_large', or 'u5_n1'.
%   Generates data/results/r3_unified_all.mat using the single unified Algorithm 1
%   (solveUnifiedCayleySMDE.m) with single-LU Cayley formation, fast
%   O((l+m)log(l+m)) shift selection, exact phi(q) bounds, and scale-invariant
%   relative target tau_rel.
if nargin < 1 || isempty(runMode), runMode = 'all'; end
runMode = lower(char(string(runMode)));
doU123   = strcmp(runMode, 'all') || strcmp(runMode, 'u123');
doU12Ega = strcmp(runMode, 'u12_ega');
doU4     = strcmp(runMode, 'all') || strcmp(runMode, 'u45');
doU5     = strcmp(runMode, 'all') || strcmp(runMode, 'u45') || strcmp(runMode, 'u5') || strcmp(runMode, 'u5_small') || strcmp(runMode, 'u5_large') || strcmp(runMode, 'u5_n1');
onlyU5Small = strcmp(runMode, 'u5_small');
onlyU5Large = strcmp(runMode, 'u5_large');
onlyU5N1    = strcmp(runMode, 'u5_n1');

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root, 'src')));
mtxDir = fullfile(root, 'data', 'matrices');
resultsDir = fullfile(root, 'data', 'results');
if ~exist(resultsDir, 'dir'), mkdir(resultsDir); end

outPath = fullfile(resultsDir, 'r3_unified_all.mat');
if exist(outPath, 'file') && ~strcmp(runMode, 'all')
    tmpLoad = load(outPath, 'u');
    u = tmpLoad.u;
else
    u = struct();
end
u.env = struct('matlabVersion', version, 'computer', computer, 'timestamp', datestr(now, 31));
fprintf('=== MATLAB %s — Unified R2026b Suite (mode=%s) ===\n', version, runMode);

optsU1 = struct('tolMode','relative','useFastShift',true,'useExactRho',true,'earlyStop',true,'maxSeriesOrder',100000);
optsU1D = optsU1; optsU1D.residualContinue = true;

if doU12Ega
% =========================================================================
% Targeted refresh: ONLY EGA-exp entries in Exp U1 (Table 5.1) & Exp U2 (Table 5.2)
% =========================================================================
fprintf('\n=== Targeted EGA-exp Refresh (Exp U1 + Exp U2) ===\n');
p100 = makeLehmerMinijR2(100, 80, 1e-12);
Xref100 = makeSymEigRef(p100);
p100.egaExpOptions = struct('maxSteps', 30, 'residualTolerance', 1e-8, 'maxWallTime', 300);
for camp = 1:2
    if camp == 1, cname = 'primary'; else, cname = 'reproduction'; end
    runMethodU(p100, 'ega_exp', optsU1, optsU1D); % 1 warm-up
    nCalls = 5; ts = zeros(nCalls, 1); maxRfd = 0; maxRes = 0;
    for k = 1:nCalls
        [Xk, info] = runMethodU(p100, 'ega_exp', optsU1, optsU1D);
        ts(k) = info.t_total;
        maxRfd = max(maxRfd, computeRFDF(Xk, Xref100));
        maxRes = max(maxRes, info.res);
    end
    tc = tinv0975(nCalls - 1);
    mu = mean(ts); sd = std(ts, 0); v = var(ts, 0);
    hw = tc * sd / sqrt(nCalls);
    qs = prctileLocal(ts, [25, 50, 75]);
    rec = struct('nCalls', nCalls, 'mean', mu, 'sd', sd, 'var', v, ...
        'ciLow', mu - hw, 'ciHigh', mu + hw, 'q1', qs(1), 'med', qs(2), 'q3', qs(3), ...
        'maxRfd', maxRfd, 'maxRes', maxRes, 'samples', ts);
    u.expU1.(cname).ega_exp = rec;
    fprintf('  U1 %-12s ega_exp (N=%d): mean=%.4f sd=%.4f var=%.4e CI=[%.4f,%.4f] med=%.4f [%.4f,%.4f] | RFD=%.4e res=%.4e\n', ...
        cname, nCalls, mu, sd, v, mu - hw, mu + hw, qs(2), qs(1), qs(3), maxRfd, maxRes);
end

caseNamesEga = [
    "scaling_20x16_r2_T2", "scaling_35x28_r2_T2", "scaling_55x44_r2_T2", ...
    "scaling_80x64_r2_T2", "scaling_115x92_r2_T2", "scaling_160x128_r2_T2", ...
    "scaling_320x256_r2_T2", "scaling_640x512_r2_T2"];
lmEga = prod(u.expU2.sizes, 2);
for camp = 1:2
    if camp == 1
        cname = 'primary'; cIdx = 1:numel(caseNamesEga);
    else
        cname = 'reproduction'; cIdx = numel(caseNamesEga):-1:1;
    end
    fprintf('  -- U2 EGA-exp campaign: %s --\n', cname);
    for ci = cIdx
        p = buildScalingCase(caseNamesEga(ci));
        p.seriesTolerance = 1e-10;
        l = size(p.A, 1); m = size(p.B, 1);
        p.egaExpOptions = struct('maxSteps', 30, 'residualTolerance', 1e-8, 'maxWallTime', 60);
        Xref = makeSymEigRef(p);
        nWarm = 1; nReps = 5;
        if l >= 320, nReps = 3; end
        status = "OK"; ts = nan(nReps, 1);
        maxRfd = NaN; maxRes = NaN; nVal = NaN; rVal = NaN;
        try
            for w = 1:nWarm
                [~, iw] = runMethodU(p, 'ega_exp', optsU1, optsU1D);
                if isfield(iw, 'status') && iw.status == "TLE"
                    status = "TLE"; break;
                end
            end
            if status ~= "TLE"
                maxRfd = 0; maxRes = 0;
                for k = 1:nReps
                    [Xk, info] = runMethodU(p, 'ega_exp', optsU1, optsU1D);
                    if isfield(info, 'status') && info.status == "TLE"
                        status = "TLE"; break;
                    end
                    if isfield(info, 'status') && info.status ~= "OK"
                        status = string(info.status);
                    end
                    ts(k) = info.t_total;
                    maxRfd = max(maxRfd, computeRFDF(Xk, Xref));
                    maxRes = max(maxRes, info.res);
                    nVal = info.n; rVal = info.r;
                end
            end
        catch ME
            status = "ERR";
            fprintf('    ERR %dx%d ega_exp: %s\n', l, m, ME.message);
        end
        if status == "TLE" || status == "ERR"
            medT = NaN;
        else
            medT = median(ts);
        end
        u.expU2.(cname){ci, 4} = struct('l', l, 'm', m, 'method', 'ega_exp', ...
            'status', char(status), 'medTime', medT, 'samples', ts, ...
            'maxRfd', maxRfd, 'maxRes', maxRes, 'q', NaN, 'n', nVal, 'r', rVal, 'phi', NaN);
        fprintf('    %3dx%-3d ega_exp  : %-14s med=%8.4f s | steps=%2g | RFD=%.4e res=%.4e\n', ...
            l, m, char(status), medT, nVal, maxRfd, maxRes);
    end
    tvec = nan(numel(caseNamesEga), 1);
    for ci = 1:numel(caseNamesEga)
        rec = u.expU2.(cname){ci, 4};
        if strcmp(rec.status, 'OK'), tvec(ci) = rec.medTime; end
    end
    ok = isfinite(tvec) & tvec > 0;
    if nnz(ok) >= 2
        pf = polyfit(log(lmEga(ok)), log(tvec(ok)), 1);
        u.expU2.slopes.(cname)(4) = pf(1);
    end
    fprintf('    Slope (OK only, %s) ega_exp = %.4f (n=%d)\n', cname, u.expU2.slopes.(cname)(4), nnz(ok));
end
save(outPath, 'u', '-v7.3');
fprintf('=== Saved targeted EGA-exp refresh to %s ===\n', outPath);
end % doU12Ega

if doU123
% =========================================================================
% Exp U1: Section 5.1 — 100x80 Repeatability (2 campaigns, 2 warm-ups, 20 calls)
% =========================================================================
fprintf('\n=== Exp U1: Section 5.1 Repeatability (100x80 lehmer/minij, eps=1e-12) ===\n');
p100 = buildScalingCase("scaling_80x64_r2_T2"); %#ok<NASGU>
p100 = makeLehmerMinijR2(100, 80, 1e-12);
Xref100 = makeSymEigRef(p100);
p100.egaExpOptions = struct('maxSteps', 30, 'residualTolerance', 1e-8, 'maxWallTime', 300);
p100.ebaExpOptions = struct('maxArnoldiSteps', 70, 'residualTolerance', 1e-8, ...
    'quadratureRelTol', 1e-10, 'quadratureAbsTol', 1e-12, ...
    'svdRelativeTolerance', 1e-12, 'materializeOutput', true);

methodsU1 = {'term', 'block', 'doubling', 'sylvester', 'adi', 'ega_exp', 'eba_exp'};
tcrit = 2.093024054408263; % t_{0.975, 19}
u1 = struct();
for camp = 1:2
    if camp == 1
        cname = 'primary'; order = 1:numel(methodsU1);
    else
        cname = 'reproduction'; order = numel(methodsU1):-1:1;
    end
    fprintf('  -- Campaign: %s --\n', cname);
    cStruct = struct();
    for oi = order
        mn = methodsU1{oi};
        nWarm = 2; nCalls = 20;
        if strcmp(mn, 'ega_exp') || strcmp(mn, 'eba_exp')
            nWarm = 1; nCalls = 5;
        end
        for w = 1:nWarm
            runMethodU(p100, mn, optsU1, optsU1D);
        end
        ts = zeros(nCalls, 1);
        maxRfd = 0; maxRes = 0;
        for k = 1:nCalls
            [Xk, info] = runMethodU(p100, mn, optsU1, optsU1D);
            ts(k) = info.t_total;
            maxRfd = max(maxRfd, computeRFDF(Xk, Xref100));
            maxRes = max(maxRes, info.res);
        end
        tc = tinv0975(nCalls - 1);
        mu = mean(ts); sd = std(ts, 0); v = var(ts, 0);
        hw = tc * sd / sqrt(nCalls);
        qs = prctileLocal(ts, [25, 50, 75]);
        rec = struct('nCalls', nCalls, 'mean', mu, 'sd', sd, 'var', v, ...
            'ciLow', mu - hw, 'ciHigh', mu + hw, 'q1', qs(1), 'med', qs(2), 'q3', qs(3), ...
            'maxRfd', maxRfd, 'maxRes', maxRes, 'samples', ts);
        cStruct.(mn) = rec;
        fprintf('    %-10s (N=%2d): %.4f +/- %.4f s | med=%.4f [%.4f,%.4f] | RFD=%.3e | res=%.3e\n', ...
            mn, nCalls, mu, sd, qs(2), qs(1), qs(3), maxRfd, maxRes);
    end
    u1.(cname) = cStruct;
end
u.expU1 = u1;
outPath = fullfile(resultsDir, 'r3_unified_all.mat');
save(outPath, 'u', '-v7.3');

% =========================================================================
% Exp U2: Section 5.2 — 8-Size Scaling (20x16 to 640x512, eps=1e-10)
% =========================================================================
fprintf('\n=== Exp U2: Section 5.2 Eight-Size Scaling (eps=1e-10) ===\n');
caseNames = [
    "scaling_20x16_r2_T2", "scaling_35x28_r2_T2", "scaling_55x44_r2_T2", ...
    "scaling_80x64_r2_T2", "scaling_115x92_r2_T2", "scaling_160x128_r2_T2", ...
    "scaling_320x256_r2_T2", "scaling_640x512_r2_T2"];
methodsU2 = {'term', 'block', 'doubling', 'ega_exp', 'eba_exp'};
u2 = struct();
u2.sizes = zeros(numel(caseNames), 2);
for ci = 1:numel(caseNames)
    p = buildScalingCase(caseNames(ci));
    p.seriesTolerance = 1e-10;
    u2.sizes(ci, :) = [size(p.A, 1), size(p.B, 1)];
end

for camp = 1:2
    if camp == 1
        cname = 'primary'; cIdx = 1:numel(caseNames); mIdx = 1:numel(methodsU2);
    else
        cname = 'reproduction'; cIdx = numel(caseNames):-1:1; mIdx = numel(methodsU2):-1:1;
    end
    fprintf('  -- Campaign: %s --\n', cname);
    data = cell(numel(caseNames), numel(methodsU2));
    for ci = cIdx
        p = buildScalingCase(caseNames(ci));
        p.seriesTolerance = 1e-10;
        l = size(p.A, 1); m = size(p.B, 1);
        p.egaExpOptions = struct('maxSteps', 30, 'residualTolerance', 1e-8, 'maxWallTime', 60);
        p.ebaExpOptions = struct('maxArnoldiSteps', 70, 'residualTolerance', 1e-8, ...
            'quadratureRelTol', 1e-10, 'quadratureAbsTol', 1e-12, ...
            'svdRelativeTolerance', 1e-12, 'materializeOutput', true);
        Xref = makeSymEigRef(p);
        for mi = mIdx
            mn = methodsU2{mi};
            isLarge = (l >= 320);
            nWarm = 1; nReps = 5;
            if isLarge && (strcmp(mn, 'term') || strcmp(mn, 'ega_exp') || strcmp(mn, 'eba_exp'))
                nReps = 3;
            end
            status = "OK";
            ts = nan(nReps, 1);
            maxRfd = NaN; maxRes = NaN; qVal = NaN; nVal = NaN; rVal = NaN; phiVal = NaN;
            try
                for w = 1:nWarm
                    [~, iw] = runMethodU(p, mn, optsU1, optsU1D);
                    if isfield(iw, 'status') && iw.status == "TLE"
                        status = "TLE"; break;
                    end
                end
                if status ~= "TLE"
                    maxRfd = 0; maxRes = 0;
                    for k = 1:nReps
                        [Xk, info] = runMethodU(p, mn, optsU1, optsU1D);
                        if isfield(info, 'status') && info.status == "TLE"
                            status = "TLE"; break;
                        end
                        if isfield(info, 'status') && info.status ~= "OK"
                            status = string(info.status);
                        end
                        ts(k) = info.t_total;
                        maxRfd = max(maxRfd, computeRFDF(Xk, Xref));
                        maxRes = max(maxRes, info.res);
                        qVal = info.q; nVal = info.n; rVal = info.r; phiVal = info.phi;
                    end
                end
            catch ME
                status = "ERR";
                fprintf('    ERR %dx%d %s: %s\n', l, m, mn, ME.message);
            end
            if status == "TLE" || status == "ERR"
                medT = NaN;
            else
                medT = median(ts);
            end
            data{ci, mi} = struct('l', l, 'm', m, 'method', mn, 'status', char(status), ...
                'medTime', medT, 'samples', ts, 'maxRfd', maxRfd, 'maxRes', maxRes, ...
                'q', qVal, 'n', nVal, 'r', rVal, 'phi', phiVal);
            fprintf('    %3dx%-3d %-9s: %-3s med=%8.4f s | n=%5g r=%2g | RFD=%.2e res=%.2e\n', ...
                l, m, mn, char(status), medT, nVal, rVal, maxRfd, maxRes);
        end
    end
    u2.(cname) = data;
end

% Compute log-log slopes for each method & campaign
u2.methods = methodsU2;
u2.slopes = struct();
lm = prod(u2.sizes, 2);
for camp = 1:2
    if camp == 1, cname = 'primary'; else, cname = 'reproduction'; end
    sArr = nan(1, numel(methodsU2));
    for mi = 1:numel(methodsU2)
        tvec = nan(numel(caseNames), 1);
        for ci = 1:numel(caseNames)
            rec = u2.(cname){ci, mi};
            if strcmp(rec.status, 'OK'), tvec(ci) = rec.medTime; end
        end
        ok = isfinite(tvec) & tvec > 0;
        if nnz(ok) >= 2
            pf = polyfit(log(lm(ok)), log(tvec(ok)), 1);
            sArr(mi) = pf(1);
        end
    end
    u2.slopes.(cname) = sArr;
    fprintf('  Slopes (%s): term=%.3f block=%.3f doubling=%.3f ega=%.3f eba=%.3f\n', ...
        cname, sArr(1), sArr(2), sArr(3), sArr(4), sArr(5));
end
u.expU2 = u2;
save(outPath, 'u', '-v7.3');

% =========================================================================
% Exp U3: Section 5.3 — Shift and Tolerance Sensitivity (3 cases, 2 campaigns)
% =========================================================================
fprintf('\n=== Exp U3: Section 5.3 Shift & Tolerance Sensitivity ===\n');
sensCases = {'real_normal', 'complex_normal', 'mod_nonnormal'};
u3 = struct();
for sci = 1:numel(sensCases)
    scName = sensCases{sci};
    p = buildSensCaseU(scName);
    l = size(p.A, 1); m = size(p.B, 1);
    if strcmp(scName, 'mod_nonnormal')
        Xref = makeKronRef(p);
    else
        Xref = makeSymEigRef(p);
    end
    eA = eig(p.A); eB = eig(p.B);
    [qStar, phiStar] = optimalJointCayleyShiftFast(p.A, p.B, eA, eB);
    qA = sqrt(min(abs(eA)) * max(abs(eA)));
    qB = sqrt(min(abs(eB)) * max(abs(eB)));
    phiA = max(abs((qA + eA)./(qA - eA))) * max(abs((qA + eB)./(qA - eB)));
    phiB = max(abs((qB + eA)./(qB - eA))) * max(abs((qB + eB)./(qB - eB)));
    if phiA <= phiB, qRef = qA; phiRef = phiA; else, qRef = qB; phiRef = phiB; end
    ratios = logspace(-2, 2, 17);
    qGrid = unique([qRef * ratios, qStar]);
    qGrid = sort(qGrid);

    % Shift sweep at eps=1e-10 for block and doubling (2 campaigns, 10 batches)
    p.seriesTolerance = 1e-10;
    sRec = struct('qRef', qRef, 'phiRef', phiRef, 'qStar', qStar, 'phiStar', phiStar, 'qGrid', qGrid);
    sRec.phi = zeros(1, numel(qGrid));
    sRec.order = zeros(1, numel(qGrid));
    sRec.doublingSteps = zeros(1, numel(qGrid));
    for mKey = {'block', 'doubling'}
        mn = mKey{1};
        sRec.([mn '_rfd']) = zeros(1, numel(qGrid));
        sRec.([mn '_res']) = zeros(1, numel(qGrid));
        sRec.([mn '_med_p']) = zeros(1, numel(qGrid));
        sRec.([mn '_q1_p'])  = zeros(1, numel(qGrid));
        sRec.([mn '_q3_p'])  = zeros(1, numel(qGrid));
        sRec.([mn '_med_r']) = zeros(1, numel(qGrid));
        sRec.([mn '_q1_r'])  = zeros(1, numel(qGrid));
        sRec.([mn '_q3_r'])  = zeros(1, numel(qGrid));
    end
    % Pre-calibrate batch counts and compute deterministic quantities
    nBatchCalls = zeros(1, numel(qGrid));
    for qi = 1:numel(qGrid)
        optsQ = struct('cayleyShift', qGrid(qi), 'precompEigA', eA, 'precompEigB', eB, ...
            'useFastShift', true, 'useExactRho', true, 'tolMode', 'relative', ...
            'earlyStop', true, 'maxSeriesOrder', 50000);
        optsQD = optsQ; optsQD.residualContinue = true;
        tCal = tic;
        [XB, mB] = solveUnifiedCayleySMDE(p, 'block', optsQ);
        dtCal = max(toc(tCal), 1e-5);
        [XD, mD] = solveUnifiedCayleySMDE(p, 'doubling', optsQD);
        sRec.phi(qi) = mB.phi;
        sRec.order(qi) = mB.truncationOrder;
        sRec.doublingSteps(qi) = mD.doublingSteps;
        sRec.block_rfd(qi) = computeRFDF(XB, Xref);
        sRec.block_res(qi) = mB.stationaryResidual;
        sRec.doubling_rfd(qi) = computeRFDF(XD, Xref);
        sRec.doubling_res(qi) = mD.stationaryResidual;
        nBatchCalls(qi) = max(5, min(200, ceil(0.03 / dtCal)));
    end
    for camp = 1:2
        if camp == 1
            sfx = 'p'; qIdx = 1:numel(qGrid);
        else
            sfx = 'r'; qIdx = numel(qGrid):-1:1;
        end
        for qi = qIdx
            optsQ = struct('cayleyShift', qGrid(qi), 'precompEigA', eA, 'precompEigB', eB, ...
                'useFastShift', true, 'useExactRho', true, 'tolMode', 'relative', ...
                'earlyStop', true, 'maxSeriesOrder', 50000);
            optsQD = optsQ; optsQD.residualContinue = true;
            nb = nBatchCalls(qi);
            for mKey = {'block', 'doubling'}
                mn = mKey{1};
                if strcmp(mn, 'block'), oo = optsQ; else, oo = optsQD; end
                for w = 1:2, solveUnifiedCayleySMDE(p, mn, oo); end
                bt = zeros(10, 1);
                for b = 1:10
                    tb = tic;
                    for c = 1:nb, solveUnifiedCayleySMDE(p, mn, oo); end
                    bt(b) = toc(tb) / nb;
                end
                qs = prctileLocal(bt, [25, 50, 75]);
                sRec.([mn '_q1_' sfx])(qi) = qs(1);
                sRec.([mn '_med_' sfx])(qi) = qs(2);
                sRec.([mn '_q3_' sfx])(qi) = qs(3);
            end
        end
    end

    % Tolerance sweep at q=qStar for term, block, doubling
    tols = [1e-4, 1e-6, 1e-8, 1e-10, 1e-12];
    tRec = struct('tols', tols, 'order', zeros(1, numel(tols)), 'doublingSteps', zeros(1, numel(tols)));
    for mKey = {'term', 'block', 'doubling'}
        mn = mKey{1};
        tRec.([mn '_rfd']) = zeros(1, numel(tols));
        tRec.([mn '_res']) = zeros(1, numel(tols));
        tRec.([mn '_med_p']) = zeros(1, numel(tols));
        tRec.([mn '_q1_p'])  = zeros(1, numel(tols));
        tRec.([mn '_q3_p'])  = zeros(1, numel(tols));
        tRec.([mn '_med_r']) = zeros(1, numel(tols));
        tRec.([mn '_q1_r'])  = zeros(1, numel(tols));
        tRec.([mn '_q3_r'])  = zeros(1, numel(tols));
    end
    nbTol = zeros(1, numel(tols));
    for ti = 1:numel(tols)
        pT = p; pT.seriesTolerance = tols(ti);
        optsT = struct('cayleyShift', qStar, 'precompEigA', eA, 'precompEigB', eB, ...
            'useFastShift', true, 'useExactRho', true, 'tolMode', 'relative', ...
            'earlyStop', true, 'maxSeriesOrder', 50000);
        optsTD = optsT; optsTD.residualContinue = true;
        tCal = tic;
        [XT, mT] = solveUnifiedCayleySMDE(pT, 'term', optsT);
        dtCal = max(toc(tCal), 1e-5);
        [XB, mB] = solveUnifiedCayleySMDE(pT, 'block', optsT);
        [XD, mD] = solveUnifiedCayleySMDE(pT, 'doubling', optsTD);
        tRec.order(ti) = mT.truncationOrder;
        tRec.doublingSteps(ti) = mD.doublingSteps;
        tRec.term_rfd(ti) = computeRFDF(XT, Xref); tRec.term_res(ti) = mT.stationaryResidual;
        tRec.block_rfd(ti) = computeRFDF(XB, Xref); tRec.block_res(ti) = mB.stationaryResidual;
        tRec.doubling_rfd(ti) = computeRFDF(XD, Xref); tRec.doubling_res(ti) = mD.stationaryResidual;
        nbTol(ti) = max(5, min(200, ceil(0.03 / dtCal)));
    end
    for camp = 1:2
        if camp == 1, sfx = 'p'; tIdx = 1:numel(tols); else, sfx = 'r'; tIdx = numel(tols):-1:1; end
        for ti = tIdx
            pT = p; pT.seriesTolerance = tols(ti);
            optsT = struct('cayleyShift', qStar, 'precompEigA', eA, 'precompEigB', eB, ...
                'useFastShift', true, 'useExactRho', true, 'tolMode', 'relative', ...
                'earlyStop', true, 'maxSeriesOrder', 50000);
            optsTD = optsT; optsTD.residualContinue = true;
            nb = nbTol(ti);
            for mKey = {'term', 'block', 'doubling'}
                mn = mKey{1};
                if strcmp(mn, 'doubling'), oo = optsTD; else, oo = optsT; end
                for w = 1:2, solveUnifiedCayleySMDE(pT, mn, oo); end
                bt = zeros(10, 1);
                for b = 1:10
                    tb = tic;
                    for c = 1:nb, solveUnifiedCayleySMDE(pT, mn, oo); end
                    bt(b) = toc(tb) / nb;
                end
                qs = prctileLocal(bt, [25, 50, 75]);
                tRec.([mn '_q1_' sfx])(ti) = qs(1);
                tRec.([mn '_med_' sfx])(ti) = qs(2);
                tRec.([mn '_q3_' sfx])(ti) = qs(3);
            end
        end
    end

    u3.(scName) = struct('shift', sRec, 'tol', tRec);
    fprintf('  %-15s (%dx%d): q*=%.6f q_ref=%.6f phi*=%.6f phi_ref=%.6f n(q*)=%d\n', ...
        scName, l, m, qStar, qRef, phiStar, phiRef, tRec.order(4));
    fprintf('    q_min=%.2e -> n=%d | q_max=%.2e -> n=%d | blk_t(q*)=%.3fms dbl_t(q*)=%.3fms\n', ...
        qGrid(1), sRec.order(1), qGrid(end), sRec.order(end), ...
        1e3*median(sRec.block_med_p(abs(qGrid-qStar)<1e-12)), ...
        1e3*median(sRec.doubling_med_p(abs(qGrid-qStar)<1e-12)));
    fprintf('    tol 1e-4->1e-12: n=%d->%d, err(dbl)=%.2e->%.2e, trm_t=%.3f->%.3fms, blk_t=%.3f->%.3fms, dbl_t=%.3f->%.3fms\n', ...
        tRec.order(1), tRec.order(end), tRec.doubling_rfd(1), tRec.doubling_rfd(end), ...
        1e3*tRec.term_med_p(1), 1e3*tRec.term_med_p(end), ...
        1e3*tRec.block_med_p(1), 1e3*tRec.block_med_p(end), ...
        1e3*tRec.doubling_med_p(1), 1e3*tRec.doubling_med_p(end));
end

% Extreme nonnormal 30x20 diagnostic
pExt = buildSensitivityCase("sensitivity_strong_nonnormal");
Kext = kron(eye(20), pExt.A) + kron(pExt.B.', eye(30));
[XextRef, ~] = solveSylvesterExpm(pExt);
optsExt = struct('tolMode','relative','useFastShift',true,'useExactRho',true,'earlyStop',true,'maxSeriesOrder',50000);
optsExtD = optsExt; optsExtD.residualContinue = true;
[XextB, mExtB] = solveUnifiedCayleySMDE(pExt, 'block', optsExt);
[XextD, mExtD] = solveUnifiedCayleySMDE(pExt, 'doubling', optsExtD);
u3.extreme = struct('condK', cond(Kext), 'phi', mExtB.phi, 'n', mExtB.truncationOrder, ...
    'blkRfd', computeRFDF(XextB, XextRef), 'blkRes', mExtB.stationaryResidual, ...
    'dblRfd', computeRFDF(XextD, XextRef), 'dblRes', mExtD.stationaryResidual, ...
    'dblCont', mExtD.continueSteps);
fprintf('  extreme 30x20: condK=%.2e phi=%.6f n=%d | blk rfd=%.2e res=%.2e | dbl(rc=%d) rfd=%.2e res=%.2e\n', ...
    u3.extreme.condK, u3.extreme.phi, u3.extreme.n, u3.extreme.blkRfd, u3.extreme.blkRes, ...
    u3.extreme.dblCont, u3.extreme.dblRfd, u3.extreme.dblRes);
u.expU3 = u3;
save(outPath, 'u', '-v7.3');
end % doU123

if doU4

% =========================================================================
% Exp U4: Section 5.6 — 12 Challenging 20x16 Cases (2 campaigns, ode113 check)
% =========================================================================
fprintf('\n=== Exp U4: Section 5.6 Challenging 20x16 Cases (eps=1e-10) ===\n');
u4Cases = buildChallenging12();
u4 = cell(numel(u4Cases), 1);
odeCheckMax = 0;
for ci = 1:numel(u4Cases)
    cs = u4Cases{ci};
    l = 20; m = 16;
    K = kron(eye(m), cs.origProb.A) + kron(cs.origProb.B.', eye(l));
    sminK = min(svd(K)); condK = cond(K);
    if cs.isDiag
        Xref = makeSymEigRef(cs.origProb);
    else
        Xref = makeKronRef(cs.origProb);
    end
    oo = struct('useFastShift',true,'useExactRho',true,'tolMode','relative', ...
        'earlyStop',true,'maxSeriesOrder',50000, ...
        'origA',cs.origProb.A,'origB',cs.origProb.B,'origC',cs.origProb.C);
    ooD = oo; ooD.residualContinue = true;
    [XT, mT] = solveUnifiedCayleySMDE(cs.solveProb, 'term', oo);
    [XB, mB] = solveUnifiedCayleySMDE(cs.solveProb, 'block', oo);
    [XD, mD] = solveUnifiedCayleySMDE(cs.solveProb, 'doubling', ooD);
    % Second independent check for determinism
    [XD2, mD2] = solveUnifiedCayleySMDE(cs.solveProb, 'doubling', ooD);
    detDiff = max(abs(XD(:) - XD2(:)));
    resMax = max([mT.stationaryResidual, mB.stationaryResidual, mD.stationaryResidual]);
    rfdT = computeRFDF(XT, Xref); rfdB = computeRFDF(XB, Xref); rfdD = computeRFDF(XD, Xref);
    odeRfd = NaN;
    if ismember(ci, [5, 8, 9, 12])
        Xode = solveOdeRef(cs.origProb, 'ode113', 1e-12, 1e-14, 20);
        odeRfd = computeRFDF(Xode, Xref);
        odeCheckMax = max(odeCheckMax, odeRfd);
    end
    u4{ci} = struct('family', cs.family, 'param', cs.param, 'sminK', sminK, 'condK', condK, ...
        'n', mT.truncationOrder, 'r', mD.doublingSteps, 'rc', mD.continueSteps, ...
        'rfdT', rfdT, 'rfdB', rfdB, 'rfdD', rfdD, ...
        'resT', mT.stationaryResidual, 'resB', mB.stationaryResidual, 'resD', mD.stationaryResidual, ...
        'resMax', resMax, 'detDiff', detDiff, 'odeRfd', odeRfd);
    fprintf('  %-14s %-12s smin=%.2e cond=%.2e n=%5d r=%2d(rc=%d) | T=%.2e B=%.2e D=%.2e | res=%.2e\n', ...
        cs.family, cs.param, sminK, condK, mT.truncationOrder, mD.doublingSteps, mD.continueSteps, ...
        rfdT, rfdB, rfdD, resMax);
end
fprintf('  ode113 max cross-check RFD_F = %.3e\n', odeCheckMax);
u.expU4 = struct('cases', {u4}, 'odeCheckMax', odeCheckMax);
save(outPath, 'u', '-v7.3');
end % doU4

if doU5
% =========================================================================
% Exp U5: Section 5.7 — Standard Matrix Benchmark Suite (all 6 .mtx files!)
% =========================================================================
fprintf('\n=== Exp U5: Section 5.7 Standard Matrix Benchmark Suite (MATLAB R2026b, mode=%s) ===\n', runMode);
u5Defs = {
    'N1',  'normal',    10,   48,   'bcsstk01', 'minij';
    'N2',  'normal',    60,  138,   'bcsstm22', 'lehmer';
    'N3',  'normal',  1200, 1138,   '1138_bus', 'kms';
    'NN1', 'struct',    66,   48,   'bcsstk02', 'leslie16';
    'NN2', 'struct',   132,   69,   'bcsstk04', 'leslie23';
    'NN3', 'struct',  1224, 1020,   'bcsstk27', 'skew';
    'M1',  'nonnorm',   90,   15,   '',         'kp_90_15';
    'M2',  'nonnorm',  150,  120,   '',         'kp_150_120';
    'M3',  'nonnorm', 1200, 1050,   '',         'kp_1200_1050';
};
optsU5 = struct('useFastShift',true,'useExactRho',true,'tolMode','relative', ...
    'earlyStop',true,'maxSeriesOrder',100000);
optsU5D = optsU5; optsU5D.residualContinue = true;

if (onlyU5Small || onlyU5Large || onlyU5N1) && isfield(u, 'expU5')
    u5Results = u.expU5.results;
    errHist = u.expU5.errHist;
    extraBase = u.expU5.extraBase;
    diagN3 = u.expU5.diagN3;
else
    u5Results = cell(size(u5Defs, 1), 2);
    errHist = struct();
    extraBase = struct();
    diagN3 = struct();
end
horizons = [1, 10; 10, 50];

for di = 1:size(u5Defs, 1)
    tag = u5Defs{di, 1};
    fam = u5Defs{di, 2};
    lDef = u5Defs{di, 3};
    if (onlyU5Small && lDef >= 1200) || (onlyU5Large && lDef < 1200) || (onlyU5N1 && di ~= 1)
        fprintf('  %-3s skipped (preserving existing result)\n', tag);
        continue;
    end
    [A, B, C] = buildStandardPair(tag, mtxDir);
    l = size(A, 1); m = size(B, 1);
    % Compute reference steady-state & propagation once per pair
    if strcmp(fam, 'normal')
        [VA, DA] = eig(A); [VB, DB] = eig(B);
        CtRef = VA' * C * VB; SRef = diag(DA) + diag(DB).';
        isSymPair = true;
    else
        isSymPair = false;
        % Compute reference Xstar via sylvester (verified against eig on small/medium)
        XstarRef = sylvester(A, B, -C);
    end
    eA_cache = eig(A); eB_cache = eig(B);

    for hi = 1:2
        T = horizons(hi, 1); N = horizons(hi, 2);
        t = linspace(0, T, N + 1);
        p = struct('A',A,'B',B,'C',C,'X0',zeros(l,m),'t',t,'seriesTolerance',1e-12);
        if isSymPair
            Xref = zeros(l, m, numel(t));
            for k = 1:numel(t)
                Xref(:,:,k) = VA * (CtRef .* (expm1(SRef * t(k)) ./ SRef)) * VB';
            end
        else
            dt = t(2) - t(1);
            eAd = expm(A * dt); eBd = expm(B * dt);
            Xref = zeros(l, m, numel(t));
            Y0 = -XstarRef;
            for k = 2:numel(t)
                Y0 = eAd * Y0 * eBd;
                Xref(:,:,k) = Y0 + XstarRef;
            end
        end

        % Run term, block, doubling (include shift selection inside timed call;
        % small/medium l<1200: 3 untimed warm-ups + median of 7 measured calls;
        % large l>=1200: 1 untimed warm-up + median of 3 measured calls)
        runTerm = true;
        if l >= 1200
            % Quick check of predicted n before running term on 1200x1138
            [qTmp, phiTmp] = optimalJointCayleyShiftFast(A, B, eA_cache, eB_cache);
            Il = eye(l); Im = eye(m);
            Ltmp = qTmp*Il - A; Rtmp = qTmp*Im - B;
            ChatTmp = (2*qTmp) * ((Ltmp \ C) / Rtmp);
            tauTmp = (1e-12 / 2) * (max(norm(C,'fro'),eps) / max(norm(A,'fro')+norm(B,'fro'),eps));
            nTmp = max(0, ceil(log(tauTmp*(1-phiTmp)/norm(ChatTmp,'fro')) / log(phiTmp) - 1));
            if nTmp > 3000
                runTerm = false;
            end
        end

        oBase = optsU5; oDbl = optsU5D;
        if l < 1200
            if strcmp(tag, 'N1')
                nWarm = 3;
            else
                nWarm = 1;
            end
            nReps = 7;
        else
            nWarm = 1; nReps = 3;
        end

        if runTerm
            [XT, mT, tT, ~, sdT, tsT] = runRepeatedSolver(@() solveUnifiedCayleySMDE(p, 'term', oBase), nWarm, nReps);
            [renT, histT] = computeRENHist(XT, Xref);
            resT = mT.stationaryResidual; nT = mT.truncationOrder;
        else
            renT = NaN; histT = nan(1, N); tT = NaN; sdT = NaN; tsT = []; resT = NaN; nT = nTmp;
        end
        [XB, mB, tB, ~, sdB, tsB] = runRepeatedSolver(@() solveUnifiedCayleySMDE(p, 'block', oBase), nWarm, nReps);
        [renB, histB] = computeRENHist(XB, Xref);
        [XD, mD, tD, ~, sdD, tsD] = runRepeatedSolver(@() solveUnifiedCayleySMDE(p, 'doubling', oDbl), nWarm, nReps);
        [renD, histD] = computeRENHist(XD, Xref);
        [XS, mS, tS, ~, sdS, tsS] = runRepeatedSolver(@() solveSylvesterExpm(p), nWarm, nReps);
        [renS, ~] = computeRENHist(XS, Xref);

        rec = struct('tag', tag, 'fam', fam, 'l', l, 'm', m, 'T', T, 'N', N, ...
            'q', mD.q, 'phi', mD.phi, 'n', mD.truncationOrder, 'r', mD.doublingSteps, 'rc', mD.continueSteps, ...
            'tT', tT, 'sdT', sdT, 'tsT', tsT, 'renT', renT, 'resT', resT, 'nT', nT, ...
            'tB', tB, 'sdB', sdB, 'tsB', tsB, 'renB', renB, 'resB', mB.stationaryResidual, ...
            'tD', tD, 'sdD', sdD, 'tsD', tsD, 'renD', renD, 'resD', mD.stationaryResidual, ...
            'tS', tS, 'sdS', sdS, 'tsS', tsS, 'renS', renS, 'resS', mS.stationaryResidual, ...
            'nWarm', nWarm, 'nReps', nReps, ...
            'statusD', ternary(mD.stationaryResidual <= 1e-11, 'OK', 'TM'), ...
            'statusB', ternary(mB.stationaryResidual <= 1e-11, 'OK', 'TM'), ...
            'statusT', ternary(~isnan(resT) && resT <= 1e-11, 'OK', ternary(isnan(resT), 'SKIP', 'TM')));
        u5Results{di, hi} = rec;
        fprintf('  %-3s (%4dx%-4d) T=%2d q=%.4g phi=%.5f n=%5d r=%2d(rc=%d) [w=%d,rep=%d] | T:%.4f(sd=%.4f)/%.2e | B:%.4f(sd=%.4f)/%.2e | D:%.4f(sd=%.4f)/%.2e(%s) | Syl:%.4f(sd=%.4f)/%.2e\n', ...
            tag, l, m, T, rec.q, rec.phi, rec.n, rec.r, rec.rc, nWarm, nReps, ...
            rec.tT, rec.sdT, rec.renT, rec.tB, rec.sdB, rec.renB, rec.tD, rec.sdD, rec.renD, rec.statusD, rec.tS, rec.sdS, rec.renS);

        % Save error histories for N1, NN1, M1 (Figs. 5.6-5.8)
        if ismember(tag, {'N1', 'NN1', 'M1'})
            key = sprintf('%s_T%d', tag, T);
            hRec = struct('t', t(2:end), 'term', histT, 'block', histB, 'doubling', histD);
            % Also compute matrix-form BDF2, ROS2, ode15s/ode23tb/ode45 for Figs. 5.6-5.8 & Table 5.10
            hBdf = 0.1; if T == 10, hBdf = 0.2; end
            dtOut = T / N;
            nSub = max(1, round(dtOut / hBdf));
            [Xbdf, ~, tBdf] = runRepeatedSolver(@() solveMatrixBDF2(p, nSub), 3, 7);
            [renBdf, histBdf] = computeRENHist(Xbdf, Xref);
            [Xros, ~, tRos] = runRepeatedSolver(@() solveMatrixROS2(p, nSub), 3, 7);
            [renRos, histRos] = computeRENHist(Xros, Xref);
            hRec.bdf = histBdf; hRec.ros = histRos;
            hRec.bdfT = tBdf; hRec.bdfRen = renBdf;
            hRec.rosT = tRos; hRec.rosRen = renRos;
            % ODE solvers with 30-s guard (median of 5 after 2 warm-ups if < 2s)
            [t45, r45, h45, n45] = runRepeatedOde(p, 'ode45', 1e-11, 1e-12, 30, Xref);
            [t15, r15, h15, n15] = runRepeatedOde(p, 'ode15s', 1e-11, 1e-12, 30, Xref);
            [t23, r23, h23, n23] = runRepeatedOde(p, 'ode23tb', 1e-11, 1e-12, 30, Xref);
            hRec.ode45 = h45; hRec.ode45T = t45; hRec.ode45Ren = r45; hRec.ode45Reps = n45;
            hRec.ode15s = h15; hRec.ode15sT = t15; hRec.ode15sRen = r15; hRec.ode15sReps = n15;
            hRec.ode23tb = h23; hRec.ode23tbT = t23; hRec.ode23tbRen = r23; hRec.ode23tbReps = n23;
            errHist.(key) = hRec;
            fprintf('      baselines: BDF2=%.4fs/%.2e ROS2=%.4fs/%.2e ode45=%.4fs/%.2e(r=%d) ode15s=%.4fs/%.2e(r=%d) ode23tb=%.4fs/%.2e(r=%d)\n', ...
                tBdf, renBdf, tRos, renRos, t45, r45, n45, t15, r15, n15, t23, r23, n23);
        end
    end
end

% Additional Table 5.10 baselines on N2 (T=1) and NN2 (T=1)
if ~onlyU5N1 && ~onlyU5Large
extraBase = struct();
for tagCell = {'N2', 'NN2'}
    tag = tagCell{1};
    [A, B, C] = buildStandardPair(tag, mtxDir);
    l = size(A, 1); m = size(B, 1);
    t = linspace(0, 1, 11);
    p = struct('A',A,'B',B,'C',C,'X0',zeros(l,m),'t',t,'seriesTolerance',1e-12);
    if strcmp(tag, 'N2')
        Xref = makeSymEigRef(p);
    else
        [Xref, ~] = solveSylvesterExpm(p);
    end
    [Xbdf, ~, tBdf] = runRepeatedSolver(@() solveMatrixBDF2(p, 1), 3, 7); renBdf = computeRENHist(Xbdf, Xref);
    [Xros, ~, tRos] = runRepeatedSolver(@() solveMatrixROS2(p, 1), 3, 7); renRos = computeRENHist(Xros, Xref);
    [t45, r45, ~, n45] = runRepeatedOde(p, 'ode45', 1e-11, 1e-12, 30, Xref);
    [t15, r15, ~, n15] = runRepeatedOde(p, 'ode15s', 1e-11, 1e-12, 30, Xref);
    [t23, r23, ~, n23] = runRepeatedOde(p, 'ode23tb', 1e-11, 1e-12, 30, Xref);
    extraBase.(tag) = struct('bdfT',tBdf,'bdfRen',renBdf,'rosT',tRos,'rosRen',renRos, ...
        'ode45T',t45,'ode45Ren',r45,'ode45Reps',n45,'ode15sT',t15,'ode15sRen',r15,'ode15sReps',n15, ...
        'ode23tbT',t23,'ode23tbRen',r23,'ode23tbReps',n23);
    fprintf('  Table 5.10 extra %-3s (T=1): BDF2=%.4fs/%.2e ROS2=%.4fs/%.2e ode45=%.4fs/%.2e(r=%d) ode15s=%.4fs/%.2e(r=%d) ode23tb=%.4fs/%.2e(r=%d)\n', ...
        tag, tBdf, renBdf, tRos, renRos, t45, r45, n45, t15, r15, n15, t23, r23, n23);
end
end

if ~onlyU5Small && ~onlyU5Large && ~onlyU5N1
    % Table 5.11 individual-method diagnostics on N3 (1200x1138)
    [AN3, BN3, CN3] = buildStandardPair('N3', mtxDir);
    diagN3 = struct();
    for hi = 1:2
        T = horizons(hi, 1); N = horizons(hi, 2);
        t = linspace(0, T, N + 1);
        pN3 = struct('A',AN3,'B',BN3,'C',CN3,'X0',zeros(1200,1138),'t',t);
        [~, mBdf] = solveMatrixBDF2(pN3, 1);
        [~, mRos] = solveMatrixROS2(pN3, 1);
        [t45, ~] = runOdeWithHist(pN3, 'ode45', 1e-11, 1e-12, 20, []);
        diagN3.(sprintf('T%d', T)) = struct('bdfT', mBdf.t_total, 'rosT', mRos.t_total, 'ode45T', t45);
        fprintf('  N3 diag T=%d: matrix-BDF2=%.4fs matrix-ROS2=%.4fs ode45=%.4fs (NaN=TLE)\n', T, mBdf.t_total, mRos.t_total, t45);
    end
    % Exact Jacobian OOM-PF estimates for N3 (1200x1138)
    nVec = 1200 * 1138;
    denseJacGiB = (nVec^2 * 8) / (1024^3);
    nnzA = nnz(AN3); nnzB = nnz(BN3);
    nnzK = 1138 * nnzA + 1200 * nnzB; % upper bound before diagonal overlap
    sparseJacGiB = (nnzK * 16 + (nVec + 1) * 8) / (1024^3);
    diagN3.nVec = nVec; diagN3.denseJacGiB = denseJacGiB; diagN3.sparseJacGiB = sparseJacGiB;
    fprintf('  N3 OOM estimates: nVec=%d dense=%.0f GiB sparse=%.3f GiB\n', nVec, denseJacGiB, sparseJacGiB);
end

u.expU5 = struct('defs', {u5Defs}, 'results', {u5Results}, 'errHist', errHist, 'extraBase', extraBase, 'diagN3', diagN3);

% Check for T=10 < T=1 inversions on l<1200
fprintf('  Inversion check (T=10 < T=1, l<1200):\n');
invCount = 0;
for di = 1:size(u5Defs, 1)
    if u5Defs{di, 3} >= 1200, continue; end
    r1 = u5Results{di, 1}; r2 = u5Results{di, 2};
    for fn = {'tT','tB','tD','tS'}
        f = fn{1};
        if r2.(f) < r1.(f)
            fprintf('    INV %s %s: T1=%.4f T10=%.4f\n', u5Defs{di,1}, f, r1.(f), r2.(f));
            invCount = invCount + 1;
        end
    end
end
for tc = {'N1','NN1','M1'}
    k1 = errHist.(sprintf('%s_T1', tc{1}));
    k2 = errHist.(sprintf('%s_T10', tc{1}));
    for fn = {'bdfT','rosT','ode45T','ode15sT','ode23tbT'}
        f = fn{1};
        if ~isnan(k1.(f)) && ~isnan(k2.(f)) && k2.(f) < k1.(f)
            fprintf('    INV %s %s: T1=%.4f T10=%.4f\n', tc{1}, f, k1.(f), k2.(f));
            invCount = invCount + 1;
        end
    end
end
fprintf('  Total inversions (l<1200): %d\n', invCount);

outPath = fullfile(resultsDir, 'r3_unified_all.mat');
save(outPath, 'u', '-v7.3');
end % doU5
fprintf('\n=== Saved all unified R2026b results to %s ===\n', outPath);
end

% ======================== HELPER FUNCTIONS ========================

function p = makeLehmerMinijR2(l, m, tol)
r = (1:l).'; c = (1:m).';
E = [sin(r), cos(sqrt(2)*r)] / sqrt(l);
F = [cos(c/2), sin(sqrt(3)*c)] / sqrt(m);
p = struct('A', -gallery('lehmer', l), 'B', -gallery('minij', m), 'C', E*F.', ...
    'X0', zeros(l, m), 't', 0:0.2:2, 'seriesTolerance', tol, ...
    'ebaExpFactors', struct('E', E, 'F', F));
end

function [X, info] = runMethodU(p, mn, opts, optsD)
switch mn
    case 'term'
        [X, m] = solveUnifiedCayleySMDE(p, 'term', opts);
        info = struct('t_total', m.t_total, 'res', m.stationaryResidual, 'q', m.q, 'phi', m.phi, 'n', m.truncationOrder, 'r', 0, 'status', "OK");
    case 'block'
        [X, m] = solveUnifiedCayleySMDE(p, 'block', opts);
        info = struct('t_total', m.t_total, 'res', m.stationaryResidual, 'q', m.q, 'phi', m.phi, 'n', m.truncationOrder, 'r', 0, 'status', "OK");
    case 'doubling'
        [X, m] = solveUnifiedCayleySMDE(p, 'doubling', optsD);
        info = struct('t_total', m.t_total, 'res', m.stationaryResidual, 'q', m.q, 'phi', m.phi, 'n', m.truncationOrder, 'r', m.doublingSteps, 'status', "OK");
    case 'sylvester'
        [X, m] = solveSylvesterExpm(p);
        info = struct('t_total', m.t_total, 'res', m.stationaryResidual, 'q', NaN, 'phi', NaN, 'n', NaN, 'r', NaN, 'status', "OK");
    case 'adi'
        [X, m] = solveAdiExpm(p, struct('numShifts', 8, 'maxIter', 120));
        info = struct('t_total', m.t_total, 'res', m.stationaryResidual, 'q', NaN, 'phi', NaN, 'n', m.iterations, 'r', m.iterations, 'status', "OK");
    case 'ega_exp'
        [X, m] = solveEGAExpGlobal(p);
        info = struct('t_total', m.totalSeconds, 'res', m.maxResidualRelative, 'q', NaN, 'phi', NaN, 'n', m.arnoldiSteps, 'r', m.arnoldiSteps, 'status', m.exitCategory);
    case 'eba_exp'
        [X, m] = solveEBAExp(p);
        info = struct('t_total', m.totalSeconds, 'res', m.stoppingResidual, 'q', NaN, 'phi', NaN, 'n', m.leftBasisDimension, 'r', m.leftBasisDimension, 'status', m.exitCategory);
end
end

function Xref = makeSymEigRef(p)
[VA, DA] = eig(p.A); [VB, DB] = eig(p.B);
da = diag(DA); db = diag(DB);
Ct = VA' * p.C * VB;
S = da + db.';
Xref = zeros(size(p.A,1), size(p.B,1), numel(p.t));
for k = 1:numel(p.t)
    Xref(:,:,k) = VA * (Ct .* (expm1(S * p.t(k)) ./ S)) * VB';
end
end

function Xref = makeKronRef(p)
l = size(p.A,1); m = size(p.B,1); d = l * m;
K = kron(eye(m), p.A) + kron(p.B.', eye(l));
M = [K, p.C(:); zeros(1, d + 1)];
v0 = [p.X0(:); 1];
Xref = zeros(l, m, numel(p.t));
for k = 1:numel(p.t)
    vk = expm(p.t(k) * M) * v0;
    Xref(:,:,k) = reshape(vk(1:d), l, m);
end
end

function val = computeRFDF(Xa, Xref)
val = 0;
for k = 1:size(Xref, 3)
    d = norm(Xa(:,:,k) - Xref(:,:,k), 'fro') / max(norm(Xref(:,:,k), 'fro'), eps);
    if d > val, val = d; end
end
end

function [ren, hist] = computeRENHist(Xa, Xref)
N = size(Xref, 3) - 1;
hist = zeros(1, N);
for k = 1:N
    hist(k) = norm(Xa(:,:,k+1) - Xref(:,:,k+1), 2) / max(norm(Xref(:,:,k+1), 2), eps);
end
ren = max(hist);
end

function p = buildSensCaseU(name)
switch name
    case 'real_normal'
        l = 40; m = 30;
        A = diag(-linspace(0.5, 8, l));
        B = diag(-linspace(0.3, 6, m));
    case 'complex_normal'
        l = 40; m = 30;
        rA = linspace(0.5, 5, l/2).'; iA = linspace(0.2, 3, l/2).';
        rB = linspace(0.3, 4, m/2).'; iB = linspace(0.2, 2, m/2).';
        A = diag(reshape([-rA+1i*iA, -rA-1i*iA].', [], 1));
        B = diag(reshape([-rB+1i*iB, -rB-1i*iB].', [], 1));
    case 'mod_nonnormal'
        l = 20; m = 16; g = 2;
        A = -diag(linspace(0.8, 4, l)) + g * diag(ones(l-1,1), 1);
        B = -diag(linspace(0.6, 3, m)) + 0.8*g * diag(ones(m-1,1), 1);
end
r = (1:l).'; c = (1:m).';
E = [sin(r), cos(sqrt(2)*r)] / sqrt(l);
F = [cos(c/2), sin(sqrt(3)*c)] / sqrt(m);
p = struct('A',A,'B',B,'C',E*F.','X0',zeros(l,m),'t',0:0.2:2,'seriesTolerance',1e-10);
end

function cases = buildChallenging12()
l = 20; m = 16;
r = (1:l).'; c = (1:m).';
E = [sin(r), cos(sqrt(2)*r)] / sqrt(l);
F = [cos(c/2), sin(sqrt(3)*c)] / sqrt(m);
C = E * F.'; t = 0:0.2:2; X0 = zeros(l, m);
Jl = diag(ones(l-1,1), 1); Jm = diag(ones(m-1,1), 1);
cases = {};
for d = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
    A = -diag(linspace(d, 1, l));
    B = -diag(linspace(2*d, 1.2, m));
    op = struct('A',A,'B',B,'C',C,'X0',X0,'t',t,'seriesTolerance',1e-10);
    cases{end+1} = struct('family','Near-singular','param',sprintf('delta=%.0e',d),'isDiag',true,'origProb',op,'solveProb',op); %#ok<AGROW>
end
for g = [2, 3, 3.5]
    A = -diag(linspace(0.8, 4, l)) + g*Jl;
    B = -diag(linspace(0.6, 3, m)) + 0.8*g*Jm;
    op = struct('A',A,'B',B,'C',C,'X0',X0,'t',t,'seriesTolerance',1e-10);
    cases{end+1} = struct('family','Nonnormal','param',sprintf('g=%.1f',g),'isDiag',false,'origProb',op,'solveProb',op); %#ok<AGROW>
end
A = diag([0.1; -linspace(0.2, 1.2, l-1).']);
B = -diag(linspace(0.5, 1.5, m));
op = struct('A',A,'B',B,'C',C,'X0',X0,'t',t,'seriesTolerance',1e-10);
sp = struct('A',A-0.3*eye(l),'B',B+0.3*eye(m),'C',C,'X0',X0,'t',t,'seriesTolerance',1e-10);
cases{end+1} = struct('family','Unstable A','param','mu=0.1','isDiag',true,'origProb',op,'solveProb',sp); %#ok<AGROW>
for g = [0, 0.5, 1]
    A = diag(linspace(0.1, 1.2, l)) + g*Jl;
    B = diag(linspace(0.2, 1.3, m)) + 0.8*g*Jm;
    op = struct('A',A,'B',B,'C',C,'X0',X0,'t',t,'seriesTolerance',1e-10);
    sp = struct('A',-A,'B',-B,'C',-C,'X0',X0,'t',t,'seriesTolerance',1e-10);
    cases{end+1} = struct('family','Unstable K','param',sprintf('g=%.1f',g),'isDiag',g==0,'origProb',op,'solveProb',sp); %#ok<AGROW>
end
end

function [A, B, C] = buildStandardPair(tag, mtxDir)
switch tag
    case 'N1'
        A = -gallery('minij', 10);
        B = -full(readMatrixMarket(fullfile(mtxDir, 'bcsstk01.mtx')));
    case 'N2'
        A = -gallery('lehmer', 60);
        B = -full(readMatrixMarket(fullfile(mtxDir, 'bcsstm22.mtx')));
    case 'N3'
        A = -gallery('kms', 1200, 0.9);
        B = -full(readMatrixMarket(fullfile(mtxDir, '1138_bus.mtx')));
    case 'NN1'
        A = -full(readMatrixMarket(fullfile(mtxDir, 'bcsstk02.mtx')));
        L = [2 5 -29; -3 -15 33; 0 -5 60];
        B = -200*eye(48) + kron(gallery('leslie', 16), L);
    case 'NN2'
        A = -full(readMatrixMarket(fullfile(mtxDir, 'bcsstk04.mtx')));
        L = [2 5 -29; -3 -15 33; 0 -5 60];
        B = -180*eye(69) + kron(gallery('leslie', 23), L);
    case 'NN3'
        A = -full(readMatrixMarket(fullfile(mtxDir, 'bcsstk27.mtx')));
        J = diag(ones(1019, 1), 1);
        B = -eye(1020) + 5*J - 5*J.';
    case 'M1'
        K = [3 8 -19; -1 -5 11; 0 1 2]; Q = [-1 40 -8; 2 -10 5; 2 0 9];
        A = -10*eye(90) + kron(gallery('leslie', 30), K);
        B = -30*eye(15) + kron(gallery('parter', 5), Q);
    case 'M2'
        K = [3 8 -19; -1 -5 11; 0 1 2]; Q = [-1 40 -8; 2 -10 5; 2 0 9];
        A = -10*eye(150) + kron(gallery('leslie', 50), K);
        B = -30*eye(120) + kron(gallery('parter', 40), Q);
    case 'M3'
        K = [3 8 -19; -1 -5 11; 0 1 2]; Q = [-1 40 -8; 2 -10 5; 2 0 9];
        A = -10*eye(1200) + kron(gallery('leslie', 400), K);
        B = -90*eye(1050) + kron(gallery('parter', 350), Q);
end
l = size(A, 1); m = size(B, 1);
[U, ~] = eig(A);
[V, ~] = eig(B');
C = U * eye(l, m) * V';
end

function X = solveOdeRef(p, solverName, relTol, absTol, maxSec)
l = size(p.A, 1); m = size(p.B, 1);
tStart = tic;
rhs = @(t, y) reshape(p.A * reshape(y, l, m) + reshape(y, l, m) * p.B + p.C, [], 1);
opts = odeset('RelTol', relTol, 'AbsTol', absTol, 'OutputFcn', @(t,y,flag) stopAfter(tStart, maxSec, flag));
fn = str2func(solverName);
[~, Y] = fn(rhs, p.t, p.X0(:), opts);
X = zeros(l, m, numel(p.t));
for k = 1:numel(p.t), X(:,:,k) = reshape(Y(k,:).', l, m); end
end

function [el, ren, hist] = runOdeWithHist(p, solverName, relTol, absTol, maxSec, Xref)
l = size(p.A, 1); m = size(p.B, 1);
N = numel(p.t) - 1;
el = NaN; ren = NaN; hist = nan(1, N);
tStart = tic;
evalCnt = 0;
A = p.A; B = p.B; C = p.C;
    function dy = guardedRhs(~, y)
        evalCnt = evalCnt + 1;
        if mod(evalCnt, 64) == 0 && toc(tStart) > maxSec
            error('SMDE:OdeTimeout', 'ODE wall-time exceeded %.1fs', maxSec);
        end
        Xm = reshape(y, l, m);
        dy = reshape(A * Xm + Xm * B + C, [], 1);
    end
try
    opts = odeset('RelTol', relTol, 'AbsTol', absTol, 'OutputFcn', @(t,y,flag) stopAfter(tStart, maxSec, flag));
    fn = str2func(solverName);
    [Tout, Y] = fn(@guardedRhs, p.t, p.X0(:), opts);
    if numel(Tout) == numel(p.t) && abs(Tout(end) - p.t(end)) < 1e-12
        el = toc(tStart);
        if ~isempty(Xref)
            X = zeros(l, m, numel(p.t));
            for k = 1:numel(p.t), X(:,:,k) = reshape(Y(k,:).', l, m); end
            [ren, hist] = computeRENHist(X, Xref);
        end
    end
catch
    el = NaN; ren = NaN; hist = nan(1, N);
end
end

function status = stopAfter(tStart, maxSec, flag)
if strcmp(flag, 'init') || strcmp(flag, 'done')
    status = 0;
else
    status = double(toc(tStart) > maxSec);
end
end

function q = prctileLocal(x, pcts)
xs = sort(x(:));
n = numel(xs);
q = zeros(size(pcts));
for i = 1:numel(pcts)
    pos = 1 + (n - 1) * pcts(i) / 100;
    lo = floor(pos); hi = ceil(pos);
    if lo == hi, q(i) = xs(lo); else, q(i) = xs(lo) + (pos - lo) * (xs(hi) - xs(lo)); end
end
end

function tc = tinv0975(df)
if df == 19, tc = 2.093024054408263;
elseif df == 4, tc = 2.776445105197799;
elseif df == 2, tc = 4.302652729696142;
else, tc = 1.959963984540054;
end
end

function v = ternary(cond, a, b)
if cond, v = a; else, v = b; end
end

function [Xout, metaOut, tMed, tMean, tStd, ts] = runRepeatedSolver(fnHandle, nWarm, nReps)
for w = 1:nWarm
    fnHandle();
end
ts = zeros(nReps, 1);
for k = 1:nReps
    [Xout, metaOut] = fnHandle();
    ts(k) = metaOut.t_total;
end
tMed = median(ts);
tMean = mean(ts);
if nReps > 1
    tStd = std(ts);
else
    tStd = 0;
end
end

function [tMed, ren, hist, nReps] = runRepeatedOde(p, solverName, relTol, absTol, maxSec, Xref)
[tFirst, ren, hist] = runOdeWithHist(p, solverName, relTol, absTol, maxSec, Xref);
if isnan(tFirst) || tFirst >= 2.0
    tMed = tFirst;
    nReps = 1;
    return;
end
% Discard one additional warm-up (2 total) before 5 measured calls
runOdeWithHist(p, solverName, relTol, absTol, maxSec, Xref);
nReps = 5;
ts = zeros(nReps, 1);
for k = 1:nReps
    [tk, ren, hist] = runOdeWithHist(p, solverName, relTol, absTol, maxSec, Xref);
    ts(k) = tk;
end
tMed = median(ts);
end
