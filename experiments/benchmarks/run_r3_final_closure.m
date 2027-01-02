function out = run_r3_final_closure()
%RUN_R3_FINAL_CLOSURE Final R2 closure checks & benchmarks (MATLAB R2026b).
%   1. Smoke test: residualContinue defaults to true for 'doubling' (false
%      for 'term'/'block') on Defective-Jordan.
%   2. Part A (Stiff-NS): 400x320 and 800x640 stiff non-symmetric Hurwitz
%      (alpha=-0.01) comparing doubling, block, sylvester+expm, and ADI(8).
%   3. Part B (5-regime 1000x800 switched system): doubling (cached Arnoldi
%      Ritz + expmA) vs black-box sylvester (cached expmA) vs custom
%      cached-Schur Bartels-Stewart (cached schur(A) + expmA).
%   Saves results strictly to data/results/r3_final_closure.mat (does not overwrite
%   r3_results.mat or r3_consensus.mat).

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root, 'src')));
resultsDir = fullfile(root, 'data', 'results');
if ~exist(resultsDir, 'dir'), mkdir(resultsDir); end

out = struct();
out.env = struct('matlabVersion', version, 'computer', computer, 'timestamp', datestr(now, 31));
fprintf('MATLAB Version: %s\n', version);

% =========================================================================
% 1. Smoke test: default residualContinue = true for 'doubling'
% =========================================================================
fprintf('\n=== 1. Smoke Test: residualContinue default ===\n');
lD = 30; mD = 24;
r_ = (1:lD).'; c_ = (1:mD).';
CD = ([sin(r_), cos(sqrt(2)*r_)]/sqrt(lD)) * ([cos(c_/2), sin(sqrt(3)*c_)]/sqrt(mD)).';
AD = -1.5*eye(lD) + 0.8*diag(ones(lD-1,1),1);
BD = -1.2*eye(mD) + 0.6*diag(ones(mD-1,1),1);
pDef = struct('A', AD, 'B', BD, 'C', CD, 'X0', zeros(lD,mD), 't', 0:0.1:2, 'seriesTolerance', 1e-10);

[~, mDefDefault] = solveUnifiedCayleySMDE(pDef, 'doubling');
[~, mDefOff] = solveUnifiedCayleySMDE(pDef, 'doubling', struct('residualContinue', false));
[~, mBlkDefault] = solveUnifiedCayleySMDE(pDef, 'block');
fprintf('Defective-Jordan default doubling: rc=%d, r_n=%.2e, conv=%d\n', ...
    mDefDefault.continueSteps, mDefDefault.stationaryResidual, mDefDefault.converged);
fprintf('Defective-Jordan explicit off:     rc=%d, r_n=%.2e, conv=%d\n', ...
    mDefOff.continueSteps, mDefOff.stationaryResidual, mDefOff.converged);
fprintf('Defective-Jordan default block:    rc=%d, r_n=%.2e, conv=%d\n', ...
    mBlkDefault.continueSteps, mBlkDefault.stationaryResidual, mBlkDefault.converged);
assert(mDefDefault.continueSteps == 4 && mDefDefault.stationaryResidual < 1e-14, 'Default doubling smoke test failed');
assert(mDefOff.continueSteps == 0 && mDefOff.stationaryResidual > 1e-2, 'Explicit-off smoke test failed');
assert(mBlkDefault.continueSteps == 0, 'Default block should not continue');
out.smokeTest = struct('defaultDoubling', mDefDefault, 'explicitOffDoubling', mDefOff, 'defaultBlock', mBlkDefault);

% =========================================================================
% 2. Part A: Stiff Non-Symmetric Dense Family (alpha = -0.01)
% =========================================================================
fprintf('\n=== 2. Part A: Stiff-NS (alpha=-0.01, median of 7 calls) ===\n');
sizes = [400, 320; 800, 640];
seeds = [143, 144];
nRep = 7;
stiffOut = cell(size(sizes, 1), 1);

oOurs = struct('tolMode', 'relative', 'useFastShift', true, 'useExactRho', true, 'earlyStop', true);
oAdi  = struct('numShifts', 8, 'maxIter', 250);

for si = 1:size(sizes, 1)
    l = sizes(si, 1); m = sizes(si, 2); seed = seeds(si);
    rng(seed, 'twister');
    MA = randn(l)/sqrt(l); A = MA - (max(real(eig(MA))) + 0.01)*eye(l);
    MB = randn(m)/sqrt(m); B = MB - (max(real(eig(MB))) + 0.01)*eye(m);
    r_ = (1:l).'; c_ = (1:m).';
    E = [sin(r_), cos(sqrt(2)*r_)]/sqrt(l);
    F = [cos(c_/2), sin(sqrt(3)*c_)]/sqrt(m);
    prob = struct('A', A, 'B', B, 'C', E*F.', 'X0', zeros(l,m), 't', 0:0.2:2, 'seriesTolerance', 1e-10);

    [Xref, ~] = solveSylvesterExpm(prob);
    rec = struct('l', l, 'm', m, 'seed', seed, 'methods', struct());
    fprintf('--- Stiff-NS %dx%d (seed=%d) ---\n', l, m, seed);

    for meth = {'doubling', 'block', 'sylvester', 'adi'}
        mn = meth{1};
        switch mn
            case {'doubling', 'block'}
                solveUnifiedCayleySMDE(prob, mn, oOurs); % warm-up
            case 'sylvester'
                solveSylvesterExpm(prob);
            case 'adi'
                solveAdiExpm(prob, oAdi);
        end
        ts = zeros(nRep, 1); tSolves = zeros(nRep, 1);
        for rep = 1:nRep
            switch mn
                case {'doubling', 'block'}
                    [X, info] = solveUnifiedCayleySMDE(prob, mn, oOurs);
                    tSolves(rep) = info.t_cayley_lu + info.t_series;
                case 'sylvester'
                    [X, info] = solveSylvesterExpm(prob);
                    tSolves(rep) = info.t_solve;
                case 'adi'
                    [X, info] = solveAdiExpm(prob, oAdi);
                    tSolves(rep) = info.t_factor + info.t_iter;
            end
            ts(rep) = info.t_total;
        end
        rfd = computeRFD(X, Xref);
        entry = struct('t_median', median(ts), 't_std', std(ts), 't_solve_median', median(tSolves), ...
            'rfd', rfd, 'info', info, 'times', ts);
        rec.methods.(mn) = entry;
        if strcmp(mn, 'doubling')
            fprintf('  %-10s tot=%.4fs sol=%.4fs phi=%.4f n=%d r=%d rc=%d res=%.2e RFD=%.2e\n', ...
                mn, entry.t_median, entry.t_solve_median, info.phi, info.truncationOrder, ...
                info.doublingSteps, info.continueSteps, info.stationaryResidual, rfd);
        elseif strcmp(mn, 'block')
            fprintf('  %-10s tot=%.4fs sol=%.4fs phi=%.4f n=%d res=%.2e RFD=%.2e\n', ...
                mn, entry.t_median, entry.t_solve_median, info.phi, info.truncationOrder, ...
                info.stationaryResidual, rfd);
        elseif strcmp(mn, 'sylvester')
            fprintf('  %-10s tot=%.4fs sol=%.4fs res=%.2e RFD=%.2e\n', ...
                mn, entry.t_median, entry.t_solve_median, info.stationaryResidual, rfd);
        else
            fprintf('  %-10s tot=%.4fs sol=%.4fs it=%d conv=%d res=%.2e RFD=%.2e\n', ...
                mn, entry.t_median, entry.t_solve_median, info.iterations, info.converged, ...
                info.stationaryResidual, rfd);
        end
    end
    stiffOut{si} = rec;
end
out.stiffNS = stiffOut;

% =========================================================================
% 3. Part B: 5-Regime Switched System (1000x800, exact rng(99,'twister'))
% =========================================================================
fprintf('\n=== 3. Part B: 5-Regime Switched 1000x800 (with Cached-Schur Bartels-Stewart) ===\n');
l = 1000; m = 800; Ksw = 5;
rng(99, 'twister');
MA = randn(l)/sqrt(l); A_sw = MA - (max(real(eig(MA))) + 1.0)*eye(l);
Bs = cell(Ksw,1); Cs = cell(Ksw,1);
r_ = (1:l).'; c_ = (1:m).';
for s = 1:Ksw
    MB = randn(m)/sqrt(m); Bs{s} = MB - (max(real(eig(MB))) + 1.0)*eye(m);
    Es = [sin(r_ + 0.3*s), cos(sqrt(2)*r_)]/sqrt(l);
    Fs = [cos(c_/2 + 0.2*s), sin(sqrt(3)*c_)]/sqrt(m);
    Cs{s} = Es * Fs.';
end
tGrid = 0:0.2:2; dt = 0.2;
oArn = struct('tolMode','relative','useFastShift',true,'useExactRho',true, ...
    'shiftSpectra','arnoldi','arnoldiSteps',20,'earlyStop',true);

% Probe whether MATLAB sylvester(TA, TB, R) skips Schur vs sylvester(A, B, R)
[UA0, TA0] = schur(A_sw, 'real'); [UB0, TB0] = schur(Bs{1}, 'real');
R0 = -(UA0' * Cs{1} * UB0);
sylvester(A_sw, Bs{1}, -Cs{1}); sylvester(TA0, TB0, R0); % warm-up
tic; sylvester(A_sw, Bs{1}, -Cs{1}); tProbeFull = toc;
tic; sylvester(TA0, TB0, R0); tProbeTri = toc;
fprintf('Sylvester probe (1000x800): full=%.4fs vs real-Schur(TA,TB)=%.4fs (ratio=%.2fx)\n', ...
    tProbeFull, tProbeTri, tProbeFull / tProbeTri);

% Full warm-up for all 3 methods
p0 = struct('A',A_sw,'B',Bs{1},'C',Cs{1},'X0',zeros(l,m),'t',tGrid,'seriesTolerance',1e-10);
solveSylvesterExpm(p0);
solveUnifiedCayleySMDE(p0, 'doubling', oArn);
[UA_w, TA_w] = schur(A_sw, 'real'); [UB_w, TB_w] = schur(Bs{1}, 'real');
Xs_w = UA_w * sylvester(TA_w, TB_w, -(UA_w' * Cs{1} * UB_w)) * UB_w';
clear UA_w TA_w UB_w TB_w Xs_w UA0 TA0 UB0 TB0 R0;

nSwRep = 3;
tSwSyl = zeros(nSwRep, 1);
tSwSchur = zeros(nSwRep, 1);
tSwDbl = zeros(nSwRep, 1);

for rep = 1:nSwRep
    % (1) Black-box MATLAB sylvester (cached expmA, recomputes schur(A) each switch)
    tic;
    Xcur_s = zeros(l,m);
    EA_s = expm(A_sw*dt);
    for s = 1:Ksw
        Xs = sylvester(A_sw, Bs{s}, -Cs{s});
        EB_s = expm(Bs{s}*dt);
        Y = Xcur_s - Xs;
        for ti = 2:numel(tGrid), Y = EA_s * Y * EB_s; Xcur_s = Y + Xs; end
    end
    tSwSyl(rep) = toc;

    % (2) Custom cached-Schur Bartels-Stewart (cached schur(A) + cached expmA)
    tic;
    Xcur_c = zeros(l,m);
    [UA, TA] = schur(A_sw, 'real');
    EA_c = expm(A_sw*dt);
    for s = 1:Ksw
        [UB, TB] = schur(Bs{s}, 'real');
        Ys = sylvester(TA, TB, -(UA' * Cs{s} * UB));
        Xs = UA * Ys * UB';
        EB_c = expm(Bs{s}*dt);
        Y = Xcur_c - Xs;
        for ti = 2:numel(tGrid), Y = EA_c * Y * EB_c; Xcur_c = Y + Xs; end
    end
    tSwSchur(rep) = toc;

    % (3) Unified doubling (cached 20-step Arnoldi eigA + cached expmA)
    tic;
    Xcur_d = zeros(l,m);
    eigA_c = arnoldiRitzLocal(A_sw, 20);
    EA_d = expm(A_sw*dt);
    for s = 1:Ksw
        ps = struct('A',A_sw,'B',Bs{s},'C',Cs{s},'X0',Xcur_d,'t',tGrid,'seriesTolerance',1e-10);
        os = oArn; os.precompEigA = eigA_c; os.precompExpA = EA_d;
        [Xt, ~] = solveUnifiedCayleySMDE(ps, 'doubling', os);
        Xcur_d = Xt(:,:,end);
    end
    tSwDbl(rep) = toc;
end

diffSchurVsSyl = norm(Xcur_c - Xcur_s, 'fro') / max(norm(Xcur_s, 'fro'), eps);
diffDblVsSyl   = norm(Xcur_d - Xcur_s, 'fro') / max(norm(Xcur_s, 'fro'), eps);
fprintf('5-regime switched (1000x800, median of %d):\n', nSwRep);
fprintf('  doubling (cached Arnoldi + expmA):       %.4fs (runs: %s)\n', median(tSwDbl), mat2str(tSwDbl.', 4));
fprintf('  black-box sylvester (cached expmA):      %.4fs (runs: %s)\n', median(tSwSyl), mat2str(tSwSyl.', 4));
fprintf('  cached-Schur Bartels-Stewart (+expmA):   %.4fs (runs: %s)\n', median(tSwSchur), mat2str(tSwSchur.', 4));
fprintf('  Speedups: vs black-box = %.2fx | vs cached-Schur = %.2fx\n', ...
    median(tSwSyl)/median(tSwDbl), median(tSwSchur)/median(tSwDbl));
fprintf('  Final-state rel. Frobenius diff: cached-Schur vs syl = %.2e | doubling vs syl = %.2e\n', ...
    diffSchurVsSyl, diffDblVsSyl);

out.switched5 = struct( ...
    'K', Ksw, 'l', l, 'm', m, ...
    'tProbeFull', tProbeFull, 'tProbeTri', tProbeTri, ...
    'tDbl', tSwDbl, 'tSyl', tSwSyl, 'tSchur', tSwSchur, ...
    'tDbl_med', median(tSwDbl), 'tSyl_med', median(tSwSyl), 'tSchur_med', median(tSwSchur), ...
    'speedupVsSyl', median(tSwSyl)/median(tSwDbl), ...
    'speedupVsSchur', median(tSwSchur)/median(tSwDbl), ...
    'diffSchurVsSyl', diffSchurVsSyl, 'diffDblVsSyl', diffDblVsSyl);

save(fullfile(resultsDir, 'r3_final_closure.mat'), 'out', '-v7.3');
fprintf('\nSAVED to data/results/r3_final_closure.mat\n');
end

function ritz = arnoldiRitzLocal(M, k)
n = size(M,1); k = min(k,n); v = sin((1:n).'); v = v/norm(v);
V = zeros(n,k+1,'like',M); H = zeros(k+1,k,'like',M); V(:,1) = v; eff = k;
for j = 1:k
    w = M*V(:,j);
    for pass = 1:2, h = V(:,1:j)'*w; w = w - V(:,1:j)*h; H(1:j,j) = H(1:j,j)+h; end
    hn = norm(w); H(j+1,j) = hn;
    if hn < 1e-12*norm(M,'fro'), eff=j; break; end
    V(:,j+1) = w/hn;
end
ritz = eig(H(1:eff,1:eff));
end

function rfd = computeRFD(X, Xref)
rfd = 0;
for k = 1:size(X,3)
    d = norm(X(:,:,k)-Xref(:,:,k),'fro')/max(norm(Xref(:,:,k),'fro'),eps);
    if d > rfd, rfd = d; end
end
end
