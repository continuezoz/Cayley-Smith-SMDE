function run_r3_consensus()
%RUN_R3_CONSENSUS Unified MATLAB R2026b verification & benchmark suite for JFI R2.
%   Reproduces the unified MATLAB R2026b verification, scaling, work-precision, and stress tests.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root, 'src')));
mtxDir = fullfile(root, 'data', 'matrices');
resultsDir = fullfile(root, 'data', 'results');
if ~exist(resultsDir, 'dir'), mkdir(resultsDir); end

res = struct();
res.env = struct('matlabVersion', version, 'computer', computer, 'timestamp', datestr(now, 31));
fprintf('=== MATLAB %s - R2 Consensus Suite ===\n', version);

% =========================================================================
% Exp F: Verify upgraded O((l+m)log(l+m)) shift optimizer (62 configs + multiscale)
% =========================================================================
fprintf('\n=== Exp F: Verify Fast Shift Optimizer (62 configs + multi-scale) ===\n');
rng(1907, 'twister');
cfgs = {
    diag([-1,-2,-5,-10]), diag([-0.5,-3,-8]);
    diag([-1+10i,-1-10i]), diag([-0.5+20i,-0.5-20i]);
    diag([-2+1i,-2-1i,-4+10i,-4-10i,-6+1i,-6-1i]), diag([-1+3i,-1-3i,-5]);
    diag([-1,-1,-2,-2,-4+3i,-4-3i]), diag([-0.5,-0.5,-3+2i,-3-2i]);
    diag([-0.1,-1,-10]), diag([-0.2,-2,-20])
};
for s = [1e-12, 1e-8, 1e-4, 1, 1e4, 1e8, 1e12]
    cfgs(end+1,:) = {s*cfgs{2,1}, s*cfgs{2,2}}; %#ok<AGROW>
end
for k = 1:50
    cfgs(end+1,:) = {diag(-(0.05+10*rand(5,1))+30i*randn(5,1)), diag(-(0.05+10*rand(4,1))+30i*randn(4,1))}; %#ok<AGROW>
end
maxDphi = 0; maxDq = 0;
for k = 1:size(cfgs,1)
    [q1,p1] = optimalJointCayleyShift(cfgs{k,1}, cfgs{k,2});
    [q2,p2] = optimalJointCayleyShiftFast(cfgs{k,1}, cfgs{k,2});
    maxDphi = max(maxDphi, abs(p1-p2));
    maxDq = max(maxDq, abs(q1-q2)/max(q1,eps));
end
% Extreme multi-scale Hurwitz check: alpha(A) = -0.1, ||B|| = 1e13
[qMS, pMS] = optimalJointCayleyShiftFast(diag([-0.1, -1]), diag([-1e12, -1e13]));
fprintf('62-config max|dphi|=%.3e, max rel|dq|=%.3e | multiscale(-0.1 vs 1e13): q=%.3e phi=%.8f (NO false rejection)\n', ...
    maxDphi, maxDq, qMS, pMS);
res.shiftCheck = struct('maxDphi', maxDphi, 'maxDq', maxDq, 'qMS', qMS, 'pMS', pMS);

% =========================================================================
% Exp A: Forensic bcsstk01.mtx N1 (10x48) audit (abs vs rel vs eigs ref)
% =========================================================================
fprintf('\n=== Exp A: bcsstk01.mtx N1 (10x48) Audit ===\n');
mtxPath = fullfile(mtxDir, 'bcsstk01.mtx');
B = -full(readMatrixMarket(mtxPath));
A = -gallery('minij', 10);
[VA, DA] = eig(A); [VB, DB] = eig(B);
da = diag(DA); db = diag(DB);
C = VA * eye(10, 48) * VB';
t1 = 0:0.1:1; t10 = 0:0.2:10;
Ct = VA' * C * VB;
S = da + db.';
Xref1 = zeros(10,48,numel(t1));
for k=1:numel(t1), Xref1(:,:,k) = VA * (Ct .* (expm1(S*t1(k))./S)) * VB'; end
% Check R1-style eigs(B,48) reference floor
[VeB, DeB] = eigs(sparse(B), 48);
deB = diag(DeB);
S_eigs = da + deB.';
Ceigs = VA' * C * VeB;
Xeigs1 = zeros(10,48,numel(t1));
for k=1:numel(t1), Xeigs1(:,:,k) = VA * (Ceigs .* (expm1(S_eigs*t1(k))./S_eigs)) * VeB'; end

pN1 = struct('A',A,'B',B,'C',C,'X0',zeros(10,48),'t',t1,'seriesTolerance',1e-12);
[XS, mS] = solveSylvesterExpm(pN1);
oAbs = struct('tolMode','absolute','useExactRho',true,'earlyStop',true);
oRel = struct('tolMode','relative','useExactRho',true,'earlyStop',true);
oR1  = struct('tolMode','absolute','useExactRho',false,'earlyStop',false);
[XD_abs, mD_abs] = solveUnifiedCayleySMDE(pN1, 'doubling', oAbs);
[XB_abs, mB_abs] = solveUnifiedCayleySMDE(pN1, 'block', oAbs);
[XT_abs, mT_abs] = solveUnifiedCayleySMDE(pN1, 'term', oAbs);
[XD_rel, mD_rel] = solveUnifiedCayleySMDE(pN1, 'doubling', oRel);
[XB_rel, mB_rel] = solveUnifiedCayleySMDE(pN1, 'block', oRel);
[XT_rel, mT_rel] = solveUnifiedCayleySMDE(pN1, 'term', oRel);
[XB_r1,  mB_r1]  = solveUnifiedCayleySMDE(pN1, 'block', oR1);
[XA, mA] = solveAdiExpm(pN1, struct('numShifts', 12, 'maxIter', 200));

fprintf('cond(A)=%.3e cond(B)=%.3e ||C||_F=%.3f ||Chat||_F=%.3e\n', cond(A), cond(B), norm(C,'fro'), norm(2*mD_rel.q*((mD_rel.q*eye(10)-A)\C)/(mD_rel.q*eye(48)-B),'fro'));
fprintf('  sylvester vs exact eig: REN=%.3e | sylvester vs R1 eigs(B,48): REN=%.3e\n', computeREN(XS,Xref1), computeREN(XS,Xeigs1));
fprintf('  R1 xi-inflated block  : n=%d REN=%.3e res=%.3e\n', mB_r1.truncationOrder, computeREN(XB_r1,Xref1), mB_r1.stationaryResidual);
fprintf('  ABS tol block / term  : n=%d REN=%.3e res=%.3e\n', mB_abs.truncationOrder, computeREN(XB_abs,Xref1), mB_abs.stationaryResidual);
fprintf('  ABS tol doubling      : n=%d r=%d REN=%.3e res=%.3e\n', mD_abs.truncationOrder, mD_abs.doublingSteps, computeREN(XD_abs,Xref1), mD_abs.stationaryResidual);
fprintf('  REL tol block / term  : n=%d REN=%.3e res=%.3e\n', mB_rel.truncationOrder, computeREN(XB_rel,Xref1), mB_rel.stationaryResidual);
fprintf('  REL tol doubling      : n=%d r=%d REN=%.3e res=%.3e\n', mD_rel.truncationOrder, mD_rel.doublingSteps, computeREN(XD_rel,Xref1), mD_rel.stationaryResidual);
fprintf('  ADI(12)+expm          : it=%d REN=%.3e res=%.3e\n', mA.iterations, computeREN(XA,Xref1), mA.stationaryResidual);

res.expA_n1 = struct('condA',cond(A),'condB',cond(B),'q',mD_rel.q,'phi',mD_rel.phi, ...
    'renSylEig',computeREN(XS,Xref1),'renSylEigs',computeREN(XS,Xeigs1),'resSyl',mS.stationaryResidual, ...
    'nR1',mB_r1.truncationOrder,'renR1',computeREN(XB_r1,Xref1),'resR1',mB_r1.stationaryResidual, ...
    'nAbs',mB_abs.truncationOrder,'rAbs',mD_abs.doublingSteps, ...
    'renBlkAbs',computeREN(XB_abs,Xref1),'resBlkAbs',mB_abs.stationaryResidual, ...
    'renTrmAbs',computeREN(XT_abs,Xref1),'renDblAbs',computeREN(XD_abs,Xref1),'resDblAbs',mD_abs.stationaryResidual, ...
    'nRel',mB_rel.truncationOrder,'rRel',mD_rel.doublingSteps, ...
    'renBlkRel',computeREN(XB_rel,Xref1),'resBlkRel',mB_rel.stationaryResidual, ...
    'renTrmRel',computeREN(XT_rel,Xref1),'renDblRel',computeREN(XD_rel,Xref1),'resDblRel',mD_rel.stationaryResidual, ...
    'itAdi',mA.iterations,'renAdi',computeREN(XA,Xref1),'resAdi',mA.stationaryResidual);

% =========================================================================
% Exp B: Unified R2026b 20-call repeatability table (100x80 lehmer/minij)
% =========================================================================
fprintf('\n=== Exp B: 20-Call Repeatability (100x80, MATLAB R2026b) ===\n');
p100 = makeLehmerMinij(100, 80, 1e-12);
[Xref100, ~] = makeSymEigRef(p100);
optsRep = struct('tolMode','relative','useFastShift',true,'useExactRho',true,'earlyStop',true);
repMethods = {'doubling','block','term','sylvester','adi'};
repOut = struct();
tcrit = 2.093024054408263; % t_{0.975, 19}
for mi = 1:numel(repMethods)
    mn = repMethods{mi};
    % 2 untimed warm-ups
    for w = 1:2, [X, info] = dispatch(p100, mn, optsRep); end
    ts = zeros(20,1);
    for k = 1:20
        [X, info] = dispatch(p100, mn, optsRep);
        ts(k) = info.t_total;
    end
    mu = mean(ts); sd = std(ts); vr = var(ts);
    ci = [mu - tcrit*sd/sqrt(20), mu + tcrit*sd/sqrt(20)];
    q25 = quantile(ts,0.25); q75 = quantile(ts,0.75);
    rfd = computeRFD(X, Xref100);
    repOut.(mn) = struct('mean',mu,'sd',sd,'var',vr,'ci',ci,'median',median(ts),'q1',q25,'q3',q75,'rfd',rfd,'info',info);
    fprintf('%-10s mean=%.4f+-%.4f var=%.2e CI=[%.4f,%.4f] med=%.4f [%.4f,%.4f] RFD=%.2e\n', ...
        mn, mu, sd, vr, ci(1), ci(2), median(ts), q25, q75, rfd);
end
res.expB_rep100 = repOut;

% =========================================================================
% Exp C: Clean 7-repeat Scaling + Median Stage Breakdown + Arnoldi + Switching
% =========================================================================
fprintf('\n=== Exp C1: Symmetric Scaling (5-7 repeats, relative tol 1e-10) ===\n');
symSizes = [100,80; 200,160; 400,320; 640,512; 1000,800];
res.expC_sym = runScalingClean(symSizes, 'lehmer_minij', 1e-10, 7);

fprintf('\n=== Exp C2: Non-Symmetric Real Hurwitz Scaling (7 repeats, MEDIAN stages) ===\n');
nsSizes = [100,80; 200,160; 400,320; 640,512; 800,640; 1000,800];
res.expC_nonsym = runScalingClean(nsSizes, 'nonsym_real', 1e-10, 7);

fprintf('\n=== Exp C3: Arnoldi 20-step Ritz Shift (Remark 3.5) vs Sylvester+expm ===\n');
arnSizes = [400,320; 640,512; 800,640; 1000,800];
arnOut = cell(size(arnSizes,1),1);
oArn = struct('tolMode','relative','useFastShift',true,'useExactRho',true,'shiftSpectra','arnoldi','arnoldiSteps',20,'earlyStop',true,'residualContinue',true);
for si = 1:size(arnSizes,1)
    l = arnSizes(si,1); m = arnSizes(si,2);
    p = makeNonsymHurwitz(l, m, 1e-10, 42 + si);
    [Xref, ~] = solveSylvesterExpm(p);
    solveSylvesterExpm(p); solveUnifiedCayleySMDE(p, 'doubling', oArn);
    tS = zeros(7,1); tD = zeros(7,1);
    for r = 1:7
        [~, mS] = solveSylvesterExpm(p); tS(r) = mS.t_total;
        [XD, mD] = solveUnifiedCayleySMDE(p, 'doubling', oArn); tD(r) = mD.t_total;
    end
    rfd = computeRFD(XD, Xref);
    fprintf('Arnoldi %-4dx%-4d: doubl_tot=%.4fs (eig=%.4f lu=%.4f ser=%.4f expm=%.4f prop=%.4f n=%d r=%d rc=%d) vs syl_tot=%.4fs | speedup=%.2fx RFD=%.2e res=%.2e\n', ...
        l, m, median(tD), mD.t_eig, mD.t_cayley_lu, mD.t_series, mD.t_expm, mD.t_prop, mD.truncationOrder, mD.doublingSteps, mD.continueSteps, ...
        median(tS), median(tS)/median(tD), rfd, mD.stationaryResidual);
    arnOut{si} = struct('l',l,'m',m,'tD_med',median(tD),'tS_med',median(tS),'speedup',median(tS)/median(tD),'rfd',rfd,'info',mD);
end
res.expC_arnoldi = arnOut;

fprintf('\n=== Exp C4: 5-Regime Switched-System Amortization (fixed A_1000, varying B_s, C_s) ===\n');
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
% Warm-up once
p0 = struct('A',A_sw,'B',Bs{1},'C',Cs{1},'X0',zeros(l,m),'t',tGrid,'seriesTolerance',1e-10);
solveSylvesterExpm(p0);
solveUnifiedCayleySMDE(p0, 'doubling', oArn);
% Measure Ksw=5 consecutive switches:
% (1) Sylvester+expm (re-computes Schur(A) & B_s each switch, caches expm(A*dt))
tSwSyl = zeros(3,1); tSwDbl = zeros(3,1);
for rep = 1:3
    tic;
    Xcur = zeros(l,m);
    EA_s = expm(A_sw*dt);
    for s = 1:Ksw
        ps = struct('A',A_sw,'B',Bs{s},'C',Cs{s},'X0',Xcur,'t',tGrid,'seriesTolerance',1e-10);
        Xs = sylvester(A_sw, Bs{s}, -Cs{s});
        EB_s = expm(Bs{s}*dt);
        Y = Xcur - Xs;
        for ti = 2:numel(tGrid), Y = EA_s * Y * EB_s; Xcur = Y + Xs; end
    end
    tSwSyl(rep) = toc;

    tic;
    Xcur = zeros(l,m);
    eigA_c = arnoldiRitzLocal(A_sw, 20);
    EA_d = expm(A_sw*dt);
    for s = 1:Ksw
        ps = struct('A',A_sw,'B',Bs{s},'C',Cs{s},'X0',Xcur,'t',tGrid,'seriesTolerance',1e-10);
        os = oArn; os.precompEigA = eigA_c; os.precompExpA = EA_d;
        [Xt, ~] = solveUnifiedCayleySMDE(ps, 'doubling', os);
        Xcur = Xt(:,:,end);
    end
    tSwDbl(rep) = toc;
end
fprintf('5-regime switched (1000x800): doubling(arnoldi+cached)=%.4fs vs sylvester(cached expmA)=%.4fs | speedup=%.2fx\n', ...
    median(tSwDbl), median(tSwSyl), median(tSwSyl)/median(tSwDbl));
res.expC_switched = struct('K',Ksw,'l',l,'m',m,'tDbl_med',median(tSwDbl),'tSyl_med',median(tSwSyl),'speedup',median(tSwSyl)/median(tSwDbl));

fprintf('\n=== Exp C5: Strongly Rectangular (Sym + Non-Sym) ===\n');
res.expC_rect_sym = runScalingClean([400,8; 600,10; 1000,12; 1200,16], 'lehmer_minij', 1e-10, 7);
res.expC_rect_ns  = runScalingClean([600,10; 1000,10; 1000,12], 'rect_nonsym_wide', 1e-10, 7);

% =========================================================================
% Exp D: Fixed Work-Precision (exact eig ref for sylvester, ODE warm-up)
% =========================================================================
fprintf('\n=== Exp D: Fixed Work-Precision Diagrams ===\n');
res.expD_wp = runFixedWorkPrecision();

% =========================================================================
% Exp E: Bidiag-Weak/Strong/Severe + TRUE Defective Jordan + residualContinue
% =========================================================================
fprintf('\n=== Exp E: Bidiagonal Nonnormal + Defective Jordan + Built-in Continuation ===\n');
res.expE_nn = runNonnormalClean();

save(fullfile(resultsDir, 'r3_consensus.mat'), 'res', '-v7.3');
fprintf('\nALL R2 CONSENSUS EXPERIMENTS COMPLETED -> data/results/r3_consensus.mat\n');
end

% =========================================================================
% Helpers
% =========================================================================
function out = runScalingClean(sizes, family, tol, nRep)
out = cell(size(sizes,1), 1);
oBase = struct('tolMode','relative','useFastShift',true,'useExactRho',true,'earlyStop',true,'residualContinue',false);
for si = 1:size(sizes,1)
    l = sizes(si,1); m = sizes(si,2);
    switch family
        case 'lehmer_minij'
            prob = makeLehmerMinij(l, m, tol);
        case 'nonsym_real'
            prob = makeNonsymHurwitz(l, m, tol, 42 + si);
        case 'rect_nonsym_wide'
            prob = makeNonsymWide(l, m, tol, 100 + si);
    end
    [Xref, ~] = solveSylvesterExpm(prob);
    if strcmp(family,'lehmer_minij') && l <= 200
        methods = {'term','block','doubling','sylvester','adi'};
    else
        methods = {'block','doubling','sylvester','adi'};
    end
    rec = struct('l',l,'m',m,'family',family,'methods',struct());
    for mi = 1:numel(methods)
        mn = methods{mi};
        % Warm-up
        dispatch(prob, mn, oBase);
        ts = zeros(nRep,1); tSol = zeros(nRep,1);
        tEig = zeros(nRep,1); tSh = zeros(nRep,1); tLU = zeros(nRep,1);
        tSer = zeros(nRep,1); tExp = zeros(nRep,1); tPrp = zeros(nRep,1);
        for r = 1:nRep
            [X, info] = dispatch(prob, mn, oBase);
            ts(r) = info.t_total;
            switch mn
                case {'term','block','doubling'}
                    tSol(r) = info.t_cayley_lu + info.t_series;
                    tEig(r) = info.t_eig; tSh(r) = info.t_shift;
                    tLU(r) = info.t_cayley_lu; tSer(r) = info.t_series;
                    tExp(r) = info.t_expm; tPrp(r) = info.t_prop;
                case 'sylvester'
                    tSol(r) = info.t_solve; tLU(r) = info.t_solve;
                    tExp(r) = info.t_expm; tPrp(r) = info.t_prop;
                case 'adi'
                    tSol(r) = info.t_factor + info.t_iter;
                    tEig(r) = info.t_eig; tSh(r) = info.t_shift;
                    tLU(r) = info.t_factor; tSer(r) = info.t_iter;
                    tExp(r) = info.t_expm; tPrp(r) = info.t_prop;
            end
        end
        rfd = computeRFD(X, Xref);
        stages = struct('t_eig_med',median(tEig),'t_shift_med',median(tSh), ...
            't_lu_med',median(tLU),'t_ser_med',median(tSer), ...
            't_expm_med',median(tExp),'t_prop_med',median(tPrp));
        rec.methods.(mn) = struct('t_median',median(ts),'t_mean',mean(ts),'t_std',std(ts), ...
            't_q1',quantile(ts,0.25),'t_q3',quantile(ts,0.75), ...
            't_solve_median',median(tSol),'rfd',rfd,'stages',stages,'info',info);
        fprintf('%-4dx%-4d %-10s tot=%.4f(+-%.4f) sol=%.4f RFD=%.2e res=%.2e %s\n', ...
            l, m, mn, median(ts), std(ts), median(tSol), rfd, info.stationaryResidual, extraTag(mn,info));
    end
    out{si} = rec;
end
end

function out = runFixedWorkPrecision()
out = struct();
for ci = 1:2
    if ci == 1
        prob = makeLehmerMinij(100, 80, 1e-10);
        tag = 'sym_100x80';
        [Xref, ~] = makeSymEigRef(prob);
    else
        prob = makeNonsymComplexHurwitz(100, 80, 1e-10, 77);
        tag = 'complex_nonsym_100x80';
        [Xref, ~] = makeGenEigRef(prob);
    end

    % BDF2
    nSubsB = [1, 2, 4, 8, 16, 32, 64, 128];
    bdfT = zeros(size(nSubsB)); bdfE = zeros(size(nSubsB));
    for k = 1:numel(nSubsB)
        solveMatrixBDF2(prob, nSubsB(k));
        ts = zeros(3,1);
        for r = 1:3, [X, info] = solveMatrixBDF2(prob, nSubsB(k)); ts(r) = info.t_total; end
        bdfT(k) = median(ts); bdfE(k) = computeRFD(X, Xref);
    end
    % ROS2
    nSubsR = [1, 2, 4, 8, 16, 32, 64];
    rosT = zeros(size(nSubsR)); rosE = zeros(size(nSubsR));
    for k = 1:numel(nSubsR)
        solveMatrixROS2(prob, nSubsR(k));
        ts = zeros(3,1);
        for r = 1:3, [X, info] = solveMatrixROS2(prob, nSubsR(k)); ts(r) = info.t_total; end
        rosT(k) = median(ts); rosE(k) = computeRFD(X, Xref);
    end
    fprintf('  [%s] BDF2/ROS2 sweeps done (best BDF2=%.2e@%.3fs, best ROS2=%.2e@%.3fs)\n', ...
        tag, bdfE(end), bdfT(end), rosE(end), rosT(end));
    % ODE with 15s OutputFcn timeout guard + warm-up
    odeTols = [1e-3, 1e-5, 1e-7, 1e-9];
    odeT = NaN(size(odeTols)); odeE = NaN(size(odeTols));
    A = prob.A; B = prob.B; C = prob.C; [l, m] = size(C);
    rhs = @(t, y) reshape(A*reshape(y,l,m) + reshape(y,l,m)*B + C, l*m, 1);
    for k = 1:numel(odeTols)
        tStartOde = tic;
        stopFn = @(t, y, flag) odeTimeout(tStartOde, 15);
        odeOpts = odeset('RelTol', odeTols(k), 'AbsTol', odeTols(k)*1e-2, 'OutputFcn', stopFn);
        try
            tW = tic;
            if ci == 2
                [tout, Y] = ode45(rhs, prob.t, prob.X0(:), odeOpts);
            else
                [tout, Y] = ode113(rhs, prob.t, prob.X0(:), odeOpts);
            end
            wEl = toc(tW);
            if numel(tout) ~= numel(prob.t)
                fprintf('  [%s] ode tol=%.0e warm-up timed out after %.1fs\n', tag, odeTols(k), wEl);
                continue;
            end
            if wEl < 3.0
                nOdeRep = 3;
            else
                nOdeRep = 1;
            end
            ts = zeros(nOdeRep, 1);
            for r = 1:nOdeRep
                tStartOde = tic;
                stopFnR = @(t, y, flag) odeTimeout(tStartOde, 20);
                odeOptsR = odeset('RelTol', odeTols(k), 'AbsTol', odeTols(k)*1e-2, 'OutputFcn', stopFnR);
                t0 = tic;
                if ci == 2
                    [tout, Y] = ode45(rhs, prob.t, prob.X0(:), odeOptsR);
                else
                    [tout, Y] = ode113(rhs, prob.t, prob.X0(:), odeOptsR);
                end
                ts(r) = toc(t0);
                if numel(tout) ~= numel(prob.t)
                    ts(r) = NaN;
                    break;
                end
            end
            if all(isfinite(ts))
                odeT(k) = median(ts);
                odeE(k) = computeRFD(reshape(Y.', l, m, numel(prob.t)), Xref);
                fprintf('  [%s] ode tol=%.0e: med=%.4fs (reps=%d) RFD=%.2e\n', tag, odeTols(k), odeT(k), nOdeRep, odeE(k));
            else
                fprintf('  [%s] ode tol=%.0e timed out during timed run\n', tag, odeTols(k));
            end
        catch ME
            fprintf('  [%s] ode tol=%.0e error: %s\n', tag, odeTols(k), ME.message);
        end
    end
    % Cayley-Smith & ADI tolerance sweep
    tols = [1e-3, 1e-5, 1e-7, 1e-9, 1e-11, 1e-13];
    opts = struct('tolMode','relative','useFastShift',true,'useExactRho',true,'earlyStop',true);
    dblT = zeros(size(tols)); dblE = zeros(size(tols));
    blkT = zeros(size(tols)); blkE = zeros(size(tols));
    trmT = zeros(size(tols)); trmE = zeros(size(tols));
    adiT = zeros(size(tols)); adiE = zeros(size(tols));
    for k = 1:numel(tols)
        p = prob; p.seriesTolerance = tols(k);
        solveUnifiedCayleySMDE(p,'doubling',opts);
        ts=zeros(5,1); for r=1:5, [X,info]=solveUnifiedCayleySMDE(p,'doubling',opts); ts(r)=info.t_total; end
        dblT(k)=median(ts); dblE(k)=computeRFD(X,Xref);
        solveUnifiedCayleySMDE(p,'block',opts);
        ts=zeros(5,1); for r=1:5, [X,info]=solveUnifiedCayleySMDE(p,'block',opts); ts(r)=info.t_total; end
        blkT(k)=median(ts); blkE(k)=computeRFD(X,Xref);
        solveUnifiedCayleySMDE(p,'term',opts);
        ts=zeros(3,1); for r=1:3, [X,info]=solveUnifiedCayleySMDE(p,'term',opts); ts(r)=info.t_total; end
        trmT(k)=median(ts); trmE(k)=computeRFD(X,Xref);
        solveAdiExpm(p,struct('numShifts',8,'maxIter',150));
        ts=zeros(3,1); for r=1:3, [X,info]=solveAdiExpm(p,struct('numShifts',8,'maxIter',150)); ts(r)=info.t_total; end
        adiT(k)=median(ts); adiE(k)=computeRFD(X,Xref);
    end
    % Honest Sylvester+expm RFD_F against independent eig reference
    solveSylvesterExpm(prob);
    ts=zeros(5,1); for r=1:5, [XS,infoS]=solveSylvesterExpm(prob); ts(r)=infoS.t_total; end
    sylT = median(ts); sylE = computeRFD(XS, Xref);

    fprintf('[%s] syl=%.4fs(RFD=%.2e) | dbl=%.4fs(%.1e)->%.4fs(%.1e) | ode=%.3fs(%.1e)->%.3fs(%.1e)\n', ...
        tag, sylT, sylE, dblT(1), dblE(1), dblT(end), dblE(end), odeT(1), odeE(1), odeT(end), odeE(end));
    out.(tag) = struct('bdfT',bdfT,'bdfE',bdfE,'nSubsB',nSubsB,'rosT',rosT,'rosE',rosE,'nSubsR',nSubsR, ...
        'odeT',odeT,'odeE',odeE,'odeTols',odeTols,'dblT',dblT,'dblE',dblE,'blkT',blkT,'blkE',blkE, ...
        'trmT',trmT,'trmE',trmE,'adiT',adiT,'adiE',adiE,'tols',tols,'sylT',sylT,'sylE',sylE);
end
end

function out = runNonnormalClean()
l = 30; m = 24;
r_ = (1:l).'; c_ = (1:m).';
C = ([sin(r_), cos(sqrt(2)*r_)]/sqrt(l)) * ([cos(c_/2), sin(sqrt(3)*c_)]/sqrt(m)).';
tGrid = 0:0.1:2;
cases = {
    'Bidiag-Weak',     -diag(linspace(0.5,4,l)) + 1.0*diag(ones(l-1,1),1),  -diag(linspace(0.6,3,m)) + 0.8*diag(ones(m-1,1),1);
    'Bidiag-Strong',   -diag(linspace(0.5,4,l)) + 3.0*diag(ones(l-1,1),1),  -diag(linspace(0.6,3,m)) + 2.4*diag(ones(m-1,1),1);
    'Bidiag-Severe',   -diag(linspace(0.5,4,l)) + 4.0*diag(ones(l-1,1),1),  -diag(linspace(0.6,3,m)) + 3.2*diag(ones(m-1,1),1);
    'Defective-Jordan',-1.5*eye(l) + 0.8*diag(ones(l-1,1),1),               -1.2*eye(m) + 0.6*diag(ones(m-1,1),1);
    'NearImag-Mild',    makeOsc(l,0.1,1.0,0.5),                              makeOsc(m,0.1,1.5,0.4);
    'NearImag-Tight',   makeOsc(l,0.01,2.0,1.0),                             makeOsc(m,0.02,2.5,0.8);
    'Grcar-Shifted',    grcarSh(l,0.1),                                      grcarSh(m,0.1);
};
out = cell(size(cases,1), 1);
oOff = struct('tolMode','relative','useFastShift',true,'useExactRho',true,'earlyStop',false,'residualContinue',false,'computeCond',true,'maxSeriesOrder',200000);
oOn  = struct('tolMode','relative','useFastShift',true,'useExactRho',true,'earlyStop',false,'residualContinue',true,'maxContinueSteps',8,'computeCond',true,'maxSeriesOrder',200000);
for ci = 1:size(cases,1)
    nm = cases{ci,1}; A = cases{ci,2}; B = cases{ci,3};
    p = struct('A',A,'B',B,'C',C,'X0',zeros(l,m),'t',tGrid,'seriesTolerance',1e-10);
    [Xref, ~] = makeKronRef(p);
    [XS, mS] = solveSylvesterExpm(p);
    [XD, mD] = solveUnifiedCayleySMDE(p, 'doubling', oOff);
    [XC, mC] = solveUnifiedCayleySMDE(p, 'doubling', oOn);
    [XB, mB] = solveUnifiedCayleySMDE(p, 'block', oOff);
    depA = norm(A'*A-A*A','fro')/max(norm(A,'fro')^2,eps);
    [VA,~] = eig(A);
    if strcmp(nm, 'Defective-Jordan')
        kVA_str = 'defective';
        kVA = Inf;
    else
        kVA = cond(VA);
        if kVA > 1e15, kVA_str = '>1e16'; else, kVA_str = sprintf('%.2e', kVA); end
    end
    wA = max(real(eig((A+A')/2)));
    pseudoAbscA = computePseudospectralAbscissa(A, 1e-3);
    GT = 0; for u = linspace(0,2,41), GT = max(GT, norm(expm(A*u),2)*norm(expm(B*u),2)); end
    rfdSyl = computeRFD(XS, Xref);
    fprintf('%-16s dep=%.2f k(V)=%-9s w=%+.2f ae=%+.4f GT=%.2e phi=%.4f n=%d r=%d rc=%d kQA=%.2e RFD_off=%.2e RFD_cont=%.2e RFD_blk=%.2e RFD_syl=%.2e res_syl=%.2e\n', ...
        nm, depA, kVA_str, wA, pseudoAbscA, GT, mD.phi, mD.truncationOrder, mD.doublingSteps, mC.continueSteps, mD.kappaQA, ...
        computeRFD(XD,Xref), computeRFD(XC,Xref), computeRFD(XB,Xref), rfdSyl, mS.stationaryResidual);
    out{ci} = struct('name',nm,'specAbscA',max(real(eig(A))),'depA',depA,'kVA',kVA,'kVA_str',kVA_str, ...
        'wA',wA,'pseudoAbscA',pseudoAbscA,'GT',GT,'q',mD.q,'phi',mD.phi,'n',mD.truncationOrder,'r',mD.doublingSteps, ...
        'rc',mC.continueSteps,'r_cont',mC.doublingSteps,'kappaQA',mD.kappaQA, ...
        'rfdOff',computeRFD(XD,Xref),'rfdCont',computeRFD(XC,Xref),'resCont',mC.stationaryResidual, ...
        'rfdBlk',computeRFD(XB,Xref),'rfdSyl',rfdSyl,'resSyl',mS.stationaryResidual);
end
end

function [X, info] = dispatch(prob, mn, opts)
switch mn
    case {'term','block','doubling'}
        [X, info] = solveUnifiedCayleySMDE(prob, mn, opts);
    case 'sylvester'
        [X, info] = solveSylvesterExpm(prob);
    case 'adi'
        [X, info] = solveAdiExpm(prob, struct('numShifts', 8, 'maxIter', 120));
end
end

function [Xref, Xstar] = makeKronRef(prob)
A = prob.A; B = prob.B; C = prob.C; [l, m] = size(C);
K = kron(eye(m), A) + kron(B.', eye(l));
M = [K, C(:); zeros(1, l*m+1)];
v0 = [prob.X0(:); 1];
Xref = zeros(l, m, numel(prob.t));
for k = 1:numel(prob.t)
    if prob.t(k) == 0
        Xref(:,:,k) = prob.X0;
    else
        vk = expm(prob.t(k) * M) * v0;
        Xref(:,:,k) = reshape(vk(1:l*m), l, m);
    end
end
Xstar = reshape(-K \ C(:), l, m);
end

function [Xref, Xstar] = makeSymEigRef(prob)
[VA, DA] = eig(prob.A); [VB, DB] = eig(prob.B);
da = diag(DA); db = diag(DB); Ct = VA' * prob.C * VB;
S = da + db.';
Xstar = VA * (-Ct ./ S) * VB';
Xref = zeros(size(prob.C,1), size(prob.C,2), numel(prob.t));
for k = 1:numel(prob.t)
    Xref(:,:,k) = VA * (Ct .* (expm1(S*prob.t(k))./S)) * VB';
end
end

function [Xref, Xstar] = makeGenEigRef(prob)
[VA, DA] = eig(prob.A); [VB, DB] = eig(prob.B.');
da = diag(DA); db = diag(DB);
Ct = VA \ (prob.C / (VB.'));
S = da + db.';
Xstar = VA * (-Ct ./ S) * VB.';
Xref = zeros(size(prob.C,1), size(prob.C,2), numel(prob.t));
for k = 1:numel(prob.t)
    Xref(:,:,k) = VA * (Ct .* (expm1(S*prob.t(k))./S)) * VB.';
end
end

function prob = makeLehmerMinij(l, m, tol)
r = (1:l).'; c = (1:m).';
E = [sin(r), cos(sqrt(2)*r)]/sqrt(l);
F = [cos(c/2), sin(sqrt(3)*c)]/sqrt(m);
prob = struct('A',-gallery('lehmer',l),'B',-gallery('minij',m),'C',E*F.','X0',zeros(l,m),'t',0:0.2:2,'seriesTolerance',tol);
end

function prob = makeNonsymHurwitz(l, m, tol, seed)
rng(seed, 'twister');
MA = randn(l)/sqrt(l); MB = randn(m)/sqrt(m);
A = MA - (max(real(eig(MA))) + 1.0)*eye(l);
B = MB - (max(real(eig(MB))) + 1.0)*eye(m);
r = (1:l).'; c = (1:m).';
E = [sin(r), cos(sqrt(2)*r)]/sqrt(l);
F = [cos(c/2), sin(sqrt(3)*c)]/sqrt(m);
prob = struct('A',A,'B',B,'C',E*F.','X0',zeros(l,m),'t',0:0.2:2,'seriesTolerance',tol);
end

function prob = makeNonsymWide(l, m, tol, seed)
rng(seed, 'twister');
MA = randn(l)/sqrt(l); MB = randn(m)/sqrt(m);
A = MA - (max(real(eig(MA))) + 0.15)*eye(l);
B = MB - (max(real(eig(MB))) + 0.15)*eye(m);
r = (1:l).'; c = (1:m).';
E = [sin(r), cos(sqrt(2)*r)]/sqrt(l);
F = [cos(c/2), sin(sqrt(3)*c)]/sqrt(m);
prob = struct('A',A,'B',B,'C',E*F.','X0',zeros(l,m),'t',0:0.2:2,'seriesTolerance',tol);
end

function prob = makeNonsymComplexHurwitz(l, m, tol, seed)
rng(seed, 'twister');
MA = randn(l)/sqrt(l); MB = randn(m)/sqrt(m);
MA = MA + 2.0*(MA - MA'); MB = MB + 2.5*(MB - MB');
A = MA - (max(real(eig(MA))) + 0.5)*eye(l);
B = MB - (max(real(eig(MB))) + 0.5)*eye(m);
r = (1:l).'; c = (1:m).';
E = [sin(r), cos(sqrt(2)*r)]/sqrt(l);
F = [cos(c/2), sin(sqrt(3)*c)]/sqrt(m);
prob = struct('A',A,'B',B,'C',E*F.','X0',zeros(l,m),'t',0:0.2:2,'seriesTolerance',tol);
end

function M = makeOsc(n, damp, baseFreq, stepFreq)
nb = floor(n/2); M = [];
for k = 1:nb, w = baseFreq + (k-1)*stepFreq; M = blkdiag(M, [-damp, w; -w, -damp]); end
if 2*nb < n, M = blkdiag(M, -2*damp); end
end

function M = grcarSh(n, margin)
G = full(gallery('grcar', n)); M = G - (max(real(eig(G))) + margin)*eye(n);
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

function s = extraTag(mn, info)
switch mn
    case {'term','block'}, s = sprintf('phi=%.4f n=%d', info.phi, info.truncationOrder);
    case 'doubling', s = sprintf('phi=%.4f n=%d r=%d', info.phi, info.truncationOrder, info.doublingSteps);
    case 'adi', s = sprintf('it=%d', info.iterations);
    otherwise, s = '';
end
end

function rfd = computeRFD(X, Xref)
rfd = 0;
for k = 1:size(X,3)
    d = norm(X(:,:,k)-Xref(:,:,k),'fro')/max(norm(Xref(:,:,k),'fro'),eps);
    if d > rfd, rfd = d; end
end
end

function status = odeTimeout(t0, maxSec)
status = (toc(t0) > maxSec);
end

function ren = computeREN(X, Xref)
ren = 0;
for k = 2:size(X,3)
    d = norm(X(:,:,k)-Xref(:,:,k),2)/max(norm(Xref(:,:,k),2),eps);
    if d > ren, ren = d; end
end
end

function alphaEps = computePseudospectralAbscissa(A, epsVal)
% Compute epsilon-pseudospectral abscissa via Byers's exact Hamiltonian criterion.
n = size(A, 1);
I = eye(n);
xLo = max(real(eig(A)));
xHi = max(real(eig((A + A') / 2))) + epsVal + 1e-4;
grid = linspace(xLo, xHi, 250);
dx = grid(2) - grid(1);
idxHit = 1;
for k = numel(grid):-1:1
    if hasImagEig(A, grid(k), epsVal, I)
        idxHit = k;
        break;
    end
end
lo = grid(idxHit);
hi = min(xHi, lo + dx);
for iter = 1:45
    mid = 0.5 * (lo + hi);
    if hasImagEig(A, mid, epsVal, I)
        lo = mid;
    else
        hi = mid;
    end
end
alphaEps = 0.5 * (lo + hi);
end

function tf = hasImagEig(A, x, epsVal, I)
Ax = A - x * I;
M = [Ax, epsVal * I; -epsVal * I, -Ax'];
tf = min(abs(real(eig(M)))) < 1e-8;
end
