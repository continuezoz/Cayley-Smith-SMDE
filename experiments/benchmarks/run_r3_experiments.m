function run_r3_experiments()
%RUN_R3_EXPERIMENTS Complete MATLAB R2026b benchmark suite for JFI Round 2.
%   Saves all structured results into data/results/r3_results.mat
%   and exports concise CSV summary tables.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root, 'src')));
resultsDir = fullfile(root, 'data', 'results');
if ~exist(resultsDir, 'dir'), mkdir(resultsDir); end

results = struct();
results.env = struct('matlabVersion', version, 'computer', computer, 'timestamp', datestr(now, 31));
fprintf('MATLAB Version: %s\n', version);

% =========================================================================
% Quick ADI sanity check before full suite
% =========================================================================
fprintf('\n--- ADI Sanity Check ---\n');
pTest = makeLehmerMinij(100, 80, 1e-10);
[XrefT, ~] = solveSylvesterExpm(pTest);
[XadiT, mAdiT] = solveAdiExpm(pTest, struct('numShifts', 8, 'maxIter', 100));
fprintf('ADI(8) on 100x80 lehmer/minij: it=%d, res=%.2e, RFD=%.2e, t=%.4fs\n', ...
    mAdiT.iterations, mAdiT.stationaryResidual, computeRFD(XadiT, XrefT), mAdiT.t_total);

% =========================================================================
% Exp 1a: Lehmer/Minij (Real Symmetric) Scaling + Stage Breakdown
% =========================================================================
fprintf('\n=== Exp 1a: Real Symmetric (Lehmer/Minij) Scaling ===\n');
symSizes = [100, 80; 200, 160; 400, 320; 640, 512; 1000, 800];
results.exp1a = runScalingFamily(symSizes, 'lehmer_minij', 1e-10);

% =========================================================================
% Exp 1b: Generic Non-Symmetric Real Hurwitz Scaling + Stage Breakdown
% =========================================================================
fprintf('\n=== Exp 1b: Generic Non-Symmetric Real Hurwitz Scaling ===\n');
nsSizes = [100, 80; 200, 160; 400, 320; 640, 512; 800, 640; 1000, 800];
results.exp1b = runScalingFamily(nsSizes, 'nonsym_real', 1e-10);

% =========================================================================
% Exp 1c: Strongly Rectangular Dense (l >> m) -- Block vs Doubling
% =========================================================================
fprintf('\n=== Exp 1c: Strongly Rectangular Dense (l >> m) ===\n');
rectSizes = [400, 8; 600, 10; 1000, 12; 1200, 16];
results.exp1c = runScalingFamily(rectSizes, 'lehmer_minij', 1e-10);

% =========================================================================
% Exp 1d: Comparison with Krylov EGA-exp & EBA-exp on 100x80 & 200x160
% =========================================================================
fprintf('\n=== Exp 1d: Specialized Krylov Baselines (EGA-exp, EBA-exp) ===\n');
results.exp1d = runKrylovComparison();

% =========================================================================
% Exp 2: Work-Precision Diagrams (Normal & Non-Symmetric Complex)
% =========================================================================
fprintf('\n=== Exp 2: Work-Precision Diagrams ===\n');
results.exp2 = runWorkPrecision();

% =========================================================================
% Exp 3: Nonnormality, Near-Imaginary-Axis, Large-Imag q*, Rounding Errors
% =========================================================================
fprintf('\n=== Exp 3: Nonnormality, Complex q*, & Rounding Sensitivity ===\n');
results.exp3 = runNonnormalAndRounding();

% =========================================================================
% Exp 4: Section 5.7 10x48 minij/BCSSTK01 Reference Floor Audit
% =========================================================================
fprintf('\n=== Exp 4: 10x48 minij/BCSSTK01 Reference Floor Audit ===\n');
results.exp4 = runBenchmarkAudit(root);

% =========================================================================
% Exp 5: NASA-TP-2484 Six-Mode Flexible Antenna (Two-Switch Sequence)
% =========================================================================
fprintf('\n=== Exp 5: Six-Mode Flexible Antenna (Two-Switch) ===\n');
results.exp5 = runAntennaMultiSwitch();

save(fullfile(resultsDir, 'r3_results.mat'), 'results', '-v7.3');
fprintf('\nALL R2 EXPERIMENTS COMPLETED AND SAVED to data/results/r3_results.mat\n');
end

% =========================================================================
% Helper: Scaling family runner with warm-up & repeated timings
% =========================================================================
function out = runScalingFamily(sizes, family, tol)
nSizes = size(sizes, 1);
out = cell(nSizes, 1);
opts = struct('useFastShift', true, 'useExactRho', true, 'earlyStop', true, 'exactBinary', false);

for si = 1:nSizes
    l = sizes(si, 1); m = sizes(si, 2);
    if strcmp(family, 'lehmer_minij')
        prob = makeLehmerMinij(l, m, tol);
    else
        prob = makeNonsymHurwitz(l, m, tol, 42 + si);
    end
    prob.t = 0:0.2:2;

    % Reference: Sylvester+expm (verified against eig formula for smaller symmetric)
    [Xref, ~, XstarRef] = solveSylvesterExpm(prob);
    eigCheck = NaN;
    if strcmp(family, 'lehmer_minij') && l <= 640
        [VA, DA] = eig(prob.A); [VB, DB] = eig(prob.B);
        Ct = VA' * prob.C * VB;
        XstarEig = VA * (-Ct ./ (diag(DA) + diag(DB).')) * VB';
        eigCheck = norm(XstarEig - XstarRef, 'fro') / max(norm(XstarEig, 'fro'), eps);
    end

    if l <= 200 && strcmp(family, 'lehmer_minij')
        methods = {'term', 'block', 'doubling', 'sylvester', 'adi', 'bdf2', 'ros2'};
    elseif l <= 400
        methods = {'block', 'doubling', 'sylvester', 'adi', 'bdf2', 'ros2'};
    else
        methods = {'block', 'doubling', 'sylvester', 'adi', 'bdf2'};
    end

    % Extra mode: fast-shift doubling without full eig? No, test exact eig+fastShift + block + doubling
    rec = struct('l', l, 'm', m, 'family', family, 'eigCheck', eigCheck, 'methods', struct());

    % One untimed warm-up per method on first size
    nRep = 5;
    if l >= 800, nRep = 3; end

    for mi = 1:numel(methods)
        meth = methods{mi};
        % Warm-up call
        [X, info] = dispatchMethod(prob, meth, opts);
        ts = zeros(nRep, 1);
        tSolves = zeros(nRep, 1);
        for r = 1:nRep
            [X, info] = dispatchMethod(prob, meth, opts);
            ts(r) = info.t_total;
            switch meth
                case {'term','block','doubling'}
                    tSolves(r) = info.t_cayley_lu + info.t_series;
                case 'sylvester'
                    tSolves(r) = info.t_solve;
                case 'adi'
                    tSolves(r) = info.t_factor + info.t_iter;
                otherwise
                    tSolves(r) = info.t_schur + info.t_step;
            end
        end
        rfd = computeRFD(X, Xref);
        entry = struct( ...
            't_mean', mean(ts), 't_std', std(ts), 't_median', median(ts), ...
            't_q1', quantile(ts, 0.25), 't_q3', quantile(ts, 0.75), ...
            't_solve_median', median(tSolves), ...
            'rfd', rfd, 'info', info, 'times', ts);
        rec.methods.(meth) = entry;

        statStr = 'OK';
        if isfield(info, 'stationaryResidual')
            resVal = info.stationaryResidual;
        else
            resVal = NaN;
        end
        fprintf('%-4dx%-4d %-10s med=%.4fs (mean=%.4f+-%.4f) solve=%.4fs RFD=%.2e res=%.2e %s\n', ...
            l, m, meth, entry.t_median, entry.t_mean, entry.t_std, entry.t_solve_median, ...
            rfd, resVal, extraTag(meth, info));
    end
    out{si} = rec;
end
end

function s = extraTag(meth, info)
switch meth
    case {'term','block'}
        s = sprintf('phi=%.5f n=%d', info.phi, info.truncationOrder);
    case 'doubling'
        s = sprintf('phi=%.5f n=%d r=%d', info.phi, info.truncationOrder, info.doublingSteps);
    case 'adi'
        s = sprintf('it=%d nS=%d', info.iterations, info.numShifts);
    case {'bdf2','ros2'}
        s = sprintf('steps=%d', info.nSteps);
    otherwise
        s = '';
end
end

function [X, info] = dispatchMethod(prob, meth, opts)
switch meth
    case 'term'
        [X, info] = solveUnifiedCayleySMDE(prob, 'term', opts);
    case 'block'
        [X, info] = solveUnifiedCayleySMDE(prob, 'block', opts);
    case 'doubling'
        [X, info] = solveUnifiedCayleySMDE(prob, 'doubling', opts);
    case 'sylvester'
        [X, info] = solveSylvesterExpm(prob);
    case 'adi'
        [X, info] = solveAdiExpm(prob, struct('numShifts', 8, 'maxIter', 120));
    case 'bdf2'
        [X, info] = solveMatrixBDF2(prob, 1);
    case 'ros2'
        [X, info] = solveMatrixROS2(prob, 1);
end
end

% =========================================================================
% Exp 1d: Krylov baselines (EGA-exp, EBA-exp) on same R2026b environment
% =========================================================================
function out = runKrylovComparison()
sizes = [100, 80; 200, 160];
out = cell(size(sizes, 1), 1);
opts = struct('useFastShift', true, 'useExactRho', true, 'earlyStop', true);
for si = 1:size(sizes, 1)
    l = sizes(si, 1); m = sizes(si, 2);
    prob = makeLehmerMinij(l, m, 1e-10);
    prob.t = 0:0.2:2;
    prob.relTol = 1e-11; prob.absTol = 1e-12;
    r = (1:l).'; c = (1:m).';
    E = [sin(r), cos(sqrt(2)*r)] / sqrt(l);
    F = [cos(c/2), sin(sqrt(3)*c)] / sqrt(m);
    prob.ebaExpFactors = struct('E', E, 'F', F);
    prob.ebaExpOptions = struct('materializeOutput', true);
    prob.baCsmFactors = struct('E', E, 'F', F);
    prob.forcingRank = 2;

    [Xref, ~] = solveSylvesterExpm(prob);
    nRep = 3;
    rec = struct('l', l, 'm', m);

    for meth = {'doubling', 'block', 'sylvester', 'ega_exp', 'eba_exp'}
        mn = meth{1};
        try
            % Warm-up
            [X, info] = runOneKrylovOrOurs(prob, mn, opts);
            ts = zeros(nRep, 1);
            for rep = 1:nRep
                tic;
                [X, info] = runOneKrylovOrOurs(prob, mn, opts);
                ts(rep) = toc;
            end
            rfd = computeRFD(X, Xref);
            rec.(mn) = struct('t_median', median(ts), 't_mean', mean(ts), 't_std', std(ts), 'rfd', rfd, 'ok', true);
            fprintf('%-4dx%-4d %-10s med=%.4fs (mean=%.4f+-%.4f) RFD=%.2e\n', ...
                l, m, mn, median(ts), mean(ts), std(ts), rfd);
        catch ME
            rec.(mn) = struct('ok', false, 'err', ME.message);
            fprintf('%-4dx%-4d %-10s FAILED: %s (line %d in %s)\n', l, m, mn, ME.message, ME.stack(1).line, ME.stack(1).name);
        end
    end
    out{si} = rec;
end
end

function [X, info] = runOneKrylovOrOurs(prob, mn, opts)
switch mn
    case {'doubling', 'block'}
        [X, info] = solveUnifiedCayleySMDE(prob, mn, opts);
    case 'sylvester'
        [X, info] = solveSylvesterExpm(prob);
    case 'ega_exp'
        [X, info] = solveEGAExpGlobal(prob);
    case 'eba_exp'
        [X, info] = solveEBAExp(prob);
end
end

% =========================================================================
% Exp 2: Work-Precision Diagrams
% =========================================================================
function out = runWorkPrecision()
out = struct();
for ci = 1:2
    if ci == 1
        prob = makeLehmerMinij(100, 80, 1e-10);
        tag = 'sym_100x80';
    else
        prob = makeNonsymComplexHurwitz(100, 80, 1e-10, 77);
        tag = 'complex_nonsym_100x80';
    end
    prob.t = 0:0.2:2;
    [Xref, mRef] = solveSylvesterExpm(prob);

    % 1. Matrix-BDF2 sweep
    nSubsB = [1, 2, 4, 8, 16, 32, 64, 128];
    bdfT = zeros(size(nSubsB)); bdfE = zeros(size(nSubsB));
    for k = 1:numel(nSubsB)
        solveMatrixBDF2(prob, nSubsB(k)); % warmup
        ts = zeros(3,1);
        for r = 1:3
            [X, info] = solveMatrixBDF2(prob, nSubsB(k));
            ts(r) = info.t_total;
        end
        bdfT(k) = median(ts); bdfE(k) = computeRFD(X, Xref);
    end

    % 2. Matrix-ROS2 sweep
    nSubsR = [1, 2, 4, 8, 16, 32, 64];
    rosT = zeros(size(nSubsR)); rosE = zeros(size(nSubsR));
    for k = 1:numel(nSubsR)
        solveMatrixROS2(prob, nSubsR(k)); % warmup
        ts = zeros(3,1);
        for r = 1:3
            [X, info] = solveMatrixROS2(prob, nSubsR(k));
            ts(r) = info.t_total;
        end
        rosT(k) = median(ts); rosE(k) = computeRFD(X, Xref);
    end

    % 3. ode45/ode113 (matrix-free RHS wrapped on vector) with 25s wall cap
    odeTols = [1e-3, 1e-5, 1e-7, 1e-9];
    odeT = NaN(size(odeTols)); odeE = NaN(size(odeTols));
    for k = 1:numel(odeTols)
        A = prob.A; B = prob.B; C = prob.C;
        [l, m] = size(C);
        tStartOde = tic;
        stopFn = @(t, y, flag) odeTimeout(tStartOde, 25);
        odeOpts = odeset('RelTol', odeTols(k), 'AbsTol', odeTols(k)*1e-2, 'OutputFcn', stopFn);
        rhs = @(t, y) reshape(A * reshape(y, l, m) + reshape(y, l, m) * B + C, l*m, 1);
        try
            t0 = tic;
            if ci == 2
                [tout, Y] = ode45(rhs, prob.t, prob.X0(:), odeOpts);
            else
                [tout, Y] = ode113(rhs, prob.t, prob.X0(:), odeOpts);
            end
            el = toc(t0);
            if numel(tout) == numel(prob.t)
                odeT(k) = el;
                Xode = reshape(Y.', l, m, numel(prob.t));
                odeE(k) = computeRFD(Xode, Xref);
            else
                fprintf('  [%s] ode tol=%.0e timed out after %.1fs\n', tag, odeTols(k), el);
            end
        catch
        end
    end

    % 4. Unified Cayley-Smith (Doubling, Block, Term) tolerance sweep
    tols = [1e-3, 1e-5, 1e-7, 1e-9, 1e-11, 1e-13];
    dblT = zeros(size(tols)); dblE = zeros(size(tols));
    blkT = zeros(size(tols)); blkE = zeros(size(tols));
    trmT = zeros(size(tols)); trmE = zeros(size(tols));
    adiT = zeros(size(tols)); adiE = zeros(size(tols));
    opts = struct('useFastShift', true, 'useExactRho', true, 'earlyStop', true);
    for k = 1:numel(tols)
        p = prob; p.seriesTolerance = tols(k);
        % Doubling
        solveUnifiedCayleySMDE(p, 'doubling', opts);
        ts = zeros(5,1);
        for r = 1:5, [X, info] = solveUnifiedCayleySMDE(p, 'doubling', opts); ts(r) = info.t_total; end
        dblT(k) = median(ts); dblE(k) = computeRFD(X, Xref);
        % Block
        solveUnifiedCayleySMDE(p, 'block', opts);
        ts = zeros(5,1);
        for r = 1:5, [X, info] = solveUnifiedCayleySMDE(p, 'block', opts); ts(r) = info.t_total; end
        blkT(k) = median(ts); blkE(k) = computeRFD(X, Xref);
        % Term
        solveUnifiedCayleySMDE(p, 'term', opts);
        ts = zeros(3,1);
        for r = 1:3, [X, info] = solveUnifiedCayleySMDE(p, 'term', opts); ts(r) = info.t_total; end
        trmT(k) = median(ts); trmE(k) = computeRFD(X, Xref);
        % ADI
        solveAdiExpm(p, struct('numShifts', 8, 'maxIter', 150));
        ts = zeros(3,1);
        for r = 1:3, [X, info] = solveAdiExpm(p, struct('numShifts', 8, 'maxIter', 150)); ts(r) = info.t_total; end
        adiT(k) = median(ts); adiE(k) = computeRFD(X, Xref);
    end

    % 5. Sylvester+expm point
    ts = zeros(5,1);
    for r = 1:5, [~, infoS] = solveSylvesterExpm(prob); ts(r) = infoS.t_total; end
    sylT = median(ts); sylRes = infoS.stationaryResidual;

    fprintf('[%s] syl=%.4fs(res=%.1e) | dbl=%.4fs(%.1e)->%.4fs(%.1e) | bdf2=%.4fs(%.1e)->%.4fs(%.1e) | ros2=%.4fs(%.1e)->%.4fs(%.1e) | ode=%.3fs(%.1e)->%.3fs(%.1e) | adi=%.4fs(%.1e)->%.4fs(%.1e)\n', ...
        tag, sylT, sylRes, dblT(1), dblE(1), dblT(end), dblE(end), ...
        bdfT(1), bdfE(1), bdfT(end), bdfE(end), rosT(1), rosE(1), rosT(end), rosE(end), ...
        odeT(1), odeE(1), odeT(end), odeE(end), adiT(1), adiE(1), adiT(end), adiE(end));

    out.(tag) = struct( ...
        'bdfT', bdfT, 'bdfE', bdfE, 'nSubsB', nSubsB, ...
        'rosT', rosT, 'rosE', rosE, 'nSubsR', nSubsR, ...
        'odeT', odeT, 'odeE', odeE, 'odeTols', odeTols, ...
        'dblT', dblT, 'dblE', dblE, 'blkT', blkT, 'blkE', blkE, ...
        'trmT', trmT, 'trmE', trmE, 'adiT', adiT, 'adiE', adiE, ...
        'tols', tols, 'sylT', sylT, 'sylRes', sylRes);
end
end

% =========================================================================
% Exp 3: True Nonnormality, Near-Imag-Axis, Complex Large-Imag, Rounding
% =========================================================================
function out = runNonnormalAndRounding()
out = struct();

% 3a. Strong nonnormality & near-imaginary-axis suite (NO large -200I shifts!)
l = 30; m = 24;
r = (1:l).'; c = (1:m).';
E = [sin(r), cos(sqrt(2)*r)] / sqrt(l);
F = [cos(c/2), sin(sqrt(3)*c)] / sqrt(m);
C = E * F.';
tGrid = 0:0.1:2;

cases = {
    'Jordan-Weak',    -diag(linspace(0.5, 4, l)) + 1.0*diag(ones(l-1,1),1),  -diag(linspace(0.6, 3, m)) + 0.8*diag(ones(m-1,1),1);
    'Jordan-Strong',  -diag(linspace(0.5, 4, l)) + 3.0*diag(ones(l-1,1),1),  -diag(linspace(0.6, 3, m)) + 2.4*diag(ones(m-1,1),1);
    'Jordan-Severe',  -diag(linspace(0.5, 4, l)) + 4.0*diag(ones(l-1,1),1),  -diag(linspace(0.6, 3, m)) + 3.2*diag(ones(m-1,1),1);
    'NearImag-Mild',  makeOscillatoryBlock(l, 0.1, 1.0, 0.5),                makeOscillatoryBlock(m, 0.1, 1.5, 0.4);
    'NearImag-Tight', makeOscillatoryBlock(l, 0.01, 2.0, 1.0),               makeOscillatoryBlock(m, 0.02, 2.5, 0.8);
    'Grcar-Shifted',  grcarShifted(l, 0.1),                                  grcarShifted(m, 0.1);
};

nnTable = cell(size(cases, 1), 1);
opts = struct('useFastShift', true, 'useExactRho', true, 'earlyStop', false, 'computeCond', true, 'maxSeriesOrder', 200000);
for ci = 1:size(cases, 1)
    name = cases{ci, 1}; A = cases{ci, 2}; B = cases{ci, 3};
    prob = struct('A', A, 'B', B, 'C', C, 'X0', zeros(l,m), 't', tGrid, 'seriesTolerance', 1e-10);
    [Xref, ~] = solveSylvesterExpm(prob);
    [XD, mD] = solveUnifiedCayleySMDE(prob, 'doubling', opts);
    [XB, mB] = solveUnifiedCayleySMDE(prob, 'block', opts);

    % Nonnormality metrics
    depA = norm(A'*A - A*A', 'fro') / max(norm(A, 'fro')^2, eps);
    [VA, ~] = eig(A);
    kVA = cond(VA);
    numAbscA = max(real(eig((A + A') / 2)));
    % Transient growth factor G_T = max_{u in [0,T]} ||e^{Au}||_2 ||e^{Bu}||_2
    GT = 0;
    for u = linspace(0, tGrid(end), 41)
        g = norm(expm(A*u), 2) * norm(expm(B*u), 2);
        if g > GT, GT = g; end
    end
    specAbscA = max(real(eig(A)));
    specAbscB = max(real(eig(B)));
    rfdD = computeRFD(XD, Xref);
    rfdB = computeRFD(XB, Xref);

    fprintf('%-15s a(A)=%+.3f dep=%.2f k(V)=%.2e w(A)=%+.2f GT=%.2e phi=%.5f n=%d r=%d k(qI-A)=%.2e RFD_D=%.2e RFD_B=%.2e\n', ...
        name, specAbscA, depA, kVA, numAbscA, GT, mD.phi, mD.truncationOrder, mD.doublingSteps, mD.kappaQA, rfdD, rfdB);
    nnTable{ci} = struct('name', name, 'specAbscA', specAbscA, 'specAbscB', specAbscB, ...
        'depA', depA, 'kVA', kVA, 'numAbscA', numAbscA, 'GT', GT, ...
        'q', mD.q, 'phi', mD.phi, 'n', mD.truncationOrder, 'r', mD.doublingSteps, ...
        'kappaQA', mD.kappaQA, 'kappaQB', mD.kappaQB, 'rfdD', rfdD, 'rfdB', rfdB, ...
        'resD', mD.stationaryResidual, 'resB', mB.stationaryResidual);
end
out.nonnormalTable = nnTable;

% 3b. Rounding-error & shift conditioning sweep across q / q* in [1e-4, 1e4]
ratios = logspace(-4, 4, 25);
for kind = 1:2
    if kind == 1
        prob = makeLehmerMinij(40, 32, 1e-10);
        tag = 'round_normal';
    else
        A = -diag(linspace(0.5, 4, 30)) + 3.0*diag(ones(29,1),1);
        B = -diag(linspace(0.6, 3, 24)) + 2.4*diag(ones(23,1),1);
        r = (1:30).'; c = (1:24).';
        C = ([sin(r), cos(sqrt(2)*r)]/sqrt(30)) * ([cos(c/2), sin(sqrt(3)*c)]/sqrt(24)).';
        prob = struct('A', A, 'B', B, 'C', C, 'X0', zeros(30,24), 't', 0:0.2:2, 'seriesTolerance', 1e-10);
        tag = 'round_nonnormal';
    end
    [qStar, ~] = optimalJointCayleyShiftFast(prob.A, prob.B);
    [Xref, ~] = solveSylvesterExpm(prob);
    kQA = zeros(size(ratios));
    rfdOff = zeros(size(ratios)); resOff = zeros(size(ratios));
    rfdCont = zeros(size(ratios)); resCont = zeros(size(ratios));
    rOff = zeros(size(ratios)); rCont = zeros(size(ratios));
    phiArr = zeros(size(ratios)); nArr = zeros(size(ratios));
    for k = 1:numel(ratios)
        qk = qStar * ratios(k);
        okOff = struct('cayleyShift', qk, 'useExactRho', true, 'tolMode', 'relative', ...
            'earlyStop', false, 'residualContinue', false, 'computeCond', true, 'maxSeriesOrder', 1e8);
        okCont = struct('cayleyShift', qk, 'useExactRho', true, 'tolMode', 'relative', ...
            'earlyStop', false, 'residualContinue', true, 'maxContinueSteps', 8, ...
            'computeCond', true, 'maxSeriesOrder', 1e8);
        try
            [XOff, infoOff] = solveUnifiedCayleySMDE(prob, 'doubling', okOff);
            [XCont, infoCont] = solveUnifiedCayleySMDE(prob, 'doubling', okCont);
            kQA(k) = infoOff.kappaQA;
            rfdOff(k) = computeRFD(XOff, Xref);
            resOff(k) = infoOff.stationaryResidual;
            rfdCont(k) = computeRFD(XCont, Xref);
            resCont(k) = infoCont.stationaryResidual;
            rOff(k) = infoOff.doublingSteps;
            rCont(k) = infoCont.doublingSteps;
            phiArr(k) = infoOff.phi;
            nArr(k) = infoOff.truncationOrder;
        catch
            kQA(k) = NaN; rfdOff(k) = NaN; resOff(k) = NaN;
            rfdCont(k) = NaN; resCont(k) = NaN; rOff(k) = NaN; rCont(k) = NaN;
            phiArr(k) = NaN; nArr(k) = NaN;
        end
    end
    out.(tag) = struct('ratios', ratios, 'qStar', qStar, 'kQA', kQA, ...
        'rfd', rfdCont, 'res', resCont, ...
        'rfd_off', rfdOff, 'res_off', resOff, ...
        'rfd_cont', rfdCont, 'res_cont', resCont, ...
        'rOff', rOff, 'rCont', rCont, ...
        'phi', phiArr, 'n', nArr);
    fprintf('[%s] q*=%.4f | off=[%.2e, %.2e] | cont=[%.2e, %.2e] | kQA=[%.2e, %.2e]\n', ...
        tag, qStar, min(resOff), max(resOff), min(resCont), max(resCont), min(kQA), max(kQA));
end

% 3c. Large-imaginary complex spectrum shift comparison
eigA = [-2+1i; -2-1i; -4+25i; -4-25i; -6+1i; -6-1i; -1+12i; -1-12i];
eigB = [-0.5+30i; -0.5-30i; -3+5i; -3-5i; -5+1i; -5-1i];
A_c = diag(eigA); B_c = diag(eigB);
[qOpt, phiOpt] = optimalJointCayleyShiftFast(A_c, B_c);
% Real-part-ordered heuristic: sqrt(real_min * real_max)
qRealHeur = sqrt(min(abs(real(eigA))) * max(abs(real(eigA))));
[~, rA1, rB1] = evaluateCayleyFactor(A_c, B_c, qRealHeur);
phiRealHeur = rA1 * rB1;
% Individual magnitude geometric mean
qMagA = sqrt(min(abs(eigA)) * max(abs(eigA)));
qMagB = sqrt(min(abs(eigB)) * max(abs(eigB)));
phiMagA = evaluateCayleyFactor(A_c, B_c, qMagA);
phiMagB = evaluateCayleyFactor(A_c, B_c, qMagB);
fprintf('Complex large-imag: q*=%.4f (phi=%.6f) | q_real=%.4f (phi=%.6f) | q_magA=%.4f (phi=%.6f) | q_magB=%.4f (phi=%.6f)\n', ...
    qOpt, phiOpt, qRealHeur, phiRealHeur, qMagA, phiMagA, qMagB, phiMagB);
out.complexShiftDemo = struct('qOpt', qOpt, 'phiOpt', phiOpt, 'qRealHeur', qRealHeur, 'phiRealHeur', phiRealHeur, ...
    'qMagA', qMagA, 'phiMagA', phiMagA, 'qMagB', qMagB, 'phiMagB', phiMagB);

% 3d. Shift optimizer scaling: brute-force Prop 3.2 vs fast O((l+m)log(l+m))
rng(1907, 'twister');
sDims = [20, 40, 80, 160, 320, 640];
tBrute = NaN(size(sDims)); tFast = zeros(size(sDims)); diffPhi = zeros(size(sDims));
for k = 1:numel(sDims)
    d = sDims(k);
    ea = -(0.05 + 10*rand(d,1)) + 20i*randn(d,1);
    eb = -(0.05 + 10*rand(round(0.8*d),1)) + 20i*randn(round(0.8*d),1);
    Ad = diag(ea); Bd = diag(eb);
    eA = eig(Ad); eB = eig(Bd);
    tic; [~, pF] = optimalJointCayleyShiftFast(Ad, Bd, eA, eB); tFast(k) = toc;
    if d <= 160
        tic; [~, pB] = optimalJointCayleyShift(Ad, Bd); tBrute(k) = toc;
        diffPhi(k) = abs(pF - pB);
    else
        diffPhi(k) = NaN;
    end
    fprintf('Shift opt d=%3d: fast=%.4fs, brute=%.4fs, |dphi|=%.2e\n', d, tFast(k), tBrute(k), diffPhi(k));
end
out.shiftOptScaling = struct('dims', sDims, 'tFast', tFast, 'tBrute', tBrute, 'diffPhi', diffPhi);
end

function M = makeOscillatoryBlock(n, damp, baseFreq, stepFreq)
nb = floor(n / 2);
M = [];
for k = 1:nb
    w = baseFreq + (k-1)*stepFreq;
    M = blkdiag(M, [-damp, w; -w, -damp]);
end
if 2*nb < n
    M = blkdiag(M, -damp * 2);
end
end

function M = grcarShifted(n, margin)
% Classic strongly nonnormal Grcar matrix shifted to be Hurwitz
G = full(gallery('grcar', n));
absc = max(real(eig(G)));
M = G - (absc + margin) * eye(n);
end

% =========================================================================
% Exp 4: Audit of 10x48 minij / BCSSTK01 reference floor
% =========================================================================
function out = runBenchmarkAudit(root)
mtxPath = fullfile(root, 'data', 'matrices', 'bcsstk01.mtx');
if ~exist(mtxPath, 'file')
    % Expect bcsstk01.mtx in data/matrices/
    f = dir(fullfile(root, 'data', '**', 'bcsstk01.mtx'));
    if ~isempty(f)
        mtxPath = fullfile(f(1).folder, f(1).name);
    else
        fprintf('bcsstk01.mtx not found; skipping N1 matrix market audit.\n');
        out = struct('found', false);
        return;
    end
end
B = -full(readMatrixMarket(mtxPath));
A = -gallery('minij', 10);
[VA, DA] = eig(A); [VB, DB] = eig(B);
l = size(A,1); m = size(B,1);
C = VA * eye(l, m) * VB';
prob = struct('A', A, 'B', B, 'C', C, 'X0', zeros(l,m), 't', 0:0.1:1, 'seriesTolerance', 1e-12);

% Independent exact symmetric eigenbasis reference (no Sylvester solve)
da = diag(DA); db = diag(DB);
Ct = VA' * C * VB;
Xeig = zeros(l, m, numel(prob.t));
for k = 1:numel(prob.t)
    tk = prob.t(k);
    S = da + db.';
    Xeig(:,:,k) = VA * (Ct .* (expm1(S * tk) ./ S)) * VB';
end

[X_Syl, mSyl] = solveSylvesterExpm(prob);
opts = struct('useFastShift', true, 'useExactRho', true, 'earlyStop', true);
[X_Dbl, mDbl] = solveUnifiedCayleySMDE(prob, 'doubling', opts);
[X_Blk, mBlk] = solveUnifiedCayleySMDE(prob, 'block', opts);
[X_Trm, mTrm] = solveUnifiedCayleySMDE(prob, 'term', opts);
[X_Adi, mAdi] = solveAdiExpm(prob, struct('numShifts', 12, 'maxIter', 200));

fprintf('N1 (10x48) audit vs exact eig/expm1 ref (cond(A)=%.2e, cond(B)=%.2e):\n', cond(A), cond(B));
fprintf('  sylvester+expm : REN=%.2e res=%.2e t=%.4fs\n', computeREN(X_Syl, Xeig), mSyl.stationaryResidual, mSyl.t_total);
fprintf('  doubling       : REN=%.2e res=%.2e t=%.4fs n=%d r=%d phi=%.6f\n', computeREN(X_Dbl, Xeig), mDbl.stationaryResidual, mDbl.t_total, mDbl.truncationOrder, mDbl.doublingSteps, mDbl.phi);
fprintf('  block          : REN=%.2e res=%.2e t=%.4fs n=%d\n', computeREN(X_Blk, Xeig), mBlk.stationaryResidual, mBlk.t_total, mBlk.truncationOrder);
fprintf('  term           : REN=%.2e res=%.2e t=%.4fs n=%d\n', computeREN(X_Trm, Xeig), mTrm.stationaryResidual, mTrm.t_total, mTrm.truncationOrder);
fprintf('  adi(12)+expm   : REN=%.2e res=%.2e t=%.4fs it=%d\n', computeREN(X_Adi, Xeig), mAdi.stationaryResidual, mAdi.t_total, mAdi.iterations);

out = struct('found', true, 'condA', cond(A), 'condB', cond(B), ...
    'renSyl', computeREN(X_Syl, Xeig), 'resSyl', mSyl.stationaryResidual, ...
    'renDbl', computeREN(X_Dbl, Xeig), 'resDbl', mDbl.stationaryResidual, 'n', mDbl.truncationOrder, 'r', mDbl.doublingSteps, 'phi', mDbl.phi, ...
    'renBlk', computeREN(X_Blk, Xeig), 'resBlk', mBlk.stationaryResidual, ...
    'renTrm', computeREN(X_Trm, Xeig), 'resTrm', mTrm.stationaryResidual, ...
    'renAdi', computeREN(X_Adi, Xeig), 'resAdi', mAdi.stationaryResidual, 'itAdi', mAdi.iterations);
end

% =========================================================================
% Exp 5: NASA-TP-2484 Six-Mode Flexible Antenna (Two-Switch / Three-Regime)
% =========================================================================
function out = runAntennaMultiSwitch()
w = [0.7466; 1.3460; 1.7025; 3.1813; 4.5294; 5.5905];
z = [0.01; 0.01; 0.01; 0.01; 0.02; 0.02];
mm = [153.157; 5.233; 3.073; 0.305; 1.993; 723.522];
b = [-1.1745441e-4; 0; 8.9756447e-5; 4.4199044e-6; -1.1452151e-5; -3.4274029e-6];

Aeta = []; Bxi = [];
for i = 1:6
    Aeta = blkdiag(Aeta, [0, 1; -w(i)^2, -2*z(i)*w(i)]);
    Bxi = [Bxi; 0; b(i)]; %#ok<AGROW>
end

% Three-regime excitation: nu1 = 0.5 (t<0) -> nu2 = 0.74 (0<=t<300) -> nu3 = 0.60 (300<=t<=600)
nus = [0.5, 0.74, 0.60];
S = cell(3,1); M = cell(3,1); PiStat = cell(3,1);
for k = 1:3
    S{k} = [0, nus(k); -nus(k), 0];
    H = [-nus(k)^2, 0];
    M{k} = Bxi * H;
    PiStat{k} = sylvester(Aeta, -S{k}, -M{k});
end

v0 = [1; 0];
tPre = -50:0.05:-0.05;
t1 = 0:0.05:300;
t2 = 300:0.05:600;
vAt300 = expm(S{2} * 300) * v0;

% Scalar redistribution: s = alpha(Aeta)/2 = -0.003733
s = max(real(eig(Aeta))) / 2;
As = Aeta - s * eye(12);

% Solve Regime 1 (0 <= t <= 300) with Doubling, Block, Term, Sylvester, ADI, BDF2
Bs1 = -S{2} + s * eye(2);
pR1 = struct('A', As, 'B', Bs1, 'C', M{2}, 'X0', PiStat{1}, 't', t1, 'seriesTolerance', 1e-12);
pR1orig = struct('A', Aeta, 'B', -S{2}, 'C', M{2}, 'X0', PiStat{1}, 't', t1, 'seriesTolerance', 1e-12);
optsOld = struct('useExactRho', false, 'origA', Aeta, 'origB', -S{2}, 'origC', M{2}, 'earlyStop', false, 'tolMode', 'relative');
optsNew = struct('useExactRho', true, 'origA', Aeta, 'origB', -S{2}, 'origC', M{2}, 'earlyStop', true, 'tolMode', 'relative');
opts2 = struct('useExactRho', true, 'origA', Aeta, 'origB', -S{3}, 'origC', M{3}, 'earlyStop', true, 'tolMode', 'relative');

[Pi1_ref, mSyl1] = solveSylvesterExpm(pR1orig);
[~, mOld1] = solveUnifiedCayleySMDE(pR1, 'block', optsOld);

nRep = 10;
tsD = zeros(nRep,1); tsB = zeros(nRep,1); tsS = zeros(nRep,1);
for r = 1:nRep
    [Pi1_D, mD1] = solveUnifiedCayleySMDE(pR1, 'doubling', optsNew); tsD(r) = mD1.t_total;
    [Pi1_B, mB1] = solveUnifiedCayleySMDE(pR1, 'block', optsNew); tsB(r) = mB1.t_total;
    [~, mSyl1] = solveSylvesterExpm(pR1orig); tsS(r) = mSyl1.t_total;
end

% Solve Regime 2 (300 <= t <= 600) starting from terminal Pi1_D(:,:,end)
Bs2 = -S{3} + s * eye(2);
pR2 = struct('A', As, 'B', Bs2, 'C', M{3}, 'X0', Pi1_D(:,:,end), 't', t2 - 300, 'seriesTolerance', 1e-12);
[Pi2_D, mD2] = solveUnifiedCayleySMDE(pR2, 'doubling', opts2);
pR2orig = struct('A', Aeta, 'B', -S{3}, 'C', M{3}, 'X0', Pi1_ref(:,:,end), 't', t2 - 300, 'seriesTolerance', 1e-12);
[Pi2_ref, ~] = solveSylvesterExpm(pR2orig);

% Reconstruct physical trajectories eta(t) = Pi(t) * w(t)
etaPre = zeros(12, numel(tPre));
for k = 1:numel(tPre)
    etaPre(:, k) = PiStat{1} * expm(S{1} * tPre(k)) * v0;
end

% SMDE trajectories
eta1_smde = zeros(12, numel(t1));
for k = 1:numel(t1)
    eta1_smde(:, k) = Pi1_D(:,:,k) * expm(S{2} * t1(k)) * v0;
end
eta2_smde = zeros(12, numel(t2) - 1);
for k = 2:numel(t2)
    eta2_smde(:, k-1) = Pi2_D(:,:,k) * expm(S{3} * (t2(k) - 300)) * vAt300;
end

% Traditional Algebraic-map replacement
eta1_as = zeros(12, numel(t1));
for k = 1:numel(t1)
    eta1_as(:, k) = PiStat{2} * expm(S{2} * t1(k)) * v0;
end
eta2_as = zeros(12, numel(t2) - 1);
for k = 2:numel(t2)
    eta2_as(:, k-1) = PiStat{3} * expm(S{3} * (t2(k) - 300)) * vAt300;
end

% Jump magnitudes at t = 0 and t = 300
jump1_as = (PiStat{2} - PiStat{1}) * v0;
jump2_as = (PiStat{3} - PiStat{2}) * vAt300;
jump1_smde = eta1_smde(:,1) - PiStat{1} * v0;
jump2_smde = Pi2_D(:,:,1) * vAt300 - eta1_smde(:,end);

tAll = [tPre, t1, t2(2:end)];
etaAll_smde = [etaPre, eta1_smde, eta2_smde];
etaAll_as = [etaPre, eta1_as, eta2_as];

% Vibration energy over [0, 600]
E_smde = computeModalEnergy(etaAll_smde, w, mm);
E_as = computeModalEnergy(etaAll_as, w, mm);
idxPost = tAll >= 0;
dt = 0.05;
intE_smde = trapz(tAll(idxPost), E_smde(idxPost));
intE_as = trapz(tAll(idxPost), E_as(idxPost));

fprintf('Antenna R1 (0->300, nu=0.74): old_xi n=%d | new n=%d, r=%d, phi=%.8f, q*=%.6f\n', ...
    mOld1.truncationOrder, mD1.truncationOrder, mD1.doublingSteps, mD1.phi, mD1.q);
fprintf('  Doubling: t=%.4fs (med), res=%.2e, RFD=%.2e | Block: t=%.4fs, res=%.2e | Syl: t=%.4fs\n', ...
    median(tsD), mD1.stationaryResidual, computeRFD(Pi1_D, Pi1_ref), median(tsB), mB1.stationaryResidual, median(tsS));
fprintf('Antenna R2 (300->600, nu=0.60): n=%d, r=%d, phi=%.8f, q*=%.6f, res=%.2e, RFD=%.2e\n', ...
    mD2.truncationOrder, mD2.doublingSteps, mD2.phi, mD2.q, mD2.stationaryResidual, computeRFD(Pi2_D, Pi2_ref));
fprintf('Switch 1 (t=0):   AS jump=%.4e | SMDE jump=%.4e\n', norm(jump1_as), norm(jump1_smde));
fprintf('Switch 2 (t=300): AS jump=%.4e | SMDE jump=%.4e\n', norm(jump2_as), norm(jump2_smde));
fprintf('Peak E: AS=%.4e, SMDE=%.4e | Integrated E [0,600]: AS=%.5f, SMDE=%.5f\n', ...
    max(E_as(idxPost)), max(E_smde(idxPost)), intE_as, intE_smde);

% Free-transient energy in Regime 1 (relative to Pi2_stat)
e1 = eta1_smde - eta1_as;
Ee1 = computeModalEnergy(e1, w, mm);

out = struct('tAll', tAll, 't1', t1, 't2', t2, ...
    'etaAll_smde', etaAll_smde, 'etaAll_as', etaAll_as, ...
    'E_smde', E_smde, 'E_as', E_as, 'Ee1', Ee1, ...
    'intE_smde', intE_smde, 'intE_as', intE_as, ...
    'jump1_as', jump1_as, 'jump2_as', jump2_as, ...
    'jump1_smde', jump1_smde, 'jump2_smde', jump2_smde, ...
    'mOld1', mOld1, 'mD1', mD1, 'mB1', mB1, 'mSyl1', mSyl1, 'mD2', mD2, ...
    'tsD', tsD, 'tsB', tsB, 'tsS', tsS, ...
    'rfd1_D', computeRFD(Pi1_D, Pi1_ref), 'rfd1_B', computeRFD(Pi1_B, Pi1_ref), ...
    'rfd2_D', computeRFD(Pi2_D, Pi2_ref));
end

function E = computeModalEnergy(eta, w, mm)
E = zeros(1, size(eta, 2));
for i = 1:6
    ai = eta(2*i-1, :);
    dai = eta(2*i, :);
    E = E + 0.5 * mm(i) * (dai.^2 + (w(i)^2) * ai.^2);
end
end

% =========================================================================
% Problem generators & error metrics
% =========================================================================
function prob = makeLehmerMinij(l, m, tol)
r = (1:l).'; c = (1:m).';
E = [sin(r), cos(sqrt(2)*r)] / sqrt(l);
F = [cos(c/2), sin(sqrt(3)*c)] / sqrt(m);
prob = struct('A', -gallery('lehmer', l), 'B', -gallery('minij', m), ...
    'C', E * F.', 'X0', zeros(l, m), 't', 0:0.2:2, 'seriesTolerance', tol);
end

function prob = makeNonsymHurwitz(l, m, tol, seed)
rng(seed, 'twister');
MA = randn(l) / sqrt(l); MB = randn(m) / sqrt(m);
A = MA - (max(real(eig(MA))) + 1.0) * eye(l);
B = MB - (max(real(eig(MB))) + 1.0) * eye(m);
r = (1:l).'; c = (1:m).';
E = [sin(r), cos(sqrt(2)*r)] / sqrt(l);
F = [cos(c/2), sin(sqrt(3)*c)] / sqrt(m);
prob = struct('A', A, 'B', B, 'C', E * F.', 'X0', zeros(l, m), 't', 0:0.2:2, 'seriesTolerance', tol);
end

function prob = makeNonsymComplexHurwitz(l, m, tol, seed)
rng(seed, 'twister');
MA = randn(l) / sqrt(l); MB = randn(m) / sqrt(m);
% Add skew-symmetric part to push eigenvalues well into complex plane
MA = MA + 2.0 * (MA - MA');
MB = MB + 2.5 * (MB - MB');
A = MA - (max(real(eig(MA))) + 0.5) * eye(l);
B = MB - (max(real(eig(MB))) + 0.5) * eye(m);
r = (1:l).'; c = (1:m).';
E = [sin(r), cos(sqrt(2)*r)] / sqrt(l);
F = [cos(c/2), sin(sqrt(3)*c)] / sqrt(m);
prob = struct('A', A, 'B', B, 'C', E * F.', 'X0', zeros(l, m), 't', 0:0.2:2, 'seriesTolerance', tol);
end

function rfd = computeRFD(X, Xref)
rfd = 0;
for k = 1:size(X, 3)
    d = norm(X(:,:,k) - Xref(:,:,k), 'fro') / max(norm(Xref(:,:,k), 'fro'), eps);
    if d > rfd, rfd = d; end
end
end

function status = odeTimeout(tStart, limitSec)
status = double(toc(tStart) > limitSec);
end

function ren = computeREN(X, Xref)
ren = 0;
for k = 2:size(X, 3)
    d = norm(X(:,:,k) - Xref(:,:,k), 2) / max(norm(Xref(:,:,k), 2), eps);
    if d > ren, ren = d; end
end
end
