function verify_and_pilot()
% Verify O((l+m)log(l+m)) shift optimizer against brute-force Prop 3.1,
% verify all solvers against exact reference, and run pilot scaling benchmark.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root, 'src')));

fprintf('=== 1. Verify optimalJointCayleyShiftFast vs brute-force ===\n');
rng(1907, 'twister');
maxDiff = 0;
maxQDiff = 0;

% Five representative configurations
configs = { ...
    diag([-1, -2, -5, -10]), diag([-0.5, -3, -8]); ...
    diag([-1+10i, -1-10i]), diag([-0.5+20i, -0.5-20i]); ...
    diag([-2+1i, -2-1i, -4+10i, -4-10i, -6+1i, -6-1i]), diag([-1+3i, -1-3i, -5]); ...
    diag([-1, -1, -2, -2, -4+3i, -4-3i]), diag([-0.5, -0.5, -3+2i, -3-2i]); ...
    diag([-0.1, -1, -10]), diag([-0.2, -2, -20]) ...
};
scales = [1e-12, 1e-8, 1e-4, 1, 1e4, 1e8, 1e12];
baseA = configs{2,1}; baseB = configs{2,2};
for s = scales
    configs(end+1, :) = {s * baseA, s * baseB}; %#ok<AGROW>
end
for k = 1:50
    ea = -(0.05 + 10*rand(5,1)) + 30i*randn(5,1);
    eb = -(0.05 + 10*rand(4,1)) + 30i*randn(4,1);
    configs(end+1, :) = {diag(ea), diag(eb)}; %#ok<AGROW>
end

for k = 1:size(configs, 1)
    A = configs{k,1}; B = configs{k,2};
    [q1, p1] = optimalJointCayleyShift(A, B);
    [q2, p2] = optimalJointCayleyShiftFast(A, B);
    dPhi = abs(p1 - p2);
    dQ = abs(q1 - q2) / max(q1, eps);
    maxDiff = max(maxDiff, dPhi);
    maxQDiff = max(maxQDiff, dQ);
    if dPhi > 1e-12
        fprintf('MISMATCH at config %d: p1=%.15g p2=%.15g dPhi=%.3e q1=%.15g q2=%.15g\n', ...
            k, p1, p2, dPhi, q1, q2);
    end
end
fprintf('Tested %d configs: max |phi_fast - phi_orig| = %.3e, max rel |dq| = %.3e\n', ...
    size(configs,1), maxDiff, maxQDiff);

% Also test shift optimizer speedup on larger complex matrices
A_big = diag(-(0.1 + 10*rand(640,1)) + 20i*randn(640,1));
B_big = diag(-(0.1 + 10*rand(512,1)) + 20i*randn(512,1));
eA = eig(A_big); eB = eig(B_big);
tic; [qF, pF, dF] = optimalJointCayleyShiftFast(A_big, B_big, eA, eB); tF = toc;
fprintf('Fast shift optimizer on 640x512 complex: t = %.4f s, envA=%d, envB=%d, cand=%d, q=%.6f, phi=%.6f\n', ...
    tF, dF.envelopeCountA, dF.envelopeCountB, dF.candidateCount, qF, pF);

fprintf('\n=== 2. Pilot Benchmark: Square/Near-Square & Rectangular Dense ===\n');
sizes = [ ...
    100, 80; ...
    200, 160; ...
    400, 320; ...
    640, 512; ...
    1000, 800; ...
    600, 10; ...
    1000, 12 ...
];

fprintf('%-10s %-14s %9s %9s %9s %9s %9s %9s %10s %10s %8s\n', ...
    'Size', 'Method', 'Total(s)', 'eig+q(s)', 'LU/sol(s)', 'series(s)', 'expm(s)', 'prop(s)', 'RFD_F', 'Res', 'n/steps');

for si = 1:size(sizes, 1)
    l = sizes(si, 1); m = sizes(si, 2);
    prob = makeScalingProblem(l, m, 1e-10);
    prob.t = 0:0.2:2;

    % Reference via Sylvester + expm (verified separately against eig formula for smaller)
    [Xref, ~, XstarRef] = solveSylvesterExpm(prob);
    % Check exactness for l <= 640 using symmetric eig
    if l <= 640
        [VA, DA] = eig(prob.A); [VB, DB] = eig(prob.B);
        da = diag(DA); db = diag(DB);
        Ct = VA' * prob.C * VB;
        XstarEig = VA * (-Ct ./ (da + db.')) * VB';
        eigErr = norm(XstarEig - XstarRef, 'fro') / max(norm(XstarEig, 'fro'), eps);
    else
        eigErr = NaN;
    end

    % Doubling (exact rho, early stop)
    opts = struct('useFastShift', true, 'useExactRho', true, 'earlyStop', true, 'exactBinary', false);
    if l <= 400
        methods = {'term', 'block', 'doubling', 'sylvester', 'adi', 'bdf2', 'ros2'};
    else
        methods = {'block', 'doubling', 'sylvester', 'adi', 'bdf2'};
    end

    % Warmup once
    if si == 1
        solveUnifiedCayleySMDE(prob, 'doubling', opts);
        solveSylvesterExpm(prob);
        solveAdiExpm(prob, struct('numShifts', 8));
        solveMatrixBDF2(prob, 1);
        solveMatrixROS2(prob, 1);
    end

    for mi = 1:numel(methods)
        meth = methods{mi};
        nRep = 3;
        if l >= 1000 && (strcmp(meth,'block') || strcmp(meth,'bdf2') || strcmp(meth,'adi'))
            nRep = 2;
        end
        ts = zeros(nRep, 1);
        for r = 1:nRep
            switch meth
                case 'term'
                    if l >= 400, continue; end
                    [X, info] = solveUnifiedCayleySMDE(prob, 'term', opts);
                case 'block'
                    [X, info] = solveUnifiedCayleySMDE(prob, 'block', opts);
                case 'doubling'
                    [X, info] = solveUnifiedCayleySMDE(prob, 'doubling', opts);
                case 'sylvester'
                    [X, info] = solveSylvesterExpm(prob);
                case 'adi'
                    [X, info] = solveAdiExpm(prob, struct('numShifts', 8, 'maxIter', 100));
                case 'bdf2'
                    [X, info] = solveMatrixBDF2(prob, 1);
                case 'ros2'
                    [X, info] = solveMatrixROS2(prob, 1);
            end
            ts(r) = info.t_total;
        end
        if l >= 400 && strcmp(meth, 'term'), continue; end
        tMed = median(ts);
        rfd = computeRFD(X, Xref);

        switch meth
            case {'term','block','doubling'}
                if strcmp(meth,'doubling')
                    stepStr = sprintf('%d/%d', info.truncationOrder, info.doublingSteps);
                else
                    stepStr = sprintf('%d', info.truncationOrder);
                end
                fprintf('%-10s %-14s %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f %10.2e %10.2e %8s\n', ...
                    sprintf('%dx%d',l,m), meth, tMed, info.t_eig+info.t_shift, info.t_cayley_lu, ...
                    info.t_series, info.t_expm, info.t_prop, rfd, info.stationaryResidual, stepStr);
            case 'sylvester'
                fprintf('%-10s %-14s %9.4f %9s %9.4f %9s %9.4f %9.4f %10.2e %10.2e %8s\n', ...
                    sprintf('%dx%d',l,m), meth, tMed, '-', info.t_solve, '-', info.t_expm, info.t_prop, ...
                    eigErr, info.stationaryResidual, '-');
            case 'adi'
                fprintf('%-10s %-14s %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f %10.2e %10.2e %8d\n', ...
                    sprintf('%dx%d',l,m), meth, tMed, info.t_eig+info.t_shift, info.t_factor, ...
                    info.t_iter, info.t_expm, info.t_prop, rfd, info.stationaryResidual, info.iterations);
            case {'bdf2','ros2'}
                fprintf('%-10s %-14s %9.4f %9s %9.4f %9.4f %9s %9s %10.2e %10s %8d\n', ...
                    sprintf('%dx%d',l,m), meth, tMed, '-', info.t_schur, info.t_step, '-', '-', ...
                    rfd, '-', info.nSteps);
        end
    end
    fprintf('\n');
end

fprintf('=== 3. Check 6-mode flexible antenna case ===\n');
check_special_cases();

fprintf('\n=== 4. General non-symmetric dense test (800x640, Hurwitz random + complex) ===\n');
rng(42, 'twister');
for kind = 1:2
    l = 800; m = 640;
    if kind == 1
        % Real non-symmetric Hurwitz with moderate spectral ratio
        MA = randn(l) / sqrt(l); MB = randn(m) / sqrt(m);
        A = MA - (max(real(eig(MA))) + 1.0) * eye(l);
        B = MB - (max(real(eig(MB))) + 1.0) * eye(m);
        label = 'Nonsym-Real-800x640';
    else
        % Real symmetric negative-definite (Lehmer/Minij) at 1200x1050
        l = 1200; m = 1050;
        A = -gallery('lehmer', l);
        B = -gallery('minij', m);
        label = 'LehmerMinij-1200x1050';
    end
    r = (1:l).'; c = (1:m).';
    E = [sin(r), cos(sqrt(2)*r)] / sqrt(l);
    F = [cos(c/2), sin(sqrt(3)*c)] / sqrt(m);
    p2 = struct('A', A, 'B', B, 'C', E*F.', 'X0', zeros(l,m), 't', 0:0.2:2, 'seriesTolerance', 1e-10);
    [XR, mS] = solveSylvesterExpm(p2);
    opts = struct('useFastShift', true, 'useExactRho', true, 'earlyStop', true, 'exactBinary', false);
    [XD, mD] = solveUnifiedCayleySMDE(p2, 'doubling', opts);
    [XA, mA] = solveAdiExpm(p2, struct('numShifts', 8, 'maxIter', 100));
    fprintf('%-22s sylvester: %.4fs (solve=%.4f, expm=%.4f, prop=%.4f, res=%.2e)\n', ...
        label, mS.t_total, mS.t_solve, mS.t_expm, mS.t_prop, mS.stationaryResidual);
    fprintf('%-22s doubling : %.4fs (eig+q=%.4f, lu=%.4f, ser=%.4f, expm=%.4f, prop=%.4f, n=%d, r=%d, phi=%.4f, res=%.2e, RFD=%.2e)\n', ...
        label, mD.t_total, mD.t_eig+mD.t_shift, mD.t_cayley_lu, mD.t_series, mD.t_expm, mD.t_prop, ...
        mD.truncationOrder, mD.doublingSteps, mD.phi, mD.stationaryResidual, computeRFD(XD, XR));
    fprintf('%-22s adi(8)   : %.4fs (eig+q=%.4f, fac=%.4f, iter=%.4f, expm=%.4f, prop=%.4f, it=%d, res=%.2e, RFD=%.2e)\n', ...
        label, mA.t_total, mA.t_eig+mA.t_shift, mA.t_factor, mA.t_iter, mA.t_expm, mA.t_prop, ...
        mA.iterations, mA.stationaryResidual, computeRFD(XA, XR));
end
end

function problem = makeScalingProblem(l, m, tol)
rowIndex = (1:l).';
colIndex = (1:m).';
E = [sin(rowIndex), cos(sqrt(2) * rowIndex)] / sqrt(l);
F = [cos(colIndex / 2), sin(sqrt(3) * colIndex)] / sqrt(m);
problem = struct( ...
    "name", sprintf("scaling_%dx%d", l, m), ...
    "A", -gallery("lehmer", l), ...
    "B", -gallery("minij", m), ...
    "C", E * F.', ...
    "X0", zeros(l, m), ...
    "t", 0:0.2:2, ...
    "seriesTolerance", tol);
end

function rfd = computeRFD(X, Xref)
rfd = 0;
for k = 1:size(X, 3)
    d = norm(X(:,:,k) - Xref(:,:,k), 'fro') / max(norm(Xref(:,:,k), 'fro'), eps);
    rfd = max(rfd, d);
end
end

function check_special_cases()
% Check 6-mode NASA-TP-2484 flexible antenna
w = [0.7466; 1.3460; 1.7025; 3.1813; 4.5294; 5.5905];
z = [0.01; 0.01; 0.01; 0.01; 0.02; 0.02];
b = [-1.1745441e-4; 0; 8.9756447e-5; 4.4199044e-6; -1.1452151e-5; -3.4274029e-6];
Aeta = []; Bxi = [];
for i = 1:6
    Aeta = blkdiag(Aeta, [0, 1; -w(i)^2, -2*z(i)*w(i)]);
    Bxi = [Bxi; 0; b(i)]; %#ok<AGROW>
end
nu2 = 0.74;
S2 = [0, nu2; -nu2, 0];
H2 = [-nu2^2, 0];
M2 = Bxi * H2;
s = -0.003733;
As = Aeta - s * eye(12);
Bs = -S2 + s * eye(2);

probA = struct('A', As, 'B', Bs, 'C', M2, 'X0', zeros(12,2), 't', 0:0.05:600, 'seriesTolerance', 1e-12);
optsOld = struct('useExactRho', false, 'origA', Aeta, 'origB', -S2, 'origC', M2, 'tolMode', 'absolute');
optsNew = struct('useExactRho', true, 'origA', Aeta, 'origB', -S2, 'origC', M2, 'earlyStop', true, 'tolMode', 'absolute');
[~, mOld] = solveUnifiedCayleySMDE(probA, 'block', optsOld);
[~, mNewB] = solveUnifiedCayleySMDE(probA, 'block', optsNew);
[X_D, mNewD] = solveUnifiedCayleySMDE(probA, 'doubling', optsNew);
[X_S, mSyl] = solveSylvesterExpm(struct('A', Aeta, 'B', -S2, 'C', M2, 'X0', zeros(12,2), 't', 0:0.05:600));
fprintf('Antenna (old xi): q=%.6f, phi=%.8f, beta=%.8f, n=%d, t=%.4f s, res=%.2e\n', ...
    mOld.q, mOld.phi, mOld.beta, mOld.truncationOrder, mOld.t_total, mOld.stationaryResidual);
fprintf('Antenna (new block): q=%.6f, phi=%.8f, n=%d, t=%.4f s, res=%.2e\n', ...
    mNewB.q, mNewB.phi, mNewB.truncationOrder, mNewB.t_total, mNewB.stationaryResidual);
fprintf('Antenna (new doubling): q=%.6f, phi=%.8f, n=%d, r=%d, t=%.4f s, res=%.2e, RFD=%.2e\n', ...
    mNewD.q, mNewD.phi, mNewD.truncationOrder, mNewD.doublingSteps, mNewD.t_total, mNewD.stationaryResidual, computeRFD(X_D, X_S));
fprintf('Antenna (sylvester+expm): t=%.4f s, res=%.2e\n', mSyl.t_total, mSyl.stationaryResidual);
end
