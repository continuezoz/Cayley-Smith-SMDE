function run_r3_supplements()
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root, 'src')));
mtxDir = fullfile(root, 'data', 'matrices');
resultsDir = fullfile(root, 'data', 'results');
if ~exist(resultsDir, 'dir'), mkdir(resultsDir); end
resPath = fullfile(resultsDir, 'r3_results.mat');
standaloneMode = (exist(resPath, 'file') ~= 2);
if standaloneMode
    fprintf('Note: %s not found; running in standalone mode.\n', resPath);
    results = struct();
else
    load(resPath, 'results');
end

% 1. Fix Antenna Regime 2 residual/ref check (origB=-S{3}, origC=M{3})
fprintf('=== 1. Fix Antenna Regime 2 (two-switch) ===\n');
w = [0.7466; 1.3460; 1.7025; 3.1813; 4.5294; 5.5905];
z = [0.01; 0.01; 0.01; 0.01; 0.02; 0.02];
mm = [153.157; 5.233; 3.073; 0.305; 1.993; 723.522];
b = [-1.1745441e-4; 0; 8.9756447e-5; 4.4199044e-6; -1.1452151e-5; -3.4274029e-6];
Aeta = []; Bxi = [];
for i = 1:6
    Aeta = blkdiag(Aeta, [0, 1; -w(i)^2, -2*z(i)*w(i)]);
    Bxi = [Bxi; 0; b(i)]; %#ok<AGROW>
end
nus = [0.5, 0.74, 0.60];
S = cell(3,1); M = cell(3,1); PiStat = cell(3,1);
for k = 1:3
    S{k} = [0, nus(k); -nus(k), 0];
    M{k} = Bxi * [-nus(k)^2, 0];
    PiStat{k} = sylvester(Aeta, -S{k}, -M{k});
end
v0 = [1; 0]; tPre = -50:0.05:-0.05; t1 = 0:0.05:300; t2 = 300:0.05:600;
vAt300 = expm(S{2}*300)*v0;
s = max(real(eig(Aeta))) / 2;
As = Aeta - s*eye(12);
Bs1 = -S{2} + s*eye(2);
Bs2 = -S{3} + s*eye(2);
pR1 = struct('A', As, 'B', Bs1, 'C', M{2}, 'X0', PiStat{1}, 't', t1, 'seriesTolerance', 1e-12);
pR1orig = struct('A', Aeta, 'B', -S{2}, 'C', M{2}, 'X0', PiStat{1}, 't', t1, 'seriesTolerance', 1e-12);
optsOld = struct('useExactRho', false, 'origA', Aeta, 'origB', -S{2}, 'origC', M{2}, 'earlyStop', false, 'tolMode', 'relative');
opts1 = struct('useExactRho', true, 'origA', Aeta, 'origB', -S{2}, 'origC', M{2}, 'earlyStop', true, 'tolMode', 'relative');
opts2 = struct('useExactRho', true, 'origA', Aeta, 'origB', -S{3}, 'origC', M{3}, 'earlyStop', true, 'tolMode', 'relative');
[Pi1_ref, ~] = solveSylvesterExpm(pR1orig);
[~, mOld1] = solveUnifiedCayleySMDE(pR1, 'block', optsOld);
% Warmup + 10 repeats for Regime 1
solveUnifiedCayleySMDE(pR1, 'doubling', opts1);
solveUnifiedCayleySMDE(pR1, 'block', opts1);
solveUnifiedCayleySMDE(pR1, 'term', opts1);
solveSylvesterExpm(pR1orig);
nRep = 10; tsD=zeros(nRep,1); tsB=zeros(nRep,1); tsT=zeros(nRep,1); tsS=zeros(nRep,1);
for r = 1:nRep
    [Pi1_D, mD1] = solveUnifiedCayleySMDE(pR1, 'doubling', opts1); tsD(r) = mD1.t_total;
    [Pi1_B, mB1] = solveUnifiedCayleySMDE(pR1, 'block', opts1); tsB(r) = mB1.t_total;
    [Pi1_T, mT1] = solveUnifiedCayleySMDE(pR1, 'term', opts1); tsT(r) = mT1.t_total;
    [~, mSyl1] = solveSylvesterExpm(pR1orig); tsS(r) = mSyl1.t_total;
end
pR2 = struct('A', As, 'B', Bs2, 'C', M{3}, 'X0', Pi1_D(:,:,end), 't', t2-300, 'seriesTolerance', 1e-12);
pR2orig = struct('A', Aeta, 'B', -S{3}, 'C', M{3}, 'X0', Pi1_ref(:,:,end), 't', t2-300, 'seriesTolerance', 1e-12);
[Pi2_ref, ~] = solveSylvesterExpm(pR2orig);
[Pi2_D, mD2] = solveUnifiedCayleySMDE(pR2, 'doubling', opts2);
[Pi2_B, mB2] = solveUnifiedCayleySMDE(pR2, 'block', opts2);
% BDF2 on Regime 1
[Pi1_bdf, mBdf1] = solveMatrixBDF2(pR1orig, 1);

rfd1_D = computeRFD(Pi1_D, Pi1_ref); rfd1_B = computeRFD(Pi1_B, Pi1_ref); rfd1_T = computeRFD(Pi1_T, Pi1_ref);
rfd2_D = computeRFD(Pi2_D, Pi2_ref); rfd2_B = computeRFD(Pi2_B, Pi2_ref);
rfd1_bdf = computeRFD(Pi1_bdf, Pi1_ref);

fprintf('R1 (nu=0.74): old_xi n=%d | new n=%d, r=%d, phi=%.8f, q*=%.6f\n', mOld1.truncationOrder, mD1.truncationOrder, mD1.doublingSteps, mD1.phi, mD1.q);
fprintf('  Doubling: med=%.4fs res=%.2e RFD=%.2e | Block: med=%.4fs res=%.2e RFD=%.2e | Term: med=%.4fs res=%.2e RFD=%.2e | Syl: med=%.4fs | BDF2(h=0.05): t=%.4fs RFD=%.2e\n', ...
    median(tsD), mD1.stationaryResidual, rfd1_D, median(tsB), mB1.stationaryResidual, rfd1_B, ...
    median(tsT), mT1.stationaryResidual, rfd1_T, median(tsS), mBdf1.t_total, rfd1_bdf);
fprintf('R2 (nu=0.60): n=%d, r=%d, phi=%.8f, q*=%.6f, res=%.2e, RFD=%.2e | Block res=%.2e RFD=%.2e\n', ...
    mD2.truncationOrder, mD2.doublingSteps, mD2.phi, mD2.q, mD2.stationaryResidual, rfd2_D, mB2.stationaryResidual, rfd2_B);

% Rebuild trajectories cleanly
etaPre = zeros(12, numel(tPre)); for k=1:numel(tPre), etaPre(:,k)=PiStat{1}*expm(S{1}*tPre(k))*v0; end
eta1_smde = zeros(12, numel(t1)); eta1_as = zeros(12, numel(t1));
for k=1:numel(t1), wk=expm(S{2}*t1(k))*v0; eta1_smde(:,k)=Pi1_D(:,:,k)*wk; eta1_as(:,k)=PiStat{2}*wk; end
eta2_smde = zeros(12, numel(t2)-1); eta2_as = zeros(12, numel(t2)-1);
for k=2:numel(t2), wk=expm(S{3}*(t2(k)-300))*vAt300; eta2_smde(:,k-1)=Pi2_D(:,:,k)*wk; eta2_as(:,k-1)=PiStat{3}*wk; end
tAll = [tPre, t1, t2(2:end)];
etaAll_smde = [etaPre, eta1_smde, eta2_smde];
etaAll_as = [etaPre, eta1_as, eta2_as];
E_smde = computeModalEnergy(etaAll_smde, w, mm);
E_as = computeModalEnergy(etaAll_as, w, mm);
idxPost = tAll >= 0;
intE_smde = trapz(tAll(idxPost), E_smde(idxPost));
intE_as = trapz(tAll(idxPost), E_as(idxPost));
jump1_as = (PiStat{2}-PiStat{1})*v0;
jump2_as = (PiStat{3}-PiStat{2})*vAt300;
jump1_smde = eta1_smde(:,1) - PiStat{1}*v0;
jump2_smde = Pi2_D(:,:,1)*vAt300 - eta1_smde(:,end);
fprintf('Switch 1 (t=0):   AS jump=%.5e (disp=%.5e, vel=%.5e) | SMDE=%.2e\n', ...
    norm(jump1_as), norm(jump1_as(1:2:end)), norm(jump1_as(2:2:end)), norm(jump1_smde));
fprintf('Switch 2 (t=300): AS jump=%.5e (disp=%.5e, vel=%.5e) | SMDE=%.2e\n', ...
    norm(jump2_as), norm(jump2_as(1:2:end)), norm(jump2_as(2:2:end)), norm(jump2_smde));
fprintf('Peak disp: AS=%.5e SMDE=%.5e | Peak vel: AS=%.5e SMDE=%.5e\n', ...
    max(vecnorm(etaAll_as(1:2:end,idxPost))), max(vecnorm(etaAll_smde(1:2:end,idxPost))), ...
    max(vecnorm(etaAll_as(2:2:end,idxPost))), max(vecnorm(etaAll_smde(2:2:end,idxPost))));
fprintf('Peak E: AS=%.5e SMDE=%.5e | Int E [0,600]: AS=%.5f SMDE=%.5f\n', ...
    max(E_as(idxPost)), max(E_smde(idxPost)), intE_as, intE_smde);

% 1b. 14-state closed-loop LQR tracking simulation (Devasia 1997 / Rossi 2008 normal form)
% Rigid-body attitude channel: ddot(y) = u, combined with NASA-TP-2484 6-mode zero dynamics
fprintf('\n=== 1b. Closed-Loop LQR Tracking (14-state NASA-TP-2484) ===\n');
ME_d = zeros(12, 1);
for i = 1:6
    ME_d(2*i-1) = mm(i) * w(i)^2;
    ME_d(2*i)   = mm(i);
end
ME = diag(ME_d);
Axi = [0, 1; 0, 0]; Bxi0 = [0; 1];
Ap = blkdiag(Axi, Aeta);
Bp = [Bxi0; Bxi];
% Mode 2 has b_2 = 0 (strictly decoupled, Pi_i rows 3:4 identically zero), so solve CARE on active 12-state pair
activeIdx = [1:4, 7:14];
Aa = Ap(activeIdx, activeIdx);
Ba = Bp(activeIdx);
gammaE = 1e5;
Q_lqr = blkdiag(1, 1, gammaE * ME);
R_lqr = 1;
Qa = Q_lqr(activeIdx, activeIdx);
[Pa, Ka, careRel] = solveCAREBalanced(Aa, Ba, Qa, R_lqr);
K_lqr = zeros(1, 14);
K_lqr(activeIdx) = Ka;
Acl = Ap - Bp * K_lqr;
Ecl = expm(Acl * 0.05);
fprintf('CARE rel. residual = %.2e | max Re eig(Acl_active) = %.4f | ||K_lqr||_2 = %.3e\n', ...
    careRel, max(real(eig(Aa - Ba * Ka))), norm(K_lqr, 2));

% Propagate exact continuous closed-loop error e(t) = x(t) - x_ref(t) on t1=[0,300], t2=[300,600]
e_as1 = zeros(14, numel(t1));
e_sm1 = zeros(14, numel(t1));
e_as1(:,1) = [0; 0; PiStat{1}*v0 - PiStat{2}*v0];
e_sm1(:,1) = [0; 0; PiStat{1}*v0 - eta1_smde(:,1)];
for k = 2:numel(t1)
    e_as1(:,k) = Ecl * e_as1(:,k-1);
    e_sm1(:,k) = Ecl * e_sm1(:,k-1);
end
e_as2 = zeros(14, numel(t2)-1);
e_sm2 = zeros(14, numel(t2)-1);
e2_as_init = e_as1(:,end) + [0; 0; (PiStat{2} - PiStat{3}) * vAt300];
e2_sm_init = e_sm1(:,end) + [0; 0; eta1_smde(:,end) - Pi2_D(:,:,1) * vAt300];
eTmpA = e2_as_init; eTmpS = e2_sm_init;
for k = 2:numel(t2)
    eTmpA = Ecl * eTmpA; e_as2(:,k-1) = eTmpA;
    eTmpS = Ecl * eTmpS; e_sm2(:,k-1) = eTmpS;
end
tPost = [t1, t2(2:end)];
e_as2_full = [e2_as_init, e_as2];
e_sm2_full = [e2_sm_init, e_sm2];
e_as_all = [e_as1, e_as2];
e_sm_all = [e_sm1, e_sm2];
ey_as1 = e_as1(1,:); ey_as2_full = e_as2_full(1,:);
ey_sm1 = e_sm1(1,:); ey_sm2_full = e_sm2_full(1,:);
du_as1 = -K_lqr * e_as1; du_as2_full = -K_lqr * e_as2_full;
du_sm1 = -K_lqr * e_sm1; du_sm2_full = -K_lqr * e_sm2_full;
max_ey_as = max([abs(ey_as1), abs(ey_as2_full)]);
max_du_as = max([abs(du_as1), abs(du_as2_full)]);
max_ey_sm = max([abs(ey_sm1), abs(ey_sm2_full)]);
max_du_sm = max([abs(du_sm1), abs(du_sm2_full)]);
ey_as_cl = e_as_all(1,:); ey_sm_cl = e_sm_all(1,:);
du_as_cl = -K_lqr * e_as_all; du_sm_cl = -K_lqr * e_sm_all;
eta_as_cl = [eta1_as, eta2_as] + e_as_all(3:14,:);
eta_sm_cl = [eta1_smde, eta2_smde] + e_sm_all(3:14,:);
E_as_cl = computeModalEnergy(eta_as_cl, w, mm);
E_sm_cl = computeModalEnergy(eta_sm_cl, w, mm);
intE_as_cl = trapz(tPost, E_as_cl);
intE_sm_cl = trapz(tPost, E_sm_cl);
intDu2_as = trapz(t1, du_as1.^2) + trapz(t2, du_as2_full.^2);
intDu2_sm = trapz(t1, du_sm1.^2) + trapz(t2, du_sm2_full.^2);

% Nominal feedforward input peak over [0,600] (including t=300+)
u_ff1 = zeros(1, numel(t1));
for k = 1:numel(t1), u_ff1(k) = ([-nus(2)^2, 0] * expm(S{2}*t1(k)) * v0); end
u_ff2_full = zeros(1, numel(t2));
for k = 1:numel(t2), u_ff2_full(k) = ([-nus(3)^2, 0] * expm(S{3}*(t2(k)-300)) * vAt300); end
u_ff_max = max(abs([u_ff1, u_ff2_full]));

% 2% settling time of |e_y(t)| (rel. peak) after Switch 1 and Switch 2
idx1_ey = find(abs(ey_as1) > 0.02 * max(abs(ey_as1)), 1, 'last');
if isempty(idx1_ey), ts1_ey_as = 0; else, ts1_ey_as = t1(min(idx1_ey+1, numel(t1))); end
idx2_ey = find(abs(ey_as2_full) > 0.02 * max(abs(ey_as2_full)), 1, 'last');
if isempty(idx2_ey), ts2_ey_as = 0; else, ts2_ey_as = t2(min(idx2_ey+1, numel(t2))) - 300; end

% 2% settling time of ||e(t)||_2 after Switch 1 and Switch 2
en1_as = vecnorm(e_as1);
idx1 = find(en1_as > 0.02 * en1_as(1), 1, 'last');
if isempty(idx1), ts1_as = 0; else, ts1_as = t1(min(idx1+1, numel(t1))); end
en2_as = vecnorm(e_as2_full);
idx2 = find(en2_as > 0.02 * en2_as(1), 1, 'last');
if isempty(idx2), ts2_as = 0; else, ts2_as = t2(min(idx2+1, numel(t2))) - 300; end

% Independent ode113 cross-check on full 14-state AS error dynamics (Regime 1)
optsOde = odeset('RelTol', 1e-11, 'AbsTol', 1e-13);
[~, e1_ode] = ode113(@(~,y) Acl*y, t1, e_as1(:,1), optsOde);
odeCheckDiff = max(vecnorm(e1_ode.' - e_as1)) / max(vecnorm(e_as1));
fprintf('CL peak |u_ff| = %.6f | peak|du_fb|/|u_ff| = %.4f\n', u_ff_max, max_du_as / u_ff_max);
fprintf('CL AS  : max|e_y|=%.5e max|du_fb|=%.5e int(du^2)=%.5f ts1_ey=%.2fs ts2_ey=%.2fs ts1=%.2fs ts2=%.2fs E_pk=%.5e intE=%.5f\n', ...
    max_ey_as, max_du_as, intDu2_as, ts1_ey_as, ts2_ey_as, ts1_as, ts2_as, max(E_as_cl), intE_as_cl);
fprintf('CL AS  : du_fb(0+)=%.5e du_fb(300-)=%.5e du_fb(300+)=%.5e du_fb(300.05)=%.5e\n', ...
    du_as1(1), du_as1(end), du_as2_full(1), du_as2_full(2));
fprintf('CL SMDE: max|e_y|=%.2e max|du_fb|=%.2e int(du^2)=%.2e E_pk=%.5e intE=%.5f\n', ...
    max_ey_sm, max_du_sm, intDu2_sm, max(E_sm_cl), intE_sm_cl);
fprintf('CL ode113 cross-check rel. diff (Regime 1 AS) = %.2e\n', odeCheckDiff);

cl = struct('gammaE', gammaE, 'careRel', careRel, 'maxReAct', max(real(eig(Aa - Ba * Ka))), ...
    'normK', norm(K_lqr, 2), 'u_ff_max', u_ff_max, ...
    'tPost', tPost, 'ey_as', ey_as_cl, 'ey_sm', ey_sm_cl, ...
    'du_as', du_as_cl, 'du_sm', du_sm_cl, ...
    'ey_as1', ey_as1, 'ey_as2_full', ey_as2_full, ...
    'ey_sm1', ey_sm1, 'ey_sm2_full', ey_sm2_full, ...
    'du_as1', du_as1, 'du_as2_full', du_as2_full, ...
    'du_sm1', du_sm1, 'du_sm2_full', du_sm2_full, ...
    'max_ey_as', max_ey_as, 'max_du_as', max_du_as, ...
    'max_ey_sm', max_ey_sm, 'max_du_sm', max_du_sm, ...
    'eNorm_as1', en1_as, 'eNorm_as2', vecnorm(e_as2), ...
    'eNorm_sm1', vecnorm(e_sm1), 'eNorm_sm2', vecnorm(e_sm2), ...
    'eta_as_cl', eta_as_cl, 'eta_sm_cl', eta_sm_cl, ...
    'E_as_cl', E_as_cl, 'E_sm_cl', E_sm_cl, ...
    'intE_as_cl', intE_as_cl, 'intE_sm_cl', intE_sm_cl, ...
    'intDu2_as', intDu2_as, 'intDu2_sm', intDu2_sm, ...
    'ts1_ey_as', ts1_ey_as, 'ts2_ey_as', ts2_ey_as, ...
    'ts1_as', ts1_as, 'ts2_as', ts2_as, 'odeCheckDiff', odeCheckDiff, ...
    'mode2_max', max(max(abs(eta_as_cl(3:4,:)))));

results.exp5 = struct('tAll', tAll, 't1', t1, 't2', t2, ...
    'etaAll_smde', etaAll_smde, 'etaAll_as', etaAll_as, ...
    'E_smde', E_smde, 'E_as', E_as, ...
    'Ee1', computeModalEnergy(eta1_smde - eta1_as, w, mm), ...
    'Ee2', computeModalEnergy(eta2_smde - eta2_as, w, mm), ...
    'intE_smde', intE_smde, 'intE_as', intE_as, ...
    'jump1_as', jump1_as, 'jump2_as', jump2_as, ...
    'jump1_smde', jump1_smde, 'jump2_smde', jump2_smde, ...
    'mOld1', mOld1, 'mD1', mD1, 'mB1', mB1, 'mT1', mT1, 'mSyl1', mSyl1, 'mD2', mD2, 'mB2', mB2, 'mBdf1', mBdf1, ...
    'tsD', tsD, 'tsB', tsB, 'tsT', tsT, 'tsS', tsS, ...
    'rfd1_D', rfd1_D, 'rfd1_B', rfd1_B, 'rfd1_T', rfd1_T, 'rfd2_D', rfd2_D, 'rfd2_B', rfd2_B, 'rfd1_bdf', rfd1_bdf, ...
    'cl', cl);

% 2. Run EBA-exp properly on 100x80 and 200x160
fprintf('\n=== 2. EBA-exp baseline on 100x80 & 200x160 ===\n');
for si = 1:2
    l = [100, 200]; m = [80, 160];
    ll = l(si); mm_ = m(si);
    r = (1:ll).'; c = (1:mm_).';
    E = [sin(r), cos(sqrt(2)*r)] / sqrt(ll);
    F = [cos(c/2), sin(sqrt(3)*c)] / sqrt(mm_);
    prob = struct('A', -gallery('lehmer',ll), 'B', -gallery('minij',mm_), 'C', E*F.', ...
        'X0', zeros(ll,mm_), 't', 0:0.2:2, 'seriesTolerance', 1e-10, ...
        'ebaExpFactors', struct('E', E, 'F', F), ...
        'ebaExpOptions', struct('materializeOutput', true));
    [Xref, ~] = solveSylvesterExpm(prob);
    % Warmup + 3 reps
    [Xeba, ~] = solveEBAExp(prob);
    ts = zeros(3,1);
    for rep = 1:3
        t0 = tic; [Xeba, metaEba] = solveEBAExp(prob); ts(rep) = toc(t0);
    end
    if isstruct(Xeba)
        Xeba = materializeTrajectory(Xeba);
    end
    rfd = computeRFD(Xeba, Xref);
    fprintf('%dx%d eba_exp: med=%.4fs (mean=%.4f+-%.4f) RFD=%.2e\n', ll, mm_, median(ts), mean(ts), std(ts), rfd);
    results.exp1d{si}.eba_exp = struct('t_median', median(ts), 't_mean', mean(ts), 't_std', std(ts), 'rfd', rfd, 'ok', true);
end

% 3. Audit N1 (10x48 minij/BCSSTK01) -- load from package data/ directory
fprintf('\n=== 3. Audit N1 (10x48 minij/BCSSTK01) ===\n');
directMtx = fullfile(mtxDir, 'bcsstk01.mtx');
mtxHit = '';
if exist(directMtx, 'file') == 2
    mtxHit = directMtx;
else
    f = dir(fullfile(root, '**', '*bcsstk01*.mtx'));
    if ~isempty(f)
        mtxHit = fullfile(f(1).folder, f(1).name);
    end
end
if ~isempty(mtxHit)
    B = -full(readMatrixMarket(mtxHit));
    A = -gallery('minij', 10);
    [VA, DA] = eig(A); [VB, DB] = eig(B);
    C = VA * eye(10, 48) * VB';
    probN1 = struct('A', A, 'B', B, 'C', C, 'X0', zeros(10,48), 't', 0:0.1:1, 'seriesTolerance', 1e-12);
    da = diag(DA); db = diag(DB); Ct = VA' * C * VB;
    Xeig = zeros(10, 48, numel(probN1.t));
    for k = 1:numel(probN1.t)
        Smat = da + db.';
        Xeig(:,:,k) = VA * (Ct .* (expm1(Smat * probN1.t(k)) ./ Smat)) * VB';
    end
    [X_Syl, mSyl] = solveSylvesterExpm(probN1);
    opts = struct('useFastShift', true, 'useExactRho', true, 'earlyStop', true);
    [X_Dbl, mDbl] = solveUnifiedCayleySMDE(probN1, 'doubling', opts);
    [X_Blk, mBlk] = solveUnifiedCayleySMDE(probN1, 'block', opts);
    [X_Trm, mTrm] = solveUnifiedCayleySMDE(probN1, 'term', opts);
    [X_Adi, mAdi] = solveAdiExpm(probN1, struct('numShifts', 12, 'maxIter', 200));
    fprintf('N1 (10x48) cond(A)=%.2e, cond(B)=%.2e:\n', cond(A), cond(B));
    fprintf('  sylvester+expm : REN=%.2e res=%.2e t=%.4fs\n', computeREN(X_Syl, Xeig), mSyl.stationaryResidual, mSyl.t_total);
    fprintf('  doubling       : REN=%.2e res=%.2e t=%.4fs n=%d r=%d phi=%.6f\n', computeREN(X_Dbl, Xeig), mDbl.stationaryResidual, mDbl.t_total, mDbl.truncationOrder, mDbl.doublingSteps, mDbl.phi);
    fprintf('  block          : REN=%.2e res=%.2e t=%.4fs n=%d\n', computeREN(X_Blk, Xeig), mBlk.stationaryResidual, mBlk.t_total, mBlk.truncationOrder);
    fprintf('  term           : REN=%.2e res=%.2e t=%.4fs n=%d\n', computeREN(X_Trm, Xeig), mTrm.stationaryResidual, mTrm.t_total, mTrm.truncationOrder);
    fprintf('  adi(12)+expm   : REN=%.2e res=%.2e t=%.4fs it=%d\n', computeREN(X_Adi, Xeig), mAdi.stationaryResidual, mAdi.t_total, mAdi.iterations);
    results.exp4 = struct('found', true, 'mtx', mtxHit, 'condA', cond(A), 'condB', cond(B), ...
        'renSyl', computeREN(X_Syl, Xeig), 'resSyl', mSyl.stationaryResidual, ...
        'renDbl', computeREN(X_Dbl, Xeig), 'resDbl', mDbl.stationaryResidual, 'n', mDbl.truncationOrder, 'r', mDbl.doublingSteps, 'phi', mDbl.phi, ...
        'renBlk', computeREN(X_Blk, Xeig), 'resBlk', mBlk.stationaryResidual, ...
        'renTrm', computeREN(X_Trm, Xeig), 'resTrm', mTrm.stationaryResidual, ...
        'renAdi', computeREN(X_Adi, Xeig), 'resAdi', mAdi.stationaryResidual, 'itAdi', mAdi.iterations);
else
    fprintf('bcsstk01.mtx not found under package data/.\n');
end

% 4. Verify residual-guided doubling on Jordan-Strong & Jordan-Severe (exact n vs continued doubling)
fprintf('\n=== 4. Residual-guided Doubling on Strong Nonnormal Jordan ===\n');
l = 30; m = 24;
r_ = (1:l).'; c_ = (1:m).';
C = ([sin(r_), cos(sqrt(2)*r_)]/sqrt(l)) * ([cos(c_/2), sin(sqrt(3)*c_)]/sqrt(m)).';
for g = [1.0, 2.0, 3.0, 4.0]
    A = -diag(linspace(0.5, 4, l)) + g*diag(ones(l-1,1),1);
    B = -diag(linspace(0.6, 3, m)) + 0.8*g*diag(ones(m-1,1),1);
    prob = struct('A', A, 'B', B, 'C', C, 'X0', zeros(l,m), 't', 0:0.1:2, 'seriesTolerance', 1e-10);
    [Xref, ~] = solveSylvesterExpm(prob);
    [qS, phiS] = optimalJointCayleyShiftFast(A, B);
    Il=eye(l); Im=eye(m);
    dL=decomposition(qS*Il-A,'lu'); dR=decomposition(qS*Im-B,'lu');
    invL=dL\Il; invR=dR\Im;
    Ah=2*qS*invL-Il; Bh=2*qS*invR-Im; Ch=2*qS*(invL*C)*invR;
    X=Ch; Ak=Ah; Bk=Bh; nC=norm(C,'fro');
    bestRes=Inf; bestStep=0; bestX=X;
    for step = 1:10
        X = X + Ak * X * Bk;
        Ak = Ak * Ak; Bk = Bk * Bk;
        res = norm(A*X + X*B + C, 'fro') / nC;
        if res < bestRes, bestRes=res; bestStep=step; bestX=X; end
        if res < 1e-11, break; end
    end
    EA=expm(A*0.1); EB=expm(B*0.1);
    Xtraj=zeros(l,m,numel(prob.t)); Y=prob.X0-bestX;
    for k=2:numel(prob.t), Y=EA*Y*EB; Xtraj(:,:,k)=Y+bestX; end
    fprintf('Jordan g=%.1f: q*=%.4f phi=%.4f best_step=%d (vs spec r=4..5) res=%.2e RFD=%.2e\n', ...
        g, qS, phiS, bestStep, bestRes, computeRFD(Xtraj, Xref));
end

if standaloneMode
    outPath = fullfile(resultsDir, 'r3_supplements_standalone.mat');
    save(outPath, 'results', '-v7.3');
    fprintf('\nSaved standalone results to %s\n', outPath);
else
    save(resPath, 'results', '-v7.3');
    fprintf('\nSaved updated r3_results.mat\n');
end
end

function E = computeModalEnergy(eta, w, mm)
E = zeros(1, size(eta, 2));
for i = 1:6
    E = E + 0.5 * mm(i) * (eta(2*i,:).^2 + (w(i)^2) * eta(2*i-1,:).^2);
end
end

function rfd = computeRFD(X, Xref)
rfd = 0;
for k = 1:size(X, 3)
    d = norm(X(:,:,k) - Xref(:,:,k), 'fro') / max(norm(Xref(:,:,k), 'fro'), eps);
    if d > rfd, rfd = d; end
end
end

function ren = computeREN(X, Xref)
ren = 0;
for k = 2:size(X, 3)
    d = norm(X(:,:,k) - Xref(:,:,k), 2) / max(norm(Xref(:,:,k), 2), eps);
    if d > ren, ren = d; end
end
end

function [P, K, resRel] = solveCAREBalanced(A, B, Q, R)
% Solve continuous-time algebraic Riccati equation via balanced Hamiltonian Schur.
n = size(A, 1);
H = [A, -B * (R \ B'); -Q, -A'];
[D, Hb] = balance(H);
[U, T] = schur(Hb, 'real');
[Us, ~] = ordschur(U, T, 'lhp');
V = D * Us(:, 1:n);
P = real(V(n+1:2*n, :) / V(1:n, :));
P = 0.5 * (P + P');
K = R \ (B' * P);
res = A' * P + P * A - P * B * (R \ B') * P + Q;
resRel = norm(res, 'fro') / max([norm(Q, 'fro'), norm(A' * P, 'fro'), norm(P * B * (R \ B') * P, 'fro'), eps]);
end
