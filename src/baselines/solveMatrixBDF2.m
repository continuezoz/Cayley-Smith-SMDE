function [trajectory, meta] = solveMatrixBDF2(problem, nSub)
%SOLVEMATRIXBDF2 Matrix-form BDF2 with precomputed Schur decompositions.
%   Requires only O(l^2 + m^2 + l*m) memory (NOT O(l^2*m^2) Kronecker!).
%   nSub: number of internal substeps per output interval (default 1).

if nargin < 2 || isempty(nSub), nSub = 1; end

tStart = tic;
A = problem.A; B = problem.B; C = problem.C;
[l, m] = size(problem.X0);
numTimes = numel(problem.t);
trajectory = zeros(l, m, numTimes, "like", problem.X0);
trajectory(:, :, 1) = problem.X0;
if numTimes == 1
    meta = struct("mode", "matrix-bdf2", "nSub", nSub, "t_total", toc(tStart));
    return;
end

dtOut = problem.t(2) - problem.t(1);
h = dtOut / nSub;
nSteps = (numTimes - 1) * nSub;

% Precompute real Schur forms once: A = QA*TA*QA', B = QB*TB*QB'
t0 = tic;
[QA, TA] = schur(A, 'real');
[QB, TB] = schur(B, 'real');
Ct = QA' * C * QB;
tSchur = toc(t0);

t0 = tic;
Il = eye(l, "like", A);
Im = eye(m, "like", B);
Xprev2 = QA' * problem.X0 * QB;

% Step 1: Backward Euler startup (I - h*TA) X1 + X1 (-h*TB) = X0 + h*Ct
Xprev1 = sylvester(Il - h * TA, -h * TB, Xprev2 + h * Ct);
if nSub == 1
    trajectory(:, :, 2) = QA * Xprev1 * QB';
end

% Remaining steps: BDF2 with precomputed upper quasi-triangular matrices
% (1.5*I - h*TA) Xk + Xk (-h*TB) = 2*X_{k-1} - 0.5*X_{k-2} + h*Ct
M1 = 1.5 * Il - h * TA;
M2 = -h * TB;
hCt = h * Ct;

for s = 2:nSteps
    rhs = 2 * Xprev1 - 0.5 * Xprev2 + hCt;
    Xcur = sylvester(M1, M2, rhs);
    Xprev2 = Xprev1;
    Xprev1 = Xcur;
    if mod(s, nSub) == 0
        outIdx = s / nSub + 1;
        trajectory(:, :, outIdx) = QA * Xcur * QB';
    end
end
tStep = toc(t0);
tTotal = toc(tStart);

meta = struct( ...
    "mode", "matrix-bdf2", "nSub", nSub, "h", h, "nSteps", nSteps, ...
    "t_schur", tSchur, "t_step", tStep, "t_total", tTotal);
end
