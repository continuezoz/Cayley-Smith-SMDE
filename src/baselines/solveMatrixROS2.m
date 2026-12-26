function [trajectory, meta] = solveMatrixROS2(problem, nSub)
%SOLVEMATRIXROS2 Matrix-form L-stable 2-stage Rosenbrock (ROS2) solver.
%   Standard Verwer et al. (1999) L-stable order-2 scheme with
%   gamma = 1 - 1/sqrt(2), using precomputed real Schur decompositions so
%   memory is O(l^2 + m^2 + l*m) (NOT O(l^2*m^2) Kronecker!).

if nargin < 2 || isempty(nSub), nSub = 1; end

tStart = tic;
A = problem.A; B = problem.B; C = problem.C;
[l, m] = size(problem.X0);
numTimes = numel(problem.t);
trajectory = zeros(l, m, numTimes, "like", problem.X0);
trajectory(:, :, 1) = problem.X0;
if numTimes == 1
    meta = struct("mode", "matrix-ros2", "nSub", nSub, "t_total", toc(tStart));
    return;
end

dtOut = problem.t(2) - problem.t(1);
h = dtOut / nSub;
nSteps = (numTimes - 1) * nSub;
gam = 1 - 1 / sqrt(2);

t0 = tic;
[QA, TA] = schur(A, 'real');
[QB, TB] = schur(B, 'real');
Ct = QA' * C * QB;
tSchur = toc(t0);

t0 = tic;
Il = eye(l, "like", A);
% Linear stage matrix: (I - gam*h*TA) K + K (-gam*h*TB) = rhs
M1 = Il - gam * h * TA;
M2 = -gam * h * TB;
X = QA' * problem.X0 * QB;

for s = 1:nSteps
    F0 = TA * X + X * TB + Ct;
    K1 = sylvester(M1, M2, h * F0);
    Xtrial = X + K1;
    F1 = TA * Xtrial + Xtrial * TB + Ct;
    K2 = sylvester(M1, M2, h * F1 - 2 * K1);
    X = X + 1.5 * K1 + 0.5 * K2;
    if mod(s, nSub) == 0
        outIdx = s / nSub + 1;
        trajectory(:, :, outIdx) = QA * X * QB';
    end
end
tStep = toc(t0);
tTotal = toc(tStart);

meta = struct( ...
    "mode", "matrix-ros2", "nSub", nSub, "h", h, "nSteps", nSteps, ...
    "t_schur", tSchur, "t_step", tStep, "t_total", tTotal);
end
