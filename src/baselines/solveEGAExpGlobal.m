function [trajectory, meta] = solveEGAExpGlobal(problem)
%SOLVEEGAEXPGLOBAL EGA-exp using the extended global Arnoldi Algorithm 2.

totalTimer = tic;
[A, B, C, X0, times, E, F, options] = validateProblem(problem);
if any(X0(:) ~= 0)
    error("revision:EGAExpOutOfScope", "NONZERO_INITIAL_VALUE_NOT_IMPLEMENTED");
end

basisTimer = tic;
sLeft = size(E, 2);
sRight = size(F, 2);
dA = decomposition(A, "lu");
dBt = decomposition(B.', "lu");
[leftFirst, leftOmega] = initEGABasis(A, dA, E, options.breakdownTolerance);
[rightFirst, rightOmega] = initEGABasis(B.', dBt, F, options.breakdownTolerance);
basisSeconds = toc(basisTimer);

if isempty(leftFirst) || isempty(rightFirst)
    error("revision:EGAExpBreakdown", "No paired EGA blocks were generated.");
end

maxSteps = options.maxSteps;
leftBlocks = cell(1, maxSteps);
rightBlocks = cell(1, maxSteps);
leftBlocks{1} = leftFirst;
rightBlocks{1} = rightFirst;
leftInitCoeff = leftOmega(:, 1);
rightInitCoeff = rightOmega(:, 1);

% Preallocate basis and operator-product storage for incremental growth.
l = size(A, 1);
m = size(B, 1);
V = zeros(l, 2 * maxSteps * sLeft, "like", leftFirst);
W = zeros(m, 2 * maxSteps * sRight, "like", rightFirst);
AV = zeros(l, 2 * maxSteps * sLeft, "like", leftFirst);
BtW = zeros(m, 2 * maxSteps * sRight, "like", rightFirst);
wLeft = 2 * sLeft;
wRight = 2 * sRight;
basisTimer = tic;
V(:, 1:wLeft) = leftFirst;
W(:, 1:wRight) = rightFirst;
AV(:, 1:wLeft) = A * leftFirst;
BtW(:, 1:wRight) = B.' * rightFirst;
basisSeconds = basisSeconds + toc(basisTimer);

lastTrajectory = [];
lastResidual = Inf;
lastTA = [];
lastTBt = [];
lastY = [];
lastStep = 0;
residualHistory = nan(1, maxSteps);
for step = 1:maxSteps
    if step > 1
        basisTimer = tic;
        nextLeft = extendEGABasis(A, dA, leftBlocks, step - 1, sLeft, options.breakdownTolerance);
        if isempty(nextLeft)
            basisSeconds = basisSeconds + toc(basisTimer);
            break
        end
        nextRight = extendEGABasis(B.', dBt, rightBlocks, step - 1, sRight, options.breakdownTolerance);
        if isempty(nextRight)
            basisSeconds = basisSeconds + toc(basisTimer);
            break
        end
        leftBlocks{step} = nextLeft;
        rightBlocks{step} = nextRight;
        cL = (step - 1) * wLeft + (1:wLeft);
        cR = (step - 1) * wRight + (1:wRight);
        V(:, cL) = nextLeft;
        W(:, cR) = nextRight;
        AV(:, cL) = A * nextLeft;
        BtW(:, cR) = B.' * nextRight;
        basisSeconds = basisSeconds + toc(basisTimer);
    end

    colL = 1:(step * wLeft);
    colR = 1:(step * wRight);
    Vcur = V(:, colL);
    Wcur = W(:, colR);
    blockCount = 2 * step;
    TA = globalInner(Vcur, AV(:, colL), sLeft);
    TBt = globalInner(Wcur, BtW(:, colR), sRight);
    if size(TA, 1) ~= blockCount || size(TBt, 1) ~= blockCount
        error("revision:EGAExpInternal", "Projected dimension mismatch.");
    end
    e = [leftInitCoeff; zeros(blockCount - 2, 1)];
    f = [rightInitCoeff; zeros(blockCount - 2, 1)];
    forcing = e * f.';
    Ystar = sylvester(TA, TBt.', -forcing);
    [candidate, residual] = reconstructTrajectory(A, B, C, Vcur, Wcur, ...
        TA, TBt, Ystar, forcing, times, sLeft);
    residualHistory(step) = residual;
    lastTrajectory = candidate;
    lastResidual = residual;
    lastTA = TA;
    lastTBt = TBt;
    lastY = Ystar;
    lastStep = step;
    if residual <= options.residualTolerance
        break
    end
    if toc(totalTimer) > options.maxWallTime
        residualHistory = residualHistory(1:lastStep);
        leftUsed = leftBlocks(1:lastStep);
        rightUsed = rightBlocks(1:lastStep);
        trajectory = lastTrajectory;
        meta = struct( ...
            "method", "EGA-exp-global", ...
            "exitCategory", "TLE", ...
            "failureReason", "WALL_TIME_LIMIT_EXCEEDED", ...
            "converged", false, ...
            "residualTolerance", options.residualTolerance, ...
            "maxResidualRelative", residual, ...
            "stoppingResidual", residual, ...
            "stationaryResidual", NaN, ...
            "arnoldiSteps", lastStep, ...
            "leftBasisDimension", 2 * lastStep * sLeft, ...
            "rightBasisDimension", 2 * lastStep * sRight, ...
            "iterationOrBasisDimension", 2 * lastStep, ...
            "basisSeconds", basisSeconds, ...
            "totalSeconds", toc(totalTimer), ...
            "outputRepresentation", "full", ...
            "outputBytesNative", numericBytes(lastTrajectory), ...
            "projectedLeftDimension", size(lastTA, 1), ...
            "projectedRightDimension", size(lastTBt, 1), ...
            "reducedSteadyState", lastY, ...
            "residualHistory", residualHistory, ...
            "leftOrthogonalityDefect", basisOrthogonalityDefect(leftUsed, sLeft), ...
            "rightOrthogonalityDefect", basisOrthogonalityDefect(rightUsed, sRight));
        return
    end
end

residualHistory = residualHistory(1:lastStep);
leftUsed = leftBlocks(1:lastStep);
rightUsed = rightBlocks(1:lastStep);
ok = lastResidual <= options.residualTolerance;
trajectory = lastTrajectory;
meta = struct( ...
    "method", "EGA-exp-global", ...
    "exitCategory", ternary(ok, "OK", "NONCONVERGENCE"), ...
    "failureReason", ternary(ok, "", "MAX_BASIS_RESIDUAL_ABOVE_TOL"), ...
    "converged", ok, ...
    "residualTolerance", options.residualTolerance, ...
    "maxResidualRelative", lastResidual, ...
    "stoppingResidual", lastResidual, ...
    "stationaryResidual", NaN, ...
    "arnoldiSteps", lastStep, ...
    "leftBasisDimension", 2 * lastStep * sLeft, ...
    "rightBasisDimension", 2 * lastStep * sRight, ...
    "iterationOrBasisDimension", 2 * lastStep, ...
    "basisSeconds", basisSeconds, ...
    "totalSeconds", toc(totalTimer), ...
    "outputRepresentation", "full", ...
    "outputBytesNative", numericBytes(trajectory), ...
    "projectedLeftDimension", size(lastTA, 1), ...
    "projectedRightDimension", size(lastTBt, 1), ...
    "reducedSteadyState", lastY, ...
    "residualHistory", residualHistory, ...
    "leftOrthogonalityDefect", basisOrthogonalityDefect(leftUsed, sLeft), ...
    "rightOrthogonalityDefect", basisOrthogonalityDefect(rightUsed, sRight));
end

function [A, B, C, X0, times, E, F, options] = validateProblem(problem)
required = ["A", "B", "C", "X0", "t", "ebaExpFactors"];
for name = required
    if ~isfield(problem, name)
        error("revision:EGAExpInvalidProblem", "Missing problem field: %s", name);
    end
end
A = problem.A; B = problem.B; C = problem.C; X0 = problem.X0;
times = problem.t(:).'; E = problem.ebaExpFactors.E; F = problem.ebaExpFactors.F;
if size(C, 1) ~= size(A, 1) || size(C, 2) ~= size(B, 1) || ...
        size(E, 1) ~= size(A, 1) || size(F, 1) ~= size(B, 1) || ...
        size(E, 2) ~= size(F, 2) || size(E, 2) < 1
    error("revision:EGAExpInvalidProblem", "Incompatible dimensions or factors.");
end
factorResidual = norm(C - E * F.', "fro") / max(norm(C, "fro"), eps);
if factorResidual > 1e-10
    error("revision:EGAExpInvalidProblem", "Low-rank factors do not reproduce C.");
end
options = struct("maxSteps", 50, "residualTolerance", 1e-10, ...
    "breakdownTolerance", 100 * eps, "maxWallTime", Inf);
if isfield(problem, "egaExpOptions")
    supplied = problem.egaExpOptions;
    for name = string(fieldnames(supplied)).'
        if ~isfield(options, name)
            error("revision:EGAExpInvalidOption", "Unknown option: %s", name);
        end
        options.(name) = supplied.(name);
    end
end
if ~isscalar(options.maxSteps) || options.maxSteps < 1 || options.maxSteps ~= fix(options.maxSteps)
    error("revision:EGAExpInvalidOption", "maxSteps must be a positive integer.");
end
if ~isscalar(options.residualTolerance) || options.residualTolerance <= 0
    error("revision:EGAExpInvalidOption", "residualTolerance must be positive.");
end
if ~isscalar(options.maxWallTime) || options.maxWallTime <= 0
    error("revision:EGAExpInvalidOption", "maxWallTime must be positive.");
end
end

function [first, omega] = initEGABasis(~, dM, R, breakdownTolerance)
s = size(R, 2);
inverseBlock = dM \ R;
[first, omega] = globalQR([R, inverseBlock], s, breakdownTolerance);
end

function nextBlock = extendEGABasis(M, dM, blocks, j, s, breakdownTolerance)
current = blocks{j};
currentForward = current(:, 1:s);
currentInverse = current(:, s + 1:2*s);
candidate = [M * currentForward, dM \ currentInverse];
for pass = 1:2
    for i = 1:j
        H = globalInner(blocks{i}, candidate, s);
        candidate = candidate - blocks{i} * kron(H, eye(s));
    end
end
[nextBlock, ~] = globalQR(candidate, s, breakdownTolerance);
end

function [Q, R] = globalQR(U, s, breakdownTolerance)
G = globalInner(U, U, s);
G = (G + G.') / 2;
if any(~isfinite(G(:))) || min(eig(G)) <= breakdownTolerance
    Q = []; R = [];
    return
end
R = chol(G, "upper");
Q = U / kron(R, eye(s));
if norm(globalInner(Q, Q, s) - eye(size(G)), "fro") > 1e-8
    Q = []; R = [];
end
end

function G = globalInner(U, V, s)
p = size(U, 2) / s;
q = size(V, 2) / s;
G = reshape(U, size(U, 1) * s, p).' * reshape(V, size(V, 1) * s, q);
end

function V = concatenateBlocks(blocks)
V = [];
for i = 1:numel(blocks)
    V = [V, blocks{i}]; %#ok<AGROW>
end
end

function [trajectory, maxResidual] = reconstructTrajectory(A, B, C, V, W, ...
        TA, TBt, Ystar, forcing, times, s)
trajectory = zeros(size(A, 1), size(B, 1), numel(times));
maxResidual = 0;
normC = max(norm(C, "fro"), eps);
for k = 1:numel(times)
    EA = expm(TA * times(k));
    EB = expm(TBt * times(k));
    Y = Ystar - EA * Ystar * EB.';
    Ydot = TA * Y + Y * TBt.' + forcing;
    X = assemble(V, W, Y, s);
    Xdot = assemble(V, W, Ydot, s);
    trajectory(:, :, k) = X;
    residual = Xdot - A * X - X * B - C;
    maxResidual = max(maxResidual, norm(residual, "fro") / normC);
end
end

function X = assemble(V, W, Y, s)
K = kron(Y, eye(s, "like", Y));
if size(V, 1) >= size(W, 1)
    X = V * (K * W.');
else
    X = (V * K) * W.';
end
end

function defect = basisOrthogonalityDefect(blocks, s)
if isempty(blocks)
    defect = NaN;
    return
end
V = concatenateBlocks(blocks);
defect = norm(globalInner(V, V, s) - eye(size(V, 2) / s), "fro");
end

function value = numericBytes(x)
info = whos("x");
value = info.bytes;
end

function value = ternary(condition, trueValue, falseValue)
if condition, value = trueValue; else, value = falseValue; end
end
