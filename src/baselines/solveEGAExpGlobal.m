function [trajectory, meta] = solveEGAExpGlobal(problem)
%SOLVEEGAEXPGLOBAL EGA-exp using the extended global Arnoldi Algorithm 2.

totalTimer = tic;
[A, B, C, X0, times, E, F, options] = validateProblem(problem);
if any(X0(:) ~= 0)
    error("revision:EGAExpOutOfScope", "NONZERO_INITIAL_VALUE_NOT_IMPLEMENTED");
end

basisTimer = tic;
left = buildEGABasis(A, E, options.maxSteps, options.breakdownTolerance);
right = buildEGABasis(B.', F, options.maxSteps, options.breakdownTolerance);
basisSeconds = toc(basisTimer);

stepCount = min(numel(left.blocks), numel(right.blocks));
if stepCount < 1
    error("revision:EGAExpBreakdown", "No paired EGA blocks were generated.");
end

lastTrajectory = [];
lastResidual = Inf;
lastTA = [];
lastTBt = [];
lastY = [];
lastStep = 0;
residualHistory = nan(1, stepCount);
for step = 1:stepCount
    V = concatenateBlocks(left.blocks(1:step));
    W = concatenateBlocks(right.blocks(1:step));
    blockCount = 2 * step;
    TA = projectedOperator(A, V, size(E, 2), blockCount);
    TBt = projectedOperator(B.', W, size(F, 2), blockCount);
    e = [left.initialCoefficient; zeros(blockCount - 2, 1)];
    f = [right.initialCoefficient; zeros(blockCount - 2, 1)];
    forcing = e * f.';
    Ystar = sylvester(TA, TBt.', -forcing);
    [candidate, residual] = reconstructTrajectory(A, B, C, V, W, ...
        TA, TBt, Ystar, forcing, times, size(E, 2));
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
        lastResidual = Inf;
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
            "leftBasisDimension", 2 * lastStep * size(E, 2), ...
            "rightBasisDimension", 2 * lastStep * size(F, 2), ...
            "iterationOrBasisDimension", 2 * lastStep, ...
            "basisSeconds", basisSeconds, ...
            "totalSeconds", toc(totalTimer), ...
            "outputRepresentation", "full", ...
            "outputBytesNative", numericBytes(lastTrajectory), ...
            "projectedLeftDimension", size(lastTA, 1), ...
            "projectedRightDimension", size(lastTBt, 1), ...
            "reducedSteadyState", lastY, ...
            "residualHistory", residualHistory, ...
            "leftOrthogonalityDefect", basisOrthogonalityDefect(left.blocks, size(E, 2)), ...
            "rightOrthogonalityDefect", basisOrthogonalityDefect(right.blocks, size(F, 2)));
        return
    end
end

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
    "leftBasisDimension", 2 * lastStep * size(E, 2), ...
    "rightBasisDimension", 2 * lastStep * size(F, 2), ...
    "iterationOrBasisDimension", 2 * lastStep, ...
    "basisSeconds", basisSeconds, ...
    "totalSeconds", toc(totalTimer), ...
    "outputRepresentation", "full", ...
    "outputBytesNative", numericBytes(trajectory), ...
    "projectedLeftDimension", size(lastTA, 1), ...
    "projectedRightDimension", size(lastTBt, 1), ...
    "reducedSteadyState", lastY, ...
    "residualHistory", residualHistory, ...
    "leftOrthogonalityDefect", basisOrthogonalityDefect(left.blocks, size(E, 2)), ...
    "rightOrthogonalityDefect", basisOrthogonalityDefect(right.blocks, size(F, 2)));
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

function state = buildEGABasis(M, R, maxSteps, breakdownTolerance)
s = size(R, 2);
inverseBlock = M \ R;
[first, omega] = globalQR([R, inverseBlock], s, breakdownTolerance);
if isempty(first)
    error("revision:EGAExpBreakdown", "Initial global QR breakdown.");
end
blocks = cell(1, maxSteps);
blocks{1} = first;
for j = 1:(maxSteps - 1)
    current = blocks{j};
    currentForward = current(:, 1:s);
    currentInverse = current(:, s + 1:2*s);
    candidate = [M * currentForward, M \ currentInverse];
    for pass = 1:2
        for i = 1:j
            H = globalInner(blocks{i}, candidate, s);
            candidate = candidate - blocks{i} * kron(H, eye(s));
        end
    end
    [nextBlock, ~] = globalQR(candidate, s, breakdownTolerance);
    if isempty(nextBlock)
        break
    end
    blocks{j + 1} = nextBlock;
end
blocks = blocks(~cellfun(@isempty, blocks));
state = struct("blocks", {blocks}, "initialCoefficient", omega(:, 1));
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
G = zeros(p, q, "like", U);
for i = 1:p
    Ui = U(:, (i-1)*s + (1:s));
    for j = 1:q
        Vj = V(:, (j-1)*s + (1:s));
        G(i, j) = sum(Ui .* Vj, "all");
    end
end
end

function V = concatenateBlocks(blocks)
V = [];
for i = 1:numel(blocks)
    V = [V, blocks{i}]; %#ok<AGROW>
end
end

function H = projectedOperator(M, V, s, blockCount)
H = globalInner(V, M * V, s);
if size(H, 1) ~= blockCount
    error("revision:EGAExpInternal", "Projected dimension mismatch.");
end
end

function [trajectory, maxResidual] = reconstructTrajectory(A, B, C, V, W, ...
        TA, TBt, Ystar, forcing, times, s)
trajectory = zeros(size(A, 1), size(B, 1), numel(times));
maxResidual = 0;
for k = 1:numel(times)
    EA = expm(TA * times(k));
    EB = expm(TBt * times(k));
    Y = Ystar - EA * Ystar * EB.';
    Ydot = TA * Y + Y * TBt.' + forcing;
    X = assemble(V, W, Y, s);
    Xdot = assemble(V, W, Ydot, s);
    trajectory(:, :, k) = X;
    residual = Xdot - A * X - X * B - C;
    maxResidual = max(maxResidual, norm(residual, "fro") / max(norm(C, "fro"), eps));
end
end

function X = assemble(V, W, Y, s)
leftBlocks = size(V, 2) / s;
rightBlocks = size(W, 2) / s;
X = zeros(size(V, 1), size(W, 1), "like", Y);
for i = 1:leftBlocks
    Vi = V(:, (i-1)*s + (1:s));
    for j = 1:rightBlocks
        Wj = W(:, (j-1)*s + (1:s));
        X = X + Vi * (Y(i, j) * Wj.');
    end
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
