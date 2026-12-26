function [trajectory, meta] = solveEBAExp(problem)
%SOLVEEBAEXP Extended block Arnoldi exponential-integral method.

totalTimer = tic;
preprocessTimer = tic;
[A, B, C, X0, times] = validateProblem(problem);
options = parseOptions(problem);
if any(X0(:) ~= 0)
    error("revision:EBAExpOutOfScope", "NONZERO_INITIAL_VALUE_NOT_IMPLEMENTED");
end
[E, F, factorResidual] = validateFactors(problem, C, options);
preprocessSeconds = toc(preprocessTimer);

decompositionTimer = tic;
try
    solveA = decomposition(A, "lu");
    solveBT = decomposition(B.', "lu");
catch exception
    error("revision:EBAExpSingularShift", ...
        "Coefficient decomposition failed: %s", exception.message);
end
decompositionSeconds = toc(decompositionTimer);

meta = initialMetadata(options);
meta.preprocessSeconds = preprocessSeconds + decompositionSeconds;
meta.decompositionSeconds = decompositionSeconds;
meta.factorResidual = factorResidual;
meta.forcingRank = size(E, 2);
meta.extendedBlockWidth = 2 * size(E, 2);

[leftState, elapsed, solveResidual] = initializeEBA(A, E, solveA, options, "A");
meta.inverseSolveSeconds = meta.inverseSolveSeconds + elapsed;
meta.maximumInverseSolveResidual = max(meta.maximumInverseSolveResidual, solveResidual);
meta.maximumInverseSolveResidualLeft = max(meta.maximumInverseSolveResidualLeft, solveResidual);
[rightState, elapsed, solveResidual] = initializeEBA(B.', F, solveBT, options, "B_transpose");
meta.inverseSolveSeconds = meta.inverseSolveSeconds + elapsed;
meta.maximumInverseSolveResidual = max(meta.maximumInverseSolveResidual, solveResidual);
meta.maximumInverseSolveResidualRight = max(meta.maximumInverseSolveResidualRight, solveResidual);
meta.startingBlockRank = meta.extendedBlockWidth;

lastProjectedTrajectory = {};
lastTA = [];
lastTB = [];
lastEm = [];
lastFm = [];
for step = 1:options.maxArnoldiSteps
    [leftState, basisSeconds, inverseSeconds, solveResidual] = ...
        advanceEBA(leftState, solveA, options, "A");
    meta.basisSeconds = meta.basisSeconds + basisSeconds;
    meta.inverseSolveSeconds = meta.inverseSolveSeconds + inverseSeconds;
    meta.maximumInverseSolveResidual = max(meta.maximumInverseSolveResidual, solveResidual);
    meta.maximumInverseSolveResidualLeft = max(meta.maximumInverseSolveResidualLeft, solveResidual);

    [rightState, basisSeconds, inverseSeconds, solveResidual] = ...
        advanceEBA(rightState, solveBT, options, "B_transpose");
    meta.basisSeconds = meta.basisSeconds + basisSeconds;
    meta.inverseSolveSeconds = meta.inverseSolveSeconds + inverseSeconds;
    meta.maximumInverseSolveResidual = max(meta.maximumInverseSolveResidual, solveResidual);
    meta.maximumInverseSolveResidualRight = max(meta.maximumInverseSolveResidualRight, solveResidual);

    leftPartialDeflation = leftState.nextRank > 0 && ...
        leftState.nextRank < leftState.blockWidth;
    rightPartialDeflation = rightState.nextRank > 0 && ...
        rightState.nextRank < rightState.blockWidth;
    leftCompleteBreakdown = leftState.nextRank == 0;
    rightCompleteBreakdown = rightState.nextRank == 0;
    rankEvent = leftPartialDeflation || rightPartialDeflation || ...
        leftCompleteBreakdown || rightCompleteBreakdown;
    checkNow = mod(step, options.checkInterval) == 0 || rankEvent || ...
        step == options.maxArnoldiSteps;

    if checkNow
        projectionTimer = tic;
        TA = leftState.V.' * leftState.MV;
        TB = rightState.V.' * rightState.MV;
        Em = leftState.V.' * E;
        Fm = rightState.V.' * F;
        meta.projectedOperatorSeconds = meta.projectedOperatorSeconds + toc(projectionTimer);

        quadratureTimer = tic;
        projectedTrajectory = projectedIntegrals(TA, TB, Em, Fm, times, options);
        meta.quadratureSeconds = meta.quadratureSeconds + toc(quadratureTimer);

        residualTimer = tic;
        [residualFrobenius, residualTwoNorm, residualRelative, explicitResidual, ...
            residualLeftFrobenius, residualRightFrobenius] = ...
            evaluateResiduals(A, B, C, leftState, rightState, TA, TB, ...
            Em, Fm, projectedTrajectory, options.auditExplicitResidual);
        meta.residualSeconds = meta.residualSeconds + toc(residualTimer);
        meta = updateCheckMetadata(meta, leftState, rightState, step, ...
            residualFrobenius, residualTwoNorm, residualRelative, explicitResidual, ...
            residualLeftFrobenius, residualRightFrobenius, options);
        lastProjectedTrajectory = projectedTrajectory;
        lastTA = TA;
        lastTB = TB;
        lastEm = Em;
        lastFm = Fm;

        if options.auditExplicitResidual
            meta.projectedTrajectory = projectedTrajectory;
            meta.projectedOperatorA = TA;
            meta.projectedOperatorB = TB;
            meta.projectedForcingLeft = Em;
            meta.projectedForcingRight = Fm;
        end
        if meta.converged
            break
        end
        if leftPartialDeflation || rightPartialDeflation
            meta.exitCategory = "OUT_OF_SCOPE";
            meta.failureReason = "EBA_PARTIAL_DEFLATION_NOT_IMPLEMENTED";
            break
        end
        if leftCompleteBreakdown && rightCompleteBreakdown
            meta.exitCategory = "NONCONVERGENCE";
            meta.failureReason = "EBA_BREAKDOWN_RESIDUAL_ABOVE_TOL";
            break
        end
        if step == options.maxArnoldiSteps
            meta.exitCategory = "NONCONVERGENCE";
            meta.failureReason = "MAX_BASIS_RESIDUAL_ABOVE_TOL";
            break
        end
    end

    leftState = appendBlock(leftState);
    rightState = appendBlock(rightState);
end

if isempty(lastProjectedTrajectory)
    error("revision:EBAExpInternal", "EBA-exp ended without a residual check.");
end
if ~meta.converged && meta.failureReason == ""
    meta.exitCategory = "NONCONVERGENCE";
    meta.failureReason = "MAX_BASIS_RESIDUAL_ABOVE_TOL";
end

compressionTimer = tic;
factorized = factorizeTrajectory(X0, times, leftState.V, rightState.V, ...
    lastProjectedTrajectory, options);
meta.compressionSeconds = toc(compressionTimer);
meta.leftBasisDimension = size(leftState.V, 2);
meta.rightBasisDimension = size(rightState.V, 2);
meta.leftInvariantSubspaceReached = leftState.exhausted || leftState.nextRank == 0;
meta.rightInvariantSubspaceReached = rightState.exhausted || rightState.nextRank == 0;
meta.iterationOrBasisDimension = max(meta.leftBasisDimension, meta.rightBasisDimension);
meta.orthogonalityDefect = max(orthogonalityDefect(leftState.V), ...
    orthogonalityDefect(rightState.V));
meta.arnoldiRelationResidual = max(leftState.relationResidual, rightState.relationResidual);
meta.basisBytes = numericBytes(leftState.V) + numericBytes(leftState.MV) + ...
    numericBytes(rightState.V) + numericBytes(rightState.MV);
meta.reducedWorkspaceBytes = numericBytes(lastTA) + numericBytes(lastTB) + ...
    numericBytes(lastEm) + numericBytes(lastFm) + cellNumericBytes(lastProjectedTrajectory);
meta.outputBytesNative = factorTrajectoryBytes(factorized);
meta.outputBytesMaterializedEquivalent = materializedTrajectoryBytes(X0, numel(times));
meta.propagationSeconds = meta.quadratureSeconds;
meta.stationaryResidual = NaN;

if options.materializeOutput
    materializeTimer = tic;
    trajectory = materializeTrajectory(factorized);
    meta.materializationSeconds = toc(materializeTimer);
    meta.materializationPeakMemoryBytes = numericBytes(trajectory);
    meta.outputRepresentation = "full-materialized-from-low-rank";
else
    trajectory = factorized;
    meta.materializationPeakMemoryBytes = meta.outputBytesMaterializedEquivalent;
    meta.outputRepresentation = "low-rank";
end
meta.totalSeconds = toc(totalTimer);
end

function [A, B, C, X0, times] = validateProblem(problem)
required = ["A", "B", "C", "X0", "t"];
for name = required
    if ~isfield(problem, name)
        error("revision:EBAExpInvalidProblem", "Missing problem field: %s", name);
    end
end
A = problem.A;
B = problem.B;
C = problem.C;
X0 = problem.X0;
times = problem.t(:).';
if ~isfloat(A) || ~isfloat(B) || ~isfloat(C) || ~isfloat(X0) || ...
        ~isreal(A) || ~isreal(B) || ~isreal(C) || ~isreal(X0)
    error("revision:EBAExpOutOfScope", "EBA-exp requires real floating-point matrices.");
end
if size(A, 1) ~= size(A, 2) || size(B, 1) ~= size(B, 2)
    error("revision:EBAExpInvalidProblem", "A and B must be square.");
end
if ~isequal(size(C), [size(A, 1), size(B, 1)]) || ~isequal(size(X0), size(C))
    error("revision:EBAExpInvalidProblem", "C and X0 have incompatible dimensions.");
end
if isempty(times) || any(~isfinite(times)) || any(diff(times) < 0)
    error("revision:EBAExpInvalidProblem", "The time vector must be finite and nondecreasing.");
end
if any(~isfinite(A(:))) || any(~isfinite(B(:))) || ...
        any(~isfinite(C(:))) || any(~isfinite(X0(:)))
    error("revision:EBAExpOutOfScope", "EBA-exp inputs must be finite.");
end
end

function options = parseOptions(problem)
options = struct( ...
    "residualTolerance", 1e-8, ...
    "stoppingPolicy", "max-time-relative-fro", ...
    "maxArnoldiSteps", 70, ...
    "checkInterval", 1, ...
    "reorthogonalizationPasses", 2, ...
    "breakdownTolerance", [], ...
    "factorTolerance", 1e-10, ...
    "inverseSolveTolerance", 1e-11, ...
    "quadratureRelTol", 1e-10, ...
    "quadratureAbsTol", 1e-12, ...
    "svdRelativeTolerance", 1e-12, ...
    "svdAbsoluteTolerance", 0, ...
    "materializeOutput", false, ...
    "auditExplicitResidual", false);
if isfield(problem, "ebaExpOptions")
    supplied = problem.ebaExpOptions;
    if ~isstruct(supplied) || ~isscalar(supplied)
        error("revision:EBAExpInvalidOption", "problem.ebaExpOptions must be a scalar struct.");
    end
    names = string(fieldnames(supplied));
    for name = names.'
        if ~isfield(options, name)
            error("revision:EBAExpInvalidOption", "Unknown EBA-exp option: %s", name);
        end
        options.(name) = supplied.(name);
    end
end
options.stoppingPolicy = string(options.stoppingPolicy);
if ~isscalar(options.stoppingPolicy) || ...
        ~ismember(options.stoppingPolicy, ["max-time-relative-fro", "source-final-relative-fro"])
    error("revision:EBAExpInvalidOption", "Unsupported EBA-exp stopping policy.");
end
validateScalar(options.residualTolerance, "residualTolerance", true);
validateInteger(options.maxArnoldiSteps, "maxArnoldiSteps");
validateInteger(options.checkInterval, "checkInterval");
validateInteger(options.reorthogonalizationPasses, "reorthogonalizationPasses");
validateScalar(options.factorTolerance, "factorTolerance", true);
validateScalar(options.inverseSolveTolerance, "inverseSolveTolerance", true);
validateScalar(options.quadratureRelTol, "quadratureRelTol", true);
validateScalar(options.quadratureAbsTol, "quadratureAbsTol", true);
validateScalar(options.svdRelativeTolerance, "svdRelativeTolerance", false);
validateScalar(options.svdAbsoluteTolerance, "svdAbsoluteTolerance", false);
if ~isempty(options.breakdownTolerance)
    validateScalar(options.breakdownTolerance, "breakdownTolerance", true);
end
if ~islogical(options.materializeOutput) || ~isscalar(options.materializeOutput) || ...
        ~islogical(options.auditExplicitResidual) || ~isscalar(options.auditExplicitResidual)
    error("revision:EBAExpInvalidOption", "Boolean EBA-exp options must be logical scalars.");
end
end

function validateScalar(value, name, positive)
valid = isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value);
if positive
    valid = valid && value > 0;
else
    valid = valid && value >= 0;
end
if ~valid
    error("revision:EBAExpInvalidOption", "%s has an invalid value.", name);
end
end

function validateInteger(value, name)
if ~isnumeric(value) || ~isscalar(value) || ~isfinite(value) || value < 1 || value ~= fix(value)
    error("revision:EBAExpInvalidOption", "%s must be a positive integer.", name);
end
end

function [E, F, factorResidual] = validateFactors(problem, C, options)
if ~isfield(problem, "ebaExpFactors") || ~isstruct(problem.ebaExpFactors) || ...
        ~all(isfield(problem.ebaExpFactors, ["E", "F"]))
    error("revision:EBAExpOutOfScope", "LOW_RANK_FACTORS_REQUIRED");
end
E = problem.ebaExpFactors.E;
F = problem.ebaExpFactors.F;
if ~isfloat(E) || ~isfloat(F) || ~isreal(E) || ~isreal(F) || ...
        size(E, 1) ~= size(C, 1) || size(F, 1) ~= size(C, 2) || ...
        size(E, 2) ~= size(F, 2) || isempty(E)
    error("revision:EBAExpOutOfScope", "LOW_RANK_FACTORS_INVALID");
end
if any(~isfinite(E(:))) || any(~isfinite(F(:)))
    error("revision:EBAExpOutOfScope", "LOW_RANK_FACTORS_NONFINITE");
end
factorResidual = norm(C - E * F.', "fro") / max(norm(C, "fro"), eps(class(C)));
if factorResidual > options.factorTolerance
    error("revision:EBAExpOutOfScope", "LOW_RANK_FACTOR_RESIDUAL_ABOVE_TOL");
end
end

function [state, inverseSeconds, solveResidual] = initializeEBA(M, R, solver, options, side)
timer = tic;
[inverseBlock, solveResidual] = auditedSolve(M, solver, R, options, side);
inverseSeconds = toc(timer);
startingBlock = [R, inverseBlock];
[V, numericalRank, tolerance] = orderedQR(startingBlock, options.breakdownTolerance);
blockWidth = 2 * size(R, 2);
if numericalRank < blockWidth
    error("revision:EBAExpOutOfScope", "EBA_INITIAL_BLOCK_RANK_DEFICIENT_%s", side);
end
state = struct( ...
    "M", M, ...
    "V", V(:, 1:blockWidth), ...
    "MV", zeros(size(M, 1), 0, "like", full(R)), ...
    "currentIndices", 1:blockWidth, ...
    "lastIndices", 1:blockWidth, ...
    "nextBlock", zeros(size(M, 1), 0, "like", full(R)), ...
    "nextRank", 0, ...
    "boundary", zeros(0, blockWidth, "like", full(R)), ...
    "blockWidth", blockWidth, ...
    "halfWidth", size(R, 2), ...
    "rankTolerance", tolerance, ...
    "exhausted", false, ...
    "relationResidual", 0);
end

function [state, basisSeconds, inverseSeconds, solveResidual] = ...
        advanceEBA(state, solver, options, side)
if state.exhausted
    state.nextBlock = zeros(size(state.V, 1), 0, "like", state.V);
    state.nextRank = 0;
    state.boundary = zeros(0, state.blockWidth, "like", state.V);
    basisSeconds = 0;
    inverseSeconds = 0;
    solveResidual = 0;
    return
end
basisTimer = tic;
indices = state.currentIndices;
half = state.halfWidth;
current = state.V(:, indices);
forward = state.M * current(:, 1:half);
inverseTimer = tic;
[inverseDirection, solveResidual] = auditedSolve(state.M, solver, ...
    current(:, half + 1:end), options, side);
inverseSeconds = toc(inverseTimer);
candidate = [forward, inverseDirection];
for pass = 1:options.reorthogonalizationPasses
    coefficient = state.V.' * candidate;
    candidate = candidate - state.V * coefficient;
end
[nextBlock, numericalRank, tolerance] = orderedQR(candidate, options.breakdownTolerance);
nextBlock = nextBlock(:, 1:numericalRank);

Mcurrent = state.M * current;
state.MV(:, indices) = Mcurrent;
boundary = nextBlock.' * Mcurrent;
projectedCurrent = state.V * (state.V.' * Mcurrent);
relationRemainder = Mcurrent - projectedCurrent - nextBlock * boundary;
state.relationResidual = max(state.relationResidual, ...
    norm(relationRemainder, "fro") / max(norm(Mcurrent, "fro"), eps(class(Mcurrent))));
state.lastIndices = indices;
state.nextBlock = nextBlock;
state.nextRank = numericalRank;
state.boundary = boundary;
state.rankTolerance = tolerance;
basisSeconds = toc(basisTimer) - inverseSeconds;
end

function state = appendBlock(state)
if state.nextRank == 0
    state.exhausted = true;
    return
end
first = size(state.V, 2) + 1;
state.V = [state.V, state.nextBlock];
state.currentIndices = first:size(state.V, 2);
state.nextBlock = zeros(size(state.V, 1), 0, "like", state.V);
state.nextRank = 0;
end

function [solution, residual] = auditedSolve(M, solver, rightHandSide, options, side)
warningState = warning;
warningCleanup = onCleanup(@() warning(warningState));
warning("error", "MATLAB:singularMatrix");
warning("error", "MATLAB:nearlySingularMatrix");
warning("error", "MATLAB:illConditionedMatrix");
try
    solution = solver \ rightHandSide;
catch exception
    error("revision:EBAExpSingularShift", ...
        "Inverse-direction solve failed on %s: %s", side, exception.message);
end
clear warningCleanup
if any(~isfinite(solution(:)))
    error("revision:EBAExpSingularShift", "Inverse-direction solve on %s returned nonfinite values.", side);
end
residual = norm(M * solution - rightHandSide, "fro") / ...
    max(norm(rightHandSide, "fro"), eps(class(rightHandSide)));
if residual > options.inverseSolveTolerance
    error("revision:EBAExpSingularShift", ...
        "Inverse-direction solve residual on %s is %.3e.", side, residual);
end
end

function [Q, numericalRank, tolerance] = orderedQR(W, requestedTolerance)
[Q, R] = qr(W, 0);
if isempty(requestedTolerance)
    tolerance = max(size(W)) * eps(class(W)) * max(norm(W, 2), 1);
else
    tolerance = requestedTolerance;
end
numericalRank = nnz(abs(diag(R)) > tolerance);
end

function projected = projectedIntegrals(TA, TB, Em, Fm, times, options)
forcing = Em * Fm.';
projected = cell(1, numel(times));
for k = 1:numel(times)
    tau = times(k) - times(1);
    if tau == 0
        projected{k} = zeros(size(forcing), "like", forcing);
        continue
    end
    lastwarn("");
    projected{k} = integral(@(u) projectedIntegrand(u, TA, TB, forcing), ...
        0, tau, "ArrayValued", true, "RelTol", options.quadratureRelTol, ...
        "AbsTol", options.quadratureAbsTol);
    [warningMessage, warningId] = lastwarn;
    if ~isempty(warningMessage) && contains(string(warningId), "integral", IgnoreCase=true)
        error("revision:EBAExpQuadrature", "PROJECTED_QUADRATURE_FAILED: %s", warningMessage);
    end
    if any(~isfinite(projected{k}(:)))
        error("revision:EBAExpQuadrature", "PROJECTED_QUADRATURE_NONFINITE");
    end
end
end

function value = projectedIntegrand(u, TA, TB, forcing)
value = expm(full(TA) * u) * forcing * expm(full(TB.') * u);
end

function [residualFrobenius, residualTwoNorm, residualRelative, explicitResidual, ...
        residualLeftFrobenius, residualRightFrobenius] = ...
        evaluateResiduals(A, B, C, leftState, rightState, TA, TB, ...
        Em, Fm, projected, audit)
numTimes = numel(projected);
residualFrobenius = zeros(1, numTimes);
residualTwoNorm = zeros(1, numTimes);
residualRelative = zeros(1, numTimes);
explicitResidual = nan(1, numTimes);
residualLeftFrobenius = zeros(1, numTimes);
residualRightFrobenius = zeros(1, numTimes);
denominator = max(norm(C, "fro"), eps(class(C)));
for k = 1:numTimes
    G = projected{k};
    leftBoundary = leftState.boundary * G(leftState.lastIndices, :);
    rightBoundary = G(:, rightState.lastIndices) * rightState.boundary.';
    residualLeftFrobenius(k) = norm(leftBoundary, "fro");
    residualRightFrobenius(k) = norm(rightBoundary, "fro");
    residualFrobenius(k) = hypot(residualLeftFrobenius(k), residualRightFrobenius(k));
    residualTwoNorm(k) = max(norm(leftBoundary, 2), norm(rightBoundary, 2));
    residualRelative(k) = residualFrobenius(k) / denominator;
    if audit
        approximate = leftState.V * G * rightState.V.';
        reducedDerivative = TA * G + G * TB.' + Em * Fm.';
        derivative = leftState.V * reducedDerivative * rightState.V.';
        explicitResidual(k) = norm(derivative - A * approximate - approximate * B - C, "fro");
    end
end
end

function meta = updateCheckMetadata(meta, leftState, rightState, step, ...
        residualFrobenius, residualTwoNorm, residualRelative, explicitResidual, ...
        residualLeftFrobenius, residualRightFrobenius, options)
meta.arnoldiSteps = step;
meta.residualByTimeFrobenius = residualFrobenius;
meta.residualByTimeTwoNorm = residualTwoNorm;
meta.residualByTimeRelativeFrobenius = residualRelative;
meta.residualByTimeLeftFrobenius = residualLeftFrobenius;
meta.residualByTimeRightFrobenius = residualRightFrobenius;
meta.residualByTimeAbsolute = residualFrobenius;
meta.residualByTimeRelative = residualRelative;
meta.explicitResidualByTime = explicitResidual;
meta.maxResidualAbsolute = max(residualFrobenius);
meta.maxResidualRelative = max(residualRelative);
meta.maxResidualRelativeFrobenius = meta.maxResidualRelative;
meta.finalResidualRelativeFrobenius = residualRelative(end);
if options.stoppingPolicy == "max-time-relative-fro"
    meta.stoppingResidual = meta.maxResidualRelativeFrobenius;
else
    meta.stoppingResidual = meta.finalResidualRelativeFrobenius;
end
meta.orthogonalityDefect = max([meta.orthogonalityDefect, ...
    orthogonalityDefect(leftState.V), orthogonalityDefect(rightState.V)]);
meta.converged = meta.stoppingResidual <= options.residualTolerance;
if meta.converged
    meta.exitCategory = "OK";
    meta.failureReason = "";
end
end

function factorized = factorizeTrajectory(X0, times, VA, VB, projected, options)
factorized = struct("base", X0, "left", {cell(1, numel(times))}, ...
    "right", {cell(1, numel(times))}, "time", times);
for k = 1:numel(times)
    if times(k) == times(1)
        factorized.left{k} = zeros(size(X0, 1), 0, "like", full(X0));
        factorized.right{k} = zeros(size(X0, 2), 0, "like", full(X0));
        continue
    end
    [U, S, W] = svd(full(projected{k}), "econ");
    singularValues = diag(S);
    if isempty(singularValues)
        keep = false(0, 1);
    else
        cutoff = max(options.svdAbsoluteTolerance, ...
            options.svdRelativeTolerance * singularValues(1));
        keep = singularValues > cutoff;
    end
    root = diag(sqrt(singularValues(keep)));
    factorized.left{k} = VA * U(:, keep) * root;
    factorized.right{k} = VB * W(:, keep) * root;
end
end

function defect = orthogonalityDefect(V)
defect = norm(V.' * V - eye(size(V, 2), "like", V), "fro");
end

function meta = initialMetadata(options)
meta = struct( ...
    "preprocessSeconds", 0, ...
    "decompositionSeconds", 0, ...
    "inverseSolveSeconds", 0, ...
    "maximumInverseSolveResidual", 0, ...
    "maximumInverseSolveResidualLeft", 0, ...
    "maximumInverseSolveResidualRight", 0, ...
    "basisSeconds", 0, ...
    "projectedOperatorSeconds", 0, ...
    "quadratureSeconds", 0, ...
    "quadratureEvaluationCount", NaN, ...
    "residualSeconds", 0, ...
    "compressionSeconds", 0, ...
    "materializationSeconds", 0, ...
    "propagationSeconds", 0, ...
    "totalSeconds", 0, ...
    "arnoldiSteps", 0, ...
    "leftBasisDimension", 0, ...
    "rightBasisDimension", 0, ...
    "leftInvariantSubspaceReached", false, ...
    "rightInvariantSubspaceReached", false, ...
    "startingBlockRank", 0, ...
    "forcingRank", 0, ...
    "extendedBlockWidth", 0, ...
    "residualTolerance", options.residualTolerance, ...
    "stoppingPolicy", options.stoppingPolicy, ...
    "stoppingResidual", NaN, ...
    "checkInterval", options.checkInterval, ...
    "maxArnoldiSteps", options.maxArnoldiSteps, ...
    "residualByTimeFrobenius", [], ...
    "residualByTimeTwoNorm", [], ...
    "residualByTimeRelativeFrobenius", [], ...
    "residualByTimeLeftFrobenius", [], ...
    "residualByTimeRightFrobenius", [], ...
    "residualByTimeAbsolute", [], ...
    "residualByTimeRelative", [], ...
    "explicitResidualByTime", [], ...
    "maxResidualAbsolute", NaN, ...
    "maxResidualRelative", NaN, ...
    "maxResidualRelativeFrobenius", NaN, ...
    "finalResidualRelativeFrobenius", NaN, ...
    "stationaryResidual", NaN, ...
    "orthogonalityDefect", 0, ...
    "arnoldiRelationResidual", 0, ...
    "factorResidual", NaN, ...
    "outputRepresentation", "", ...
    "outputBytesNative", NaN, ...
    "outputBytesMaterializedEquivalent", NaN, ...
    "basisBytes", NaN, ...
    "decompositionBytesEstimate", NaN, ...
    "reducedWorkspaceBytes", NaN, ...
    "peakMemoryBytes", NaN, ...
    "materializationPeakMemoryBytes", NaN, ...
    "converged", false, ...
    "exitCategory", "NONCONVERGENCE", ...
    "failureReason", "");
end

function bytes = factorTrajectoryBytes(trajectory)
bytes = numericBytes(trajectory.base) + numericBytes(trajectory.time) + ...
    cellNumericBytes(trajectory.left) + cellNumericBytes(trajectory.right);
end

function bytes = materializedTrajectoryBytes(X0, numTimes)
bytes = elementBytes(X0) * numel(X0) * numTimes;
end

function bytes = cellNumericBytes(values)
bytes = 0;
for k = 1:numel(values)
    bytes = bytes + numericBytes(values{k});
end
end

function bytes = numericBytes(value)
if issparse(value)
    bytes = nzmax(value) * (elementBytes(value) + 8) + 8 * (size(value, 2) + 1);
else
    bytes = elementBytes(value) * numel(value);
end
end

function bytes = elementBytes(value)
if isa(value, "double")
    bytes = 8;
elseif isa(value, "single")
    bytes = 4;
else
    bytes = 8;
end
end
