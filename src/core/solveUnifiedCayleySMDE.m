function [trajectory, meta, XstarApprox] = solveUnifiedCayleySMDE(problem, mode, opts)
%SOLVEUNIFIEDCAYLEYSMDE Unified Cayley-Smith SMDE solver framework.
%   mode: 'term'     - term-by-term Smith iteration (O(n) updates)
%         'block'    - block-grouped series evaluation (O(sqrt(n)) updates)
%         'doubling' - optimal-shift squared Smith / doubling (O(log n) steps)
%
%   opts (optional struct):
%     .useFastShift      (default true)      - O((l+m)log(l+m)) envelope optimizer
%     .shiftSpectra      (default 'eig')     - 'eig' (exact) or 'arnoldi' (k-step Ritz)
%     .arnoldiSteps      (default 20)        - steps for Ritz spectral estimate
%     .precompEigA/B     (optional)          - cached eigenvalues (switched reuse)
%     .precompExpA/B     (optional)          - cached expm(A*dt), expm(B*dt)
%     .useExactRho       (default true)      - exact phi(q) vs legacy xi-inflated beta
%     .similarityBound   (default 1.0)       - verified M_D >= 1 in Eq. (3.5)
%     .contractionBound  (default [])        - optional verified sigma in [0,1)
%     .tolMode           (default 'relative')- 'relative' (scale-invariant) or 'absolute'
%     .ampFactor         (default 1.0)       - G_T bound in tau = eps / (1 + G_T)
%     .maxSeriesOrder    (default 1e6)       - cap on predicted series order n
%     .earlyStop         (default true)      - tail-bounded early stop in doubling
%     .residualContinue  (default true for 'doubling', false otherwise) - extra doubling steps if r_n > tol
%     .maxContinueSteps  (default 8)         - max residual-guided continuation steps
%     .exactBinary       (default false)     - exact binary sum to order n
%     .cayleyShift       (optional)          - override q manually
%     .origA, .origB, .origC (optional)      - original matrices for preprocessing
%     .computeCond       (default false)     - compute cond(qI-A), cond(qI-B)

if nargin < 2 || isempty(mode), mode = 'doubling'; end
if nargin < 3 || isempty(opts), opts = struct(); end
mode = lower(string(mode));

useFastShift     = getOpt(opts, 'useFastShift', true);
shiftSpectra     = lower(string(getOpt(opts, 'shiftSpectra', 'eig')));
arnoldiSteps     = getOpt(opts, 'arnoldiSteps', 20);
useExactRho      = getOpt(opts, 'useExactRho', true);
similarityBound  = double(getOpt(opts, 'similarityBound', 1.0));
contractionBound = getOpt(opts, 'contractionBound', []);
tolMode          = lower(string(getOpt(opts, 'tolMode', 'relative')));
ampFactor        = getOpt(opts, 'ampFactor', 1.0);
maxSeriesOrder   = getOpt(opts, 'maxSeriesOrder', 1000000);
earlyStop        = getOpt(opts, 'earlyStop', true);
residualContinue = getOpt(opts, 'residualContinue', mode == "doubling");
maxContinueSteps = getOpt(opts, 'maxContinueSteps', 8);
exactBinary      = getOpt(opts, 'exactBinary', false);
computeCond      = getOpt(opts, 'computeCond', false);

A = problem.A;
B = problem.B;
C = problem.C;
origA = getOpt(opts, 'origA', A);
origB = getOpt(opts, 'origB', B);
origC = getOpt(opts, 'origC', C);
tol = problem.seriesTolerance;

l = size(A, 1);
m = size(B, 1);

% --- Stage 1: Eigenvalues (or Arnoldi Ritz) & Cayley Shift Selection ---
tStart = tic;
if isfield(opts, 'cayleyShift') && ~isempty(opts.cayleyShift)
    q = double(opts.cayleyShift);
    t0 = tic;
    eigA = getOpt(opts, 'precompEigA', []);
    eigB = getOpt(opts, 'precompEigB', []);
    if isempty(eigA), eigA = eig(A); end
    if isempty(eigB), eigB = eig(B); end
    tEig = toc(t0);
    rhoA = max(abs((q + eigA) ./ (q - eigA)));
    rhoB = max(abs((q + eigB) ./ (q - eigB)));
    phi = rhoA * rhoB;
    tShift = 0;
    candCount = 1;
else
    t0 = tic;
    eigA = getOpt(opts, 'precompEigA', []);
    eigB = getOpt(opts, 'precompEigB', []);
    if isempty(eigA)
        if shiftSpectra == "arnoldi" && l > arnoldiSteps + 2
            eigA = arnoldiRitz(A, arnoldiSteps);
            scaleA = max([1; abs(eigA)]);
            if isempty(eigA) || any(real(eigA) >= -100 * eps("double") * scaleA)
                eigA = eig(A);
            end
        else
            eigA = eig(A);
        end
    end
    if isempty(eigB)
        if shiftSpectra == "arnoldi" && m > arnoldiSteps + 2
            eigB = arnoldiRitz(B, arnoldiSteps);
            scaleB = max([1; abs(eigB)]);
            if isempty(eigB) || any(real(eigB) >= -100 * eps("double") * scaleB)
                eigB = eig(B);
            end
        else
            eigB = eig(B);
        end
    end
    tEig = toc(t0);

    t0 = tic;
    if useFastShift
        [q, phi, diagInfo] = optimalJointCayleyShiftFast(A, B, eigA, eigB);
        candCount = diagInfo.candidateCount;
    else
        [q, phi, diagInfo] = optimalJointCayleyShift(A, B, eigA, eigB);
        candCount = diagInfo.candidateCount;
    end
    tShift = toc(t0);
    rhoA = max(abs((q + eigA) ./ (q - eigA)));
    rhoB = max(abs((q + eigB) ./ (q - eigB)));
end

% --- Stage 2: Single LU Factorization & Cayley Transform ---
t0 = tic;
Il = eye(l, "like", A);
Im = eye(m, "like", B);
L = q * Il - A;
R = q * Im - B;
dL = decomposition(L, 'lu');
dR = decomposition(R, 'lu');
invL = dL \ Il;
invR = dR \ Im;
Ahat = (2 * q) * invL - Il;
Bhat = (2 * q) * invR - Im;
Chat = (2 * q) * (invL * C) * invR;
tCayleyLU = toc(t0);

if computeCond
    kappaQA = cond(L);
    kappaQB = cond(R);
else
    kappaQA = NaN;
    kappaQB = NaN;
end

% --- Stage 3: Truncation Order Selection ---
if ~isempty(contractionBound)
    beta = double(contractionBound);
elseif useExactRho
    beta = phi;
else
    beta = ((1 + rhoA) / 2) * ((1 + rhoB) / 2);
end
chatNorm = norm(Chat, 'fro');
normC = norm(C, 'fro');
if normC == 0
    normC = 1;
end
if tolMode == "relative"
    % Scale-invariant relative target: guarantees both r_n <= eps and
    % max_t ||E(t)||_F / ||X_*||_F <= eps in exact arithmetic (Corollary 3.2, Eq. (3.6)).
    scaleAB = norm(A, 'fro') + norm(B, 'fro');
    if scaleAB == 0
        scaleAB = 1;
    end
    tau = (tol / (1 + ampFactor)) * (normC / scaleAB);
else
    tau = tol / (1 + ampFactor);
end

if chatNorm == 0 || beta == 0
    order = 0;
    ratio = Inf;
elseif beta >= 1
    error("solveUnifiedCayleySMDE:NonContractive", ...
        "Spectral factor beta = %.6g >= 1; Cayley-Smith series may not converge.", beta);
else
    ratio = tau * (1 - beta) / (similarityBound * chatNorm);
    if ratio >= 1
        order = 0;
    else
        order = max(0, ceil(log(ratio) / log(beta) - 1));
    end
end

if order > maxSeriesOrder
    error("solveUnifiedCayleySMDE:ExcessiveOrder", ...
        "Predicted truncation order %d exceeds cap %d.", order, maxSeriesOrder);
end

% --- Stage 4: Series Evaluation ---
t0 = tic;
blockSize = 0;
blockCount = 0;
remainder = 0;
doublingSteps = 0;
continueSteps = 0;
matMultCount = 0;
epsA = eps(class(A));
residualTolerance = max(10 * tol, 100 * epsA);
normOrigC = norm(origC, 'fro');
if normOrigC == 0
    normOrigC = 1;
end

if order == 0 && ~residualContinue
    XstarApprox = Chat;
else
    switch mode
        case "term"
            term = Chat;
            XstarApprox = Chat;
            for k = 1:order
                term = Ahat * term * Bhat;
                XstarApprox = XstarApprox + term;
            end
            matMultCount = 2 * order;

        case "block"
            if order == 0
                XstarApprox = Chat;
            else
                blockSize = max(1, floor(sqrt(order)));
                blockCount = floor(order / blockSize);
                remainder = order - blockCount * blockSize;

                term = Chat;
                XstarApprox = zeros(l, m, "like", Chat);
                for k = 0:remainder
                    XstarApprox = XstarApprox + term;
                    term = Ahat * term * Bhat;
                end
                baseBlock = zeros(l, m, "like", Chat);
                for k = 1:blockSize
                    baseBlock = baseBlock + term;
                    term = Ahat * term * Bhat;
                end
                XstarApprox = XstarApprox + baseBlock;

                blockA = Ahat ^ blockSize;
                blockB = Bhat ^ blockSize;
                shiftedBlock = baseBlock;
                for k = 1:(blockCount - 1)
                    shiftedBlock = blockA * shiftedBlock * blockB;
                    XstarApprox = XstarApprox + shiftedBlock;
                end
                matMultCount = 2 * (remainder + 1 + blockSize + max(0, blockCount - 1));
            end

        case "doubling"
            if exactBinary && order > 0
                Nterms = order + 1;
                bits = dec2bin(Nterms) - '0';
                P_A = Ahat;
                P_B = Bhat;
                S_cur = Chat;
                Acc = zeros(l, m, "like", Chat);
                AccA = Il;
                AccB = Im;
                firstSet = true;
                for idx = numel(bits):-1:1
                    if bits(idx) == 1
                        if firstSet
                            Acc = S_cur; AccA = P_A; AccB = P_B;
                            firstSet = false;
                        else
                            Acc = Acc + AccA * S_cur * AccB;
                            AccA = AccA * P_A; AccB = AccB * P_B;
                            matMultCount = matMultCount + 4;
                        end
                    end
                    if idx > 1
                        S_cur = S_cur + P_A * S_cur * P_B;
                        P_A = P_A * P_A; P_B = P_B * P_B;
                        matMultCount = matMultCount + 4;
                        doublingSteps = doublingSteps + 1;
                    end
                end
                XstarApprox = Acc;
            else
                rMax = max(1, ceil(log2(order + 1)));
                if order == 0, rMax = 0; end
                X = Chat;
                Ak = Ahat;
                Bk = Bhat;
                for r = 1:rMax
                    upd = Ak * X * Bk;
                    X = X + upd;
                    doublingSteps = r;
                    matMultCount = matMultCount + 2;
                    stopped = false;
                    if earlyStop
                        tailScale = max(1 - beta^(2^(r - 1)), epsA);
                        updNorm = norm(upd, 'fro');
                        xNorm = norm(X, 'fro');
                        % Tail-bounded relative stopping check (no unscaled max(1,...) floor)
                        if updNorm <= min(0.1 * tau * tailScale / similarityBound, 50 * epsA * xNorm)
                            % Verify actual stationary residual before accepting early stop
                            resChk = norm(origA * X + X * origB + origC, 'fro') / normOrigC;
                            if resChk <= residualTolerance
                                stopped = true;
                            end
                        end
                    end
                    if stopped
                        break;
                    end
                    if r < rMax
                        Ak = Ak * Ak;
                        Bk = Bk * Bk;
                        matMultCount = matMultCount + 2;
                    end
                end

                % Residual-guided doubling continuation for nonnormal/Ritz-shift inputs
                if residualContinue
                    bestX = X;
                    bestRes = norm(origA * X + X * origB + origC, 'fro') / normOrigC;
                    if bestRes > residualTolerance
                        if rMax == 0
                            Ak = Ahat; Bk = Bhat;
                        else
                            Ak = Ak * Ak;
                            Bk = Bk * Bk;
                            matMultCount = matMultCount + 2;
                        end
                    end
                    while bestRes > residualTolerance && continueSteps < maxContinueSteps
                        upd = Ak * X * Bk;
                        Xnew = X + upd;
                        resNew = norm(origA * Xnew + Xnew * origB + origC, 'fro') / normOrigC;
                        continueSteps = continueSteps + 1;
                        doublingSteps = doublingSteps + 1;
                        matMultCount = matMultCount + 2;
                        if ~isfinite(resNew)
                            break;
                        end
                        X = Xnew;
                        if resNew < bestRes
                            bestRes = resNew;
                            bestX = Xnew;
                        end
                        if bestRes <= residualTolerance
                            break;
                        end
                        if continueSteps < maxContinueSteps
                            Ak = Ak * Ak;
                            Bk = Bk * Bk;
                            matMultCount = matMultCount + 2;
                        end
                    end
                    X = bestX;
                end
                XstarApprox = X;
            end

        otherwise
            error("solveUnifiedCayleySMDE:UnknownMode", "Unknown mode: %s", mode);
    end
end
tSeries = toc(t0);

% --- Stage 5: Stationary Residual Check ---
t0 = tic;
residual = origA * XstarApprox + XstarApprox * origB + origC;
stationaryResidual = norm(residual, 'fro') / normOrigC;
tResid = toc(t0);

% --- Stage 6: Matrix-Exponential Time Propagation ---
numTimes = numel(problem.t);
trajectory = zeros(l, m, numTimes, "like", problem.X0 + XstarApprox);
trajectory(:, :, 1) = problem.X0;
tExpm = 0;
tProp = 0;
if numTimes > 1
    dt = problem.t(2) - problem.t(1);
    t0 = tic;
    EA = getOpt(opts, 'precompExpA', []);
    EB = getOpt(opts, 'precompExpB', []);
    if isempty(EA), EA = expm(origA * dt); end
    if isempty(EB), EB = expm(origB * dt); end
    tExpm = toc(t0);

    t0 = tic;
    Y = problem.X0 - XstarApprox;
    for k = 2:numTimes
        Y = EA * Y * EB;
        trajectory(:, :, k) = Y + XstarApprox;
    end
    tProp = toc(t0);
end
tTotal = toc(tStart);

meta = struct( ...
    "mode", char(mode), "tolMode", char(tolMode), ...
    "shiftSpectra", char(shiftSpectra), ...
    "q", q, "phi", phi, "rhoA", rhoA, "rhoB", rhoB, "beta", beta, ...
    "useExactRho", useExactRho, "useFastShift", useFastShift, ...
    "candidateCount", candCount, ...
    "truncationOrder", order, ...
    "blockSize", blockSize, "blockCount", blockCount, "remainder", remainder, ...
    "doublingSteps", doublingSteps, "continueSteps", continueSteps, ...
    "matMultCount", matMultCount, ...
    "stationaryResidual", stationaryResidual, ...
    "residualTolerance", residualTolerance, ...
    "converged", stationaryResidual <= residualTolerance, ...
    "kappaQA", kappaQA, "kappaQB", kappaQB, ...
    "t_eig", tEig, "t_shift", tShift, "t_cayley_lu", tCayleyLU, ...
    "t_series", tSeries, "t_resid", tResid, "t_expm", tExpm, ...
    "t_prop", tProp, "t_total", tTotal);
end

function ritz = arnoldiRitz(M, k)
% Compute k-step deterministic Arnoldi Ritz values of M (O(k*n^2) matvecs).
n = size(M, 1);
k = min(k, n);
v = sin((1:n).');
v = v / norm(v);
V = zeros(n, k + 1, "like", M);
H = zeros(k + 1, k, "like", M);
V(:, 1) = v;
eff = k;
for j = 1:k
    w = M * V(:, j);
    for pass = 1:2
        h = V(:, 1:j)' * w;
        w = w - V(:, 1:j) * h;
        H(1:j, j) = H(1:j, j) + h;
    end
    hn = norm(w);
    H(j + 1, j) = hn;
    if hn < 1e-12 * norm(M, 'fro')
        eff = j;
        break;
    end
    V(:, j + 1) = w / hn;
end
ritz = eig(H(1:eff, 1:eff));
end

function val = getOpt(s, field, defaultVal)
if isstruct(s) && isfield(s, field) && ~isempty(s.(field))
    val = s.(field);
else
    val = defaultVal;
end
end
