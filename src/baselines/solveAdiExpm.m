function [trajectory, meta, Xstar] = solveAdiExpm(problem, opts)
%SOLVEADIEXPM Multi-shift ADI for AX + XB + C = 0 + expm propagation.
%   Uses shifts mu_k in the open right half-plane (Re(mu_k) > 0):
%     (A - mu_k I) X_{k-1/2} = -C - X_{k-1}(B + mu_k I)
%     X_k (B - conj(mu_k) I) = -C - (A + conj(mu_k) I) X_{k-1/2}
%   For negative-real spectra, selects joint-interval Wachspress minimax shifts on
%   the union real spectral interval via descending Landen/AGM recurrence
%   (Wachspress, 2013). For complex Hurwitz spectra, selects strictly
%   conjugate-closed Penzl greedy shifts (Penzl, 2000, Algorithm 5.1).
%   Evaluates the stationary residual once per full conjugate-closed sweep
%   by default (Penzl, 2000, Section 6).

if nargin < 2, opts = struct(); end
maxIter = getOpt(opts, 'maxIter', 200);
tol = problem.seriesTolerance;
numShifts = getOpt(opts, 'numShifts', 8);

tStart = tic;
A = problem.A; B = problem.B; C = problem.C;
[l, m] = size(C);
Il = eye(l, "like", A);
Im = eye(m, "like", B);

t0 = tic;
eigA = eig(A);
eigB = eig(B);
tEig = toc(t0);

t0 = tic;
muShifts = selectAdiShifts(eigA, eigB, numShifts);
tShift = toc(t0);

t0 = tic;
nS = numel(muShifts);
LU_L = cell(nS, 1);
LU_R = cell(nS, 1);
for s = 1:nS
    mu = muShifts(s);
    LU_L{s} = decomposition(A - mu * Il, 'lu');
    LU_R{s} = decomposition(B - conj(mu) * Im, 'lu');
end
tFactor = toc(t0);

% Identify conjugate-pair boundaries so residual checks never split a pair.
pairClosed = true(nS, 1);
sIdx = 1;
while sIdx <= nS
    if abs(imag(muShifts(sIdx))) > 0 && sIdx < nS && ...
            abs(muShifts(sIdx + 1) - conj(muShifts(sIdx))) <= 1e-12 * max(1, abs(muShifts(sIdx)))
        pairClosed(sIdx) = false;
        pairClosed(sIdx + 1) = true;
        sIdx = sIdx + 2;
    else
        pairClosed(sIdx) = true;
        sIdx = sIdx + 1;
    end
end
checkEvery = max(1, round(getOpt(opts, 'checkEvery', nS)));
isRealProblem = isreal(A) && isreal(B) && isreal(C);

t0 = tic;
X = zeros(l, m, "like", C);
normC = norm(C, 'fro');
if normC == 0
    normC = 1;
end
statRes = norm(C, 'fro') / normC;
iter = 0;
targetRes = max(tol, 100 * eps);
pendingCheck = false;
while iter < maxIter && statRes > targetRes
    iter = iter + 1;
    s = mod(iter - 1, nS) + 1;
    mu = muShifts(s);
    Xhalf = LU_L{s} \ (-C - X * (B + mu * Im));
    X = (-C - (A + conj(mu) * Il) * Xhalf) / LU_R{s};

    if mod(iter, checkEvery) == 0 || iter == maxIter
        pendingCheck = true;
    end
    if pendingCheck && (pairClosed(s) || iter == maxIter)
        if isRealProblem && ~isreal(X)
            Xchk = real(X);
        else
            Xchk = X;
        end
        statRes = norm(A * Xchk + Xchk * B + C, 'fro') / normC;
        pendingCheck = false;
    end
end
if isRealProblem && ~isreal(X)
    X = real(X);
end
if pendingCheck || iter == 0
    statRes = norm(A * X + X * B + C, 'fro') / normC;
end
Xstar = X;
tIter = toc(t0);

numTimes = numel(problem.t);
trajectory = zeros(l, m, numTimes, "like", problem.X0 + Xstar);
trajectory(:, :, 1) = problem.X0;
tExpm = 0; tProp = 0;
if numTimes > 1
    dt = problem.t(2) - problem.t(1);
    t0 = tic;
    EA = expm(A * dt);
    EB = expm(B * dt);
    tExpm = toc(t0);

    t0 = tic;
    Y = problem.X0 - Xstar;
    for k = 2:numTimes
        Y = EA * Y * EB;
        trajectory(:, :, k) = Y + Xstar;
    end
    tProp = toc(t0);
end
tTotal = toc(tStart);

meta = struct( ...
    "mode", "adi+expm", ...
    "iterations", iter, "numShifts", nS, ...
    "shifts", muShifts, ...
    "stationaryResidual", statRes, ...
    "converged", statRes <= max(10 * tol, 100 * eps), ...
    "t_eig", tEig, "t_shift", tShift, "t_factor", tFactor, ...
    "t_iter", tIter, "t_expm", tExpm, "t_prop", tProp, "t_total", tTotal);
end

function mu = selectAdiShifts(eigA, eigB, K)
ea = eigA(:); eb = eigB(:);
allZ = [ea; eb];
maxAbs = max([1; abs(allZ)]);
isAllReal = all(abs(imag(allZ)) <= 1e-12 * maxAbs);

if isAllReal
    % Exact Wachspress minimax shifts on joint positive real interval [a, b].
    a = min(-real(allZ));
    b = max(-real(allZ));
    a = max(a, eps("double"));
    if b <= a * (1 + 1e-12)
        mu = a;
    else
        K = max(1, min(K, numel(allZ)));
        mu = wachspressRealShifts(a, b, K);
    end
else
    % Conjugate-closed Penzl greedy shifts (Penzl, 2000, Algorithm 5.1)
    % minimizing joint contraction over eig(A) and eig(B).
    cand = -allZ;
    cand = cand(real(cand) > 0);
    if isempty(cand)
        rMin = max(min(abs(allZ)), eps("double"));
        rMax = max(abs(allZ));
        mu = sqrt(rMin * rMax);
        return;
    end
    % Clean near-real values to exact reals and deduplicate preserving pairs.
    scaleC = max([1; abs(cand)]);
    nearReal = abs(imag(cand)) <= 1e-12 * scaleC;
    cand(nearReal) = real(cand(nearReal));
    realCand = unique(real(cand(nearReal)));
    posImag = cand(imag(cand) > 0);
    if ~isempty(posImag)
        posImag = deduplicateComplex(posImag, 1e-12 * scaleC);
    end
    % Cap candidate pool size while retaining spectral extremes.
    maxPairs = 100;
    if numel(posImag) > maxPairs
        posImag = selectDiverseComplex(posImag, maxPairs);
    end
    if numel(realCand) > 60
        idxR = unique(round(linspace(1, numel(realCand), 60)));
        realCand = realCand(idxR);
    end

    K = max(1, min(K, numel(realCand) + 2 * numel(posImag)));
    mu = zeros(0, 1);
    rA = ones(size(ea));
    rB = ones(size(eb));

    % Add exact positive-real geometric-mean candidate to real pool if helpful.
    rMin = max(min(abs(allZ)), eps("double"));
    rMax = max(abs(allZ));
    realPool = unique([realCand(:); sqrt(rMin * rMax)]);

    while numel(mu) < K
        remSlots = K - numel(mu);
        bestScore = Inf;
        bestStep = [];
        bestIsPair = false;

        % Evaluate single real shifts (1 slot).
        for ci = 1:numel(realPool)
            c = realPool(ci);
            fA = max(rA .* abs((ea + c) ./ (ea - c)));
            fB = max(rB .* abs((eb + c) ./ (eb - c)));
            sc = fA * fB;
            if sc < bestScore
                bestScore = sc;
                bestStep = c;
                bestIsPair = false;
            end
        end

        % Evaluate conjugate pairs (2 consecutive slots), compared per shift.
        if remSlots >= 2 && ~isempty(posImag)
            for ci = 1:numel(posImag)
                c = posImag(ci);
                cc = conj(c);
                pA = abs((ea + cc) ./ (ea - c)) .* abs((ea + c) ./ (ea - cc));
                pB = abs((eb + c) ./ (eb - cc)) .* abs((eb + cc) ./ (eb - c));
                sc = sqrt(max(rA .* pA) * max(rB .* pB));
                if sc < bestScore
                    bestScore = sc;
                    bestStep = [c; cc];
                    bestIsPair = true;
                end
            end
        end

        if isempty(bestStep)
            break;
        end
        mu = [mu; bestStep]; %#ok<AGROW>
        if bestIsPair
            c = bestStep(1); cc = bestStep(2);
            rA = rA .* abs((ea + cc) ./ (ea - c)) .* abs((ea + c) ./ (ea - cc));
            rB = rB .* abs((eb + c) ./ (eb - cc)) .* abs((eb + cc) ./ (eb - c));
        else
            c = bestStep(1);
            rA = rA .* abs((ea + c) ./ (ea - c));
            rB = rB .* abs((eb + c) ./ (eb - c));
        end
        % Normalize weights to prevent underflow during long greedy loops.
        mA = max(rA); if mA > 0 && isfinite(mA), rA = rA / mA; end
        mB = max(rB); if mB > 0 && isfinite(mB), rB = rB / mB; end
    end
end
end

function mu = wachspressRealShifts(a, b, K)
% Exact Wachspress shifts mu_j = b * dn((2j-1)/(2K) * K(k), k), k' = a/b,
% computed via pure-MATLAB descending Landen/AGM recurrence and symmetry
% mu(K+1-j) = (a*b)/mu(j) for full double precision even when a/b << 1.
if K == 1
    mu = sqrt(a * b);
    return;
end
kp = a / b;
aVec = zeros(40, 1);
cVec = zeros(40, 1);
aCur = 1.0;
bCur = kp;
nSteps = 0;
while nSteps < 40
    nSteps = nSteps + 1;
    cNext = 0.5 * (aCur - bCur);
    aNext = 0.5 * (aCur + bCur);
    bNext = sqrt(aCur * bCur);
    aVec(nSteps) = aNext;
    cVec(nSteps) = cNext;
    aCur = aNext;
    bCur = bNext;
    if abs(cNext) <= eps("double") * aNext
        break;
    end
end

mu = zeros(K, 1);
nHalf = floor(K / 2);
for j = 1:nHalf
    % u_j = ((2j-1)/(2K)) * K(k), with K(k) = pi / (2 * a_N)
    phi = (2^(nSteps - 1)) * pi * (2 * j - 1) / (2 * K);
    phi1 = phi;
    for s = nSteps:-1:1
        if s == 1
            phi1 = phi;
        end
        arg = (cVec(s) / aVec(s)) * sin(phi);
        arg = max(-1.0, min(1.0, arg));
        phi = 0.5 * (phi + asin(arg));
    end
    dnVal = cos(phi) / cos(phi1 - phi);
    mu(j) = b * dnVal;
    mu(K + 1 - j) = (a * b) / mu(j);
end
if mod(K, 2) == 1
    mu((K + 1) / 2) = sqrt(a * b);
end
end

function out = deduplicateComplex(z, tol)
z = z(:);
if numel(z) <= 1, out = z; return; end
% Sort by rounded real then imag to remove exact/near duplicates quickly.
zRound = round(real(z) / tol) + 1i * round(imag(z) / tol);
[~, ia] = unique(zRound, 'stable');
out = z(ia);
end

function out = selectDiverseComplex(z, maxN)
% Retain extremal real/imag/magnitude points plus angle-sorted spread.
z = z(:);
[~, i1] = min(real(z));
[~, i2] = max(real(z));
[~, i3] = min(imag(z));
[~, i4] = max(imag(z));
[~, i5] = min(abs(z));
[~, i6] = max(abs(z));
keep = unique([i1; i2; i3; i4; i5; i6]);
ang = angle(z);
[~, ord] = sort(ang);
nAdd = max(0, maxN - numel(keep));
if nAdd > 0
    pick = ord(unique(round(linspace(1, numel(ord), nAdd))));
    keep = unique([keep; pick]);
end
if numel(keep) > maxN
    keep = keep(1:maxN);
end
out = z(keep);
end

function val = getOpt(s, field, defaultVal)
if isstruct(s) && isfield(s, field) && ~isempty(s.(field))
    val = s.(field);
else
    val = defaultVal;
end
end
