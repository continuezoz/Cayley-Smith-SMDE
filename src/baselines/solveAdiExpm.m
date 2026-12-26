function [trajectory, meta, Xstar] = solveAdiExpm(problem, opts)
%SOLVEADIEXPM Multi-shift ADI (Simoncini 2016) for AX + XB + C = 0 + expm.
%   Uses shifts mu_k in the open right half-plane (Re(mu_k) > 0):
%     (A - mu_k I) X_{k-1/2} = -C - X_{k-1}(B + mu_k I)
%     X_k (B - conj(mu_k) I) = -C - (A + conj(mu_k) I) X_{k-1/2}
%   When mu_k = q > 0 is constant and real, one step reduces identically
%   to the Cayley-Stein fixed-point update X_k = Ahat*X_{k-1}*Bhat + Chat.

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

t0 = tic;
X = zeros(l, m, "like", C);
normC = max(norm(C, 'fro'), eps);
statRes = norm(C, 'fro') / normC;
iter = 0;
targetRes = max(tol, 100 * eps);
while iter < maxIter && statRes > targetRes
    iter = iter + 1;
    s = mod(iter - 1, nS) + 1;
    mu = muShifts(s);
    Xhalf = LU_L{s} \ (-C - X * (B + mu * Im));
    X = (-C - (A + conj(mu) * Il) * Xhalf) / LU_R{s};
    if isreal(A) && isreal(B) && isreal(C) && ~isreal(X)
        % Keep real part after each complex shift step? Better: only check
        % residual on complex iterate and take real() at end if conjugate pairs used.
        res = A * X + X * B + C;
    else
        res = A * X + X * B + C;
    end
    statRes = norm(res, 'fro') / normC;
end
if isreal(A) && isreal(B) && isreal(C) && ~isreal(X)
    X = real(X);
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
    "stationaryResidual", statRes, ...
    "converged", statRes <= max(10 * tol, 100 * eps), ...
    "t_eig", tEig, "t_shift", tShift, "t_factor", tFactor, ...
    "t_iter", tIter, "t_expm", tExpm, "t_prop", tProp, "t_total", tTotal);
end

function mu = selectAdiShifts(eigA, eigB, K)
% Penzl-style heuristic greedy minimax shifts mu_k with Re(mu_k) > 0,
% minimizing |(z + conj(mu))/(z - mu)| * |(w + mu)/(w - conj(mu))|
% jointly over eig(A) and eig(B).
ea = eigA(:); eb = eigB(:);
allZ = [ea; eb];
isAllReal = all(abs(imag(allZ)) <= 1e-12 * max(abs(allZ)));

if isAllReal
    % For negative real spectra, use geometric log-spaced positive shifts
    rMin = min(-real(allZ));
    rMax = max(-real(allZ));
    if rMax <= rMin * (1 + 1e-12)
        mu = rMin;
    else
        K = min(K, numel(allZ));
        % Wachspress/Penzl-like greedy selection on positive real candidates
        cand = logspace(log10(rMin), log10(rMax), max(200, 20 * K)).';
        mu = zeros(K, 1);
        mu(1) = sqrt(rMin * rMax);
        rA = abs((ea + mu(1)) ./ (ea - mu(1)));
        rB = abs((eb + mu(1)) ./ (eb - mu(1)));
        for k = 2:K
            % Pick shift matching worst-attenuated eigenvalue magnitude
            [~, iA] = max(rA);
            [~, iB] = max(rB);
            if rA(iA) >= rB(iB)
                target = -real(ea(iA));
            else
                target = -real(eb(iB));
            end
            % Pick closest unused candidate or exact target
            mu(k) = max(rMin, min(rMax, target));
            % Refine by picking candidate minimizing joint max
            bestVal = Inf; bestC = mu(k);
            for ci = 1:20:numel(cand)
                c = cand(ci);
                v = max(rA .* abs((ea + c) ./ (ea - c))) * max(rB .* abs((eb + c) ./ (eb - c)));
                if v < bestVal
                    bestVal = v; bestC = c;
                end
            end
            mu(k) = bestC;
            rA = rA .* abs((ea + mu(k)) ./ (ea - mu(k)));
            rB = rB .* abs((eb + mu(k)) ./ (eb - mu(k)));
        end
    end
else
    % Complex Hurwitz spectra: greedy Penzl selection from -eig(A) union -eig(B)
    cand = -allZ;
    cand = cand(real(cand) > 0);
    K = min(K, numel(cand));
    mu = zeros(K, 1);
    % Start with optimal single positive real shift
    rMin = min(abs(allZ)); rMax = max(abs(allZ));
    mu(1) = sqrt(rMin * rMax);
    rA = abs((ea + conj(mu(1))) ./ (ea - mu(1)));
    rB = abs((eb + mu(1)) ./ (eb - conj(mu(1))));
    for k = 2:K
        [~, iA] = max(rA);
        [~, iB] = max(rB);
        if rA(iA) >= rB(iB)
            mu(k) = -conj(ea(iA));
        else
            mu(k) = -eb(iB);
        end
        rA = rA .* abs((ea + conj(mu(k))) ./ (ea - mu(k)));
        rB = rB .* abs((eb + mu(k)) ./ (eb - conj(mu(k))));
    end
end
end

function val = getOpt(s, field, defaultVal)
if isstruct(s) && isfield(s, field) && ~isempty(s.(field))
    val = s.(field);
else
    val = defaultVal;
end
end
