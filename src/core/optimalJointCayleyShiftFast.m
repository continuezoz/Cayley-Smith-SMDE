function [qStar, phiStar, diagnostics] = optimalJointCayleyShiftFast(A, B, eigA, eigB)
%OPTIMALJOINTCAYLEYSHIFTFAST Exact O((l+m)log(l+m)) global Cayley shift optimizer.
%   Computes a global minimizer of
%       phi(q) = rho((qI+A)(qI-A)^(-1)) * rho((qI+B)(qI-B)^(-1)),  q > 0
%   for Hurwitz matrices A and B by reducing max_i g_i(sqrt(x)) to the upper
%   envelope of positive affine functions L_i(x) = (1/(-a_i))*x + s_i/(-a_i),
%   where a_i = Re(lambda_i) < 0, s_i = |lambda_i|^2, and x = q^2 > 0.
%
%   Optional precomputed eigenvalues eigA, eigB avoid recomputing eig().

if nargin < 3 || isempty(eigA)
    lambdaA = eig(A);
else
    lambdaA = eigA(:);
end
if nargin < 4 || isempty(eigB)
    lambdaB = eig(B);
else
    lambdaB = eigB(:);
end

spectralScale = max([abs(lambdaA(:)); abs(lambdaB(:))]);
if isempty(spectralScale) || ~isfinite(spectralScale) || spectralScale == 0
    error("optimalJointCayleyShiftFast:UnstableInput", ...
        "A and B must have finite nonzero Hurwitz spectra.");
end

normA = double(lambdaA) / double(spectralScale);
normB = double(lambdaB) / double(spectralScale);
% Per-matrix Hurwitz check (avoids false rejection when ||B|| >> ||A||)
scaleA = max(abs(lambdaA));
scaleB = max(abs(lambdaB));
if scaleA == 0 || scaleB == 0 || ~isfinite(scaleA) || ~isfinite(scaleB)
    error("optimalJointCayleyShiftFast:UnstableInput", ...
        "A and B must have finite nonzero Hurwitz spectra.");
end
hurwitzTol = 100 * eps("double");
if any(real(lambdaA) >= -hurwitzTol * scaleA) || any(real(lambdaB) >= -hurwitzTol * scaleB)
    error("optimalJointCayleyShiftFast:UnstableInput", ...
        "A and B must be Hurwitz for the global candidate theorem.");
end

% Exact upper envelopes over x = q^2 in (0, inf)
[aA, sA, bpA, actA] = buildUpperEnvelope(normA);
[aB, sB, bpB, actB] = buildUpperEnvelope(normB);

% Collect all exact breakpoint candidates plus active-interval stationary points
% Record exact active pair (i, j) alongside each candidate for true O(1) eval.
nA = numel(actA);
nB = numel(actB);
maxCand = (numel(bpA) - 2) + (numel(bpB) - 2) + 7 * (nA + nB - 1) + 4;
candX = zeros(maxCand, 1);
candI = zeros(maxCand, 1);
candJ = zeros(maxCand, 1);
candCount = 0;

% Add envelope breakpoints (interior positive intersections)
for p = 2:numel(bpA)-1
    xp = bpA(p);
    candCount = candCount + 1;
    candX(candCount) = xp;
    candI(candCount) = actA(p);
    candJ(candCount) = activeBranchAt(bpB, actB, xp);
end
for p = 2:numel(bpB)-1
    xp = bpB(p);
    candCount = candCount + 1;
    candX(candCount) = xp;
    candI(candCount) = activeBranchAt(bpA, actA, xp);
    candJ(candCount) = actB(p);
end

% Two-pointer merge of (bpA, actA) and (bpB, actB)
pA = 1;
pB = 1;
left = 0;
while pA <= nA && pB <= nB
    rightA = bpA(pA + 1);
    rightB = bpB(pB + 1);
    right = min(rightA, rightB);

    i = actA(pA);
    j = actB(pB);
    ai = aA(i); si = sA(i);
    cj = aB(j); tj = sB(j);

    % Branch minima / possible zeros inside [left, right]
    if si > left && si < right
        candCount = candCount + 1;
        candX(candCount) = si; candI(candCount) = i; candJ(candCount) = j;
    end
    if tj > left && tj < right
        candCount = candCount + 1;
        candX(candCount) = tj; candI(candCount) = i; candJ(candCount) = j;
    end

    % Active-pair cubic stationarity equation C_{ij}(x) = 0
    pa1 = 2 * si - 4 * ai * ai;  pa0 = si * si;
    pb1 = 2 * tj - 4 * cj * cj;  pb0 = tj * tj;

    c3 = -(ai + cj);
    c2 = ai * (si - pb1) + cj * (tj - pa1);
    c1 = ai * (si * pb1 - pb0) + cj * (tj * pa1 - pa0);
    c0 = ai * si * pb0 + cj * tj * pa0;

    r = solveCubicPositiveRoots(c3, c2, c1, c0);
    for k = 1:numel(r)
        xk = r(k);
        if xk > 0 && xk >= left * (1 - 1e-12) && xk <= right * (1 + 1e-12)
            candCount = candCount + 1;
            candX(candCount) = xk; candI(candCount) = i; candJ(candCount) = j;
        end
    end

    if right == rightA
        pA = pA + 1;
    end
    if right == rightB
        pB = pB + 1;
    end
    left = right;
end

candX = candX(1:candCount);
candI = candI(1:candCount);
candJ = candJ(1:candCount);
keep = isfinite(candX) & candX > 0;
candX = candX(keep); candI = candI(keep); candJ = candJ(keep);

if isempty(candX)
    candX = max([sA(actA); sB(actB)]);
    candI = actA(1); candJ = actB(1);
end

% Evaluate exact phi(sqrt(x)) in true O(1) per candidate via recorded (i, j)
normQ = sqrt(candX);
phiCand = zeros(size(normQ));
for k = 1:numel(normQ)
    qk = normQ(k);
    xk = candX(k);
    ik = candI(k);
    jk = candJ(k);
    gA = sqrt(max(0, (xk + 2*aA(ik)*qk + sA(ik)) / (xk - 2*aA(ik)*qk + sA(ik))));
    gB = sqrt(max(0, (xk + 2*aB(jk)*qk + sB(jk)) / (xk - 2*aB(jk)*qk + sB(jk))));
    phiCand(k) = gA * gB;
end

% Re-verify top candidates (or all if small) with full spectrum for tie safety
[phiSorted, ord] = sort(phiCand);
nCheck = min(numel(ord), 8);
bestPhi = Inf;
bestIdx = ord(1);
for t = 1:nCheck
    idx = ord(t);
    qk = normQ(idx);
    phiExact = max(abs((qk + normA) ./ (qk - normA))) * ...
               max(abs((qk + normB) ./ (qk - normB)));
    if phiExact < bestPhi
        bestPhi = phiExact;
        bestIdx = idx;
    end
end
% Handle case where rounding slightly shifted active branch around a kink
% using O(log(l+m)) local envelope-neighborhood checks per tie, followed by
% one exact full-spectrum verification to preserve O((l+m)log(l+m)) worst-case time.
if nCheck < numel(ord) && phiSorted(nCheck) <= phiSorted(1) * (1 + 1e-13) + 1e-15
    ties = find(phiCand <= phiSorted(1) * (1 + 1e-13) + 1e-15);
    tieBestPhi = Inf;
    tieBestIdx = ties(1);
    for t = 1:numel(ties)
        idx = ties(t);
        xk = candX(idx);
        qk = normQ(idx);
        posA = activeBranchPos(bpA, nA, xk);
        posB = activeBranchPos(bpB, nB, xk);
        idxA = actA(max(1, posA - 1):min(nA, posA + 1));
        idxB = actB(max(1, posB - 1):min(nB, posB + 1));
        gA = max(sqrt(max(0, (xk + 2*aA(idxA)*qk + sA(idxA)) ./ (xk - 2*aA(idxA)*qk + sA(idxA)))));
        gB = max(sqrt(max(0, (xk + 2*aB(idxB)*qk + sB(idxB)) ./ (xk - 2*aB(idxB)*qk + sB(idxB)))));
        phiLocal = gA * gB;
        if phiLocal < tieBestPhi
            tieBestPhi = phiLocal;
            tieBestIdx = idx;
        end
    end
    qk = normQ(tieBestIdx);
    phiExact = max(abs((qk + normA) ./ (qk - normA))) * ...
               max(abs((qk + normB) ./ (qk - normB)));
    if phiExact < bestPhi
        bestPhi = phiExact;
        bestIdx = tieBestIdx;
    end
end

qStar = double(spectralScale) * normQ(bestIdx);
phiStar = bestPhi;

if nargout >= 3
    diagnostics = struct( ...
        "spectralScale", spectralScale, ...
        "envelopeCountA", nA, ...
        "envelopeCountB", nB, ...
        "candidateCount", numel(candX), ...
        "candidateX", double(spectralScale)^2 * candX, ...
        "candidateQ", double(spectralScale) * normQ, ...
        "candidatePhi", phiCand, ...
        "activeA", actA, ...
        "activeB", actB, ...
        "breakpointsA", bpA, ...
        "breakpointsB", bpB, ...
        "aA", aA, "sA", sA, "aB", aB, "sB", sB);
end
end

function [aU, sU, bp, act] = buildUpperEnvelope(lambda)
% Build exact upper envelope of L_i(x) = m_i * x + c_i on x in (0, inf),
% where m_i = 1 / (-a_i) > 0 and c_i = s_i / (-a_i) > 0.
a = real(lambda(:));
s = abs(lambda(:)).^2;
[~, keep] = unique([a, s], "rows", "stable");
aU = a(keep);
sU = s(keep);

d = -aU;
slope = 1 ./ d;
intercept = sU ./ d;

% Sort by slope ascending; for equal slopes keep largest intercept first.
[~, order] = sortrows([slope, -intercept], [1, 2]);
slope = slope(order);
intercept = intercept(order);

n = numel(order);
stkIdx = zeros(n, 1);
stkM = zeros(n, 1);
stkC = zeros(n, 1);
stkStart = zeros(n + 1, 1);
top = 0;

for k = 1:n
    mk = slope(k);
    ck = intercept(k);
    % Skip duplicate slope (first one already has largest intercept)
    if top >= 1 && mk == stkM(top)
        continue;
    end
    while top >= 1
        mp = stkM(top);
        cp = stkC(top);
        if ck >= cp
            % New line strictly dominates top line for all x > 0
            top = top - 1;
            continue;
        end
        xInt = (cp - ck) / (mk - mp);
        if xInt <= stkStart(top)
            top = top - 1;
            continue;
        end
        break;
    end
    if top == 0
        top = 1;
        stkIdx(1) = order(k);
        stkM(1) = mk;
        stkC(1) = ck;
        stkStart(1) = 0;
    else
        xInt = (stkC(top) - ck) / (mk - stkM(top));
        top = top + 1;
        stkIdx(top) = order(k);
        stkM(top) = mk;
        stkC(top) = ck;
        stkStart(top) = xInt;
    end
end

act = stkIdx(1:top);
bp = [stkStart(1:top); Inf];
end

function idx = activeBranchAt(bp, act, x)
% Locate interval bp(p) <= x < bp(p+1) via binary search.
idx = act(activeBranchPos(bp, numel(act), x));
end

function pos = activeBranchPos(bp, nAct, x)
% Locate interval index p with bp(p) <= x < bp(p+1) via binary search.
lo = 1;
hi = nAct;
while lo < hi
    mid = floor((lo + hi + 1) / 2);
    if bp(mid) <= x
        lo = mid;
    else
        hi = mid - 1;
    end
end
pos = lo;
end

function vals = solveCubicPositiveRoots(c3, c2, c1, c0)
% Robustly compute positive real roots of c3*x^3 + c2*x^2 + c1*x + c0 = 0.
coeffs = [c3, c2, c1, c0];
scale = max(abs(coeffs));
if scale == 0 || ~isfinite(scale)
    vals = zeros(0, 1);
    return;
end
coeffs = coeffs / scale;
first = find(coeffs ~= 0, 1, "first");
if isempty(first) || first == numel(coeffs)
    vals = zeros(0, 1);
    return;
end
rts = roots(coeffs(first:end));
% Relax imaginary tolerance to 1e-5 so perturbed real triple roots (eps^(1/3))
% are never dropped; all candidates are verified via exact phi().
realTol = 1e-5 * max(abs(rts), realmin);
keep = abs(imag(rts)) <= realTol & real(rts) > 0;
vals = real(rts(keep));
end
