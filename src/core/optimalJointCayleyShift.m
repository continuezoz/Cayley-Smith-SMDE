function [qStar, phiStar, diagnostics] = optimalJointCayleyShift(A, B, eigA, eigB)
%OPTIMALJOINTCAYLEYSHIFT Global spectral choice of a shared Cayley shift.
%   [QSTAR, PHISTAR, DIAGNOSTICS] = OPTIMALJOINTCAYLEYSHIFT(A,B) computes
%   a global minimizer of
%
%       phi(q) = rho((qI+A)(qI-A)^(-1)) *
%                rho((qI+B)(qI-B)^(-1)),  q > 0,
%
%   using the finite candidate set from Proposition prop:q-global in the
%   manuscript. The calculation assumes that A and B are Hurwitz. The
%   result optimizes the joint spectral-radius factor only; it is not a
%   guarantee of finite-precision trajectory error, transient growth, or
%   elapsed time for a non-normal problem.

validateattributes(A, {'double', 'single'}, {'2d', 'square', 'finite'}, ...
    mfilename, "A", 1);
validateattributes(B, {'double', 'single'}, {'2d', 'square', 'finite'}, ...
    mfilename, "B", 2);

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
    error("optimalJointCayleyShift:UnstableInput", ...
        "A and B must have finite nonzero Hurwitz spectra.");
end
% Work in dimensionless coordinates z=q/spectralScale. This leaves phi
% invariant under common positive rescaling and keeps polynomial powers
% away from avoidable overflow/underflow. Retain physical eigenvalues below.
normalizedA = double(lambdaA) / double(spectralScale);
normalizedB = double(lambdaB) / double(spectralScale);
% Per-matrix Hurwitz check (avoids false rejection when ||B|| >> ||A||)
scaleA = max(abs(lambdaA));
scaleB = max(abs(lambdaB));
if scaleA == 0 || scaleB == 0 || ~isfinite(scaleA) || ~isfinite(scaleB)
    error("optimalJointCayleyShift:UnstableInput", ...
        "A and B must have finite nonzero Hurwitz spectra.");
end
hurwitzTol = 100 * eps("double");
if any(real(lambdaA) >= -hurwitzTol * scaleA) || any(real(lambdaB) >= -hurwitzTol * scaleB)
    error("optimalJointCayleyShift:UnstableInput", ...
        "A and B must be Hurwitz for the global candidate theorem.");
end

% Each branch depends only on (real(lambda), abs(lambda)^2). Removing exact
% duplicates avoids redundant crossing equations for conjugate eigenvalues.
[aA, sA] = uniqueBranches(normalizedA);
[aB, sB] = uniqueBranches(normalizedB);

candidateX = [sA; sB];
candidateX = [candidateX; crossingCandidates(aA, sA)]; %#ok<AGROW>
candidateX = [candidateX; crossingCandidates(aB, sB)]; %#ok<AGROW>

% On intervals with fixed active branches, stationary points of the product
% satisfy one cubic equation C_ij(x)=0, x=q^2.
for i = 1:numel(aA)
    pA = branchDenominatorProduct(aA(i), sA(i));
    for j = 1:numel(aB)
        pB = branchDenominatorProduct(aB(j), sB(j));
        c = aA(i) * conv([-1, sA(i)], pB) + ...
            aB(j) * conv([-1, sB(j)], pA);
        candidateX = [candidateX; positiveRealRoots(c)]; %#ok<AGROW>
    end
end

candidateX = uniquePositiveCandidates(candidateX);
if isempty(candidateX)
    error("optimalJointCayleyShift:EmptyCandidateSet", ...
        "No positive candidate was generated.");
end

normalizedQ = sqrt(candidateX);
qCandidates = double(spectralScale) * normalizedQ;
phiCandidates = zeros(size(qCandidates));
for k = 1:numel(qCandidates)
    phiCandidates(k) = jointSpectralFactor(normalizedQ(k), normalizedA, normalizedB);
end

[phiStar, index] = min(phiCandidates);
qStar = qCandidates(index);

diagnostics = struct( ...
    "lambdaA", lambdaA, ...
    "lambdaB", lambdaB, ...
    "candidateX", qCandidates.^2, ...
    "normalizedCandidateX", candidateX, ...
    "spectralScale", spectralScale, ...
    "candidateQ", qCandidates, ...
    "candidatePhi", phiCandidates, ...
    "candidateCount", numel(candidateX), ...
    "branchCountA", numel(aA), ...
    "branchCountB", numel(aB), ...
    "objective", "joint spectral-radius factor");
end

function [a, s] = uniqueBranches(lambda)
a = real(lambda(:));
s = abs(lambda(:)).^2;
[~, keep] = unique([a, s], "rows", "stable");
a = a(keep);
s = s(keep);
end

function values = crossingCandidates(a, s)
values = zeros(0, 1, "like", s);
for i = 1:numel(a)-1
    for k = i+1:numel(a)
        denominator = a(i) - a(k);
        if denominator == 0
            continue;
        end
        x = (a(k) * s(i) - a(i) * s(k)) / denominator;
        if isfinite(x) && x > 0
            values(end + 1, 1) = x; %#ok<AGROW>
        end
    end
end
end

function p = branchDenominatorProduct(a, s)
p = [1, 2 * s - 4 * a^2, s^2];
end

function values = positiveRealRoots(coefficients)
coefficients = coefficients(:).';
scale = max(abs(coefficients));
if isempty(coefficients) || scale == 0 || ~isfinite(scale)
    values = zeros(0, 1);
    return;
end
% Normalize the entire polynomial, without zeroing small nonzero terms.
% In particular its cubic coefficient is -(a_i+c_j)>0 for Hurwitz data.
% A relative-to-largest-coefficient cutoff can erase this term and change
% the stationary equation, losing the true minimizer.
coefficients = coefficients / scale;
first = find(coefficients ~= 0, 1, "first");
if isempty(first)
    values = zeros(0, 1);
    return;
end
rootsOfPolynomial = roots(coefficients(first:end));
realTol = 1e-8 * max(abs(rootsOfPolynomial), realmin);
keep = abs(imag(rootsOfPolynomial)) <= realTol & real(rootsOfPolynomial) > 0;
values = real(rootsOfPolynomial(keep));
end

function values = uniquePositiveCandidates(values)
values = values(isfinite(values) & values > 0);
% Remove exact duplicates only. An absolute spacing cutoff would merge
% distinct positive candidates when the relevant spectral scales are small.
values = unique(values(:));
end

function phi = jointSpectralFactor(q, lambdaA, lambdaB)
factorA = abs((q + lambdaA) ./ (q - lambdaA));
factorB = abs((q + lambdaB) ./ (q - lambdaB));
phi = max(factorA) * max(factorB);
end
