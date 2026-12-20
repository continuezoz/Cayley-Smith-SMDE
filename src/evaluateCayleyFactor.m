function [phi, rhoA, rhoB] = evaluateCayleyFactor(A, B, q)
%EVALUATECAYLEYFACTOR Evaluate the spectral Cayley contraction objective.

validateattributes(q, "numeric", ...
    {"scalar", "real", "finite", "positive"}, mfilename, "q");
lambdaA = eig(A);
lambdaB = eig(B);
if any(real(lambdaA) >= 0) || any(real(lambdaB) >= 0)
    error("revision:UnstableMatrix", "A and B must be strictly stable.");
end

rhoA = max(abs((q + lambdaA) ./ (q - lambdaA)));
rhoB = max(abs((q + lambdaB) ./ (q - lambdaB)));
phi = rhoA * rhoB;
end
