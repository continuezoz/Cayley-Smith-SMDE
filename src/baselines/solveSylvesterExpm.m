function [trajectory, meta, Xstar] = solveSylvesterExpm(problem)
%SOLVESYLVESTEREXPM Bartels-Stewart (sylvester) + expm propagation baseline.
%   This is the dense constant-solution method of Bouhamidi et al. (2024).

tStart = tic;
[l, m] = size(problem.X0);
numTimes = numel(problem.t);

t0 = tic;
Xstar = sylvester(problem.A, problem.B, -problem.C);
tSolve = toc(t0);

t0 = tic;
res = problem.A * Xstar + Xstar * problem.B + problem.C;
statRes = norm(res, 'fro') / max(norm(problem.C, 'fro'), eps);
tResid = toc(t0);

trajectory = zeros(l, m, numTimes, "like", problem.X0 + Xstar);
trajectory(:, :, 1) = problem.X0;
tExpm = 0;
tProp = 0;
if numTimes > 1
    dt = problem.t(2) - problem.t(1);
    t0 = tic;
    EA = expm(problem.A * dt);
    EB = expm(problem.B * dt);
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
    "mode", "sylvester+expm", ...
    "stationaryResidual", statRes, ...
    "t_solve", tSolve, "t_resid", tResid, ...
    "t_expm", tExpm, "t_prop", tProp, "t_total", tTotal);
end
