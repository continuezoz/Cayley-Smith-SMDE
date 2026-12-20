function trajectory = propagateFromSteadyState(problem, Xstar)
%PROPAGATEFROMSTEADYSTATE Evaluate a trajectory on the requested grid.

[l, m] = size(problem.X0);
numTimes = numel(problem.t);
trajectory = zeros(l, m, numTimes, "like", problem.X0 + Xstar);
trajectory(:, :, 1) = problem.X0;
if numTimes == 1
    return
end

steps = diff(problem.t);
if max(abs(steps - steps(1))) > 10 * eps(max(abs(problem.t)))
    error("revision:NonuniformGrid", "The pilot solvers require a uniform time grid.");
end

EA = expm(problem.A * steps(1));
EB = expm(problem.B * steps(1));
transient = problem.X0 - Xstar;
for k = 2:numTimes
    transient = EA * transient * EB;
    trajectory(:, :, k) = transient + Xstar;
end
end
