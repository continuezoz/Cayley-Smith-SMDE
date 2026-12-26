function fullTrajectory = materializeTrajectory(trajectory)
%MATERIALIZETRAJECTORY Convert a native solver trajectory to full matrices.

if isnumeric(trajectory)
    fullTrajectory = trajectory;
    return
end
if ~isstruct(trajectory) || ~all(isfield(trajectory, ["base", "left", "right", "time"]))
    error("revision:InvalidTrajectory", "Unsupported trajectory representation.");
end

base = trajectory.base;
numTimes = numel(trajectory.time);
fullTrajectory = zeros(size(base, 1), size(base, 2), numTimes, "like", full(base));
for k = 1:numTimes
    fullTrajectory(:, :, k) = base + trajectory.left{k} * trajectory.right{k}.';
end
end
