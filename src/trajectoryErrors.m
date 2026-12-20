function [finalError, maxError] = trajectoryErrors(actual, reference)
%TRAJECTORYERRORS Compute relative Frobenius errors on a common grid.

numTimes = size(reference, 3);
errors = zeros(numTimes, 1);
for k = 1:numTimes
    actualAtTime = trajectoryAtTime(actual, k, numTimes);
    denominator = max(norm(reference(:, :, k), "fro"), eps);
    errors(k) = norm(actualAtTime - reference(:, :, k), "fro") / denominator;
end
finalError = errors(end);
maxError = max(errors);
end

function value = trajectoryAtTime(trajectory, index, expectedTimes)
if isnumeric(trajectory)
    if size(trajectory, 3) ~= expectedTimes
        error("revision:TrajectoryGridMismatch", "Trajectory and reference grids differ.");
    end
    value = trajectory(:, :, index);
    return
end
if ~isstruct(trajectory) || ~all(isfield(trajectory, ["base", "left", "right", "time"])) || ...
        numel(trajectory.time) ~= expectedTimes
    error("revision:InvalidTrajectory", "Unsupported or mismatched trajectory representation.");
end
value = trajectory.base + trajectory.left{index} * trajectory.right{index}.';
end
