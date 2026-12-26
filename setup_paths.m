function root = setup_paths()
%SETUP_PATHS Add all Cayley--Smith SMDE source and experiment folders to the MATLAB path.
%   Usage:
%       setup_paths;
%       verify_and_pilot();

root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root, 'src')));
addpath(genpath(fullfile(root, 'experiments')));
fprintf('Added Cayley--Smith SMDE paths from: %s\n', root);
end
