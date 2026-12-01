% setup.m  Adds this repository and the framework repository to the path.
% Run it once per session from the root of the repository, before calling
% an experiment directly (run_all does it by itself).
root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root, 'src'), fullfile(root, 'experiments'), fullfile(root, 'prepare'));
C_ = config('demo');            % checks that disease-time-trajectories is reachable
clear root C_
