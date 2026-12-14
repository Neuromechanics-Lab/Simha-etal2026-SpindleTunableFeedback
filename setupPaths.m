function setupPaths()
% SETUPPATHS  Add this repository's code folders to the MATLAB path.
%
% Every script calls this first. Run scripts from the repository root, e.g.
%   >> run simulations/fig3_simulate.m
%   >> run figures/plotFig3.m

    root = fileparts(mfilename('fullpath'));
    addpath(root);
    addpath(genpath(fullfile(root, 'model')));
    addpath(fullfile(root, 'functions'));
    addpath(fullfile(root, 'simulations'));
    addpath(fullfile(root, 'figures'));
end
