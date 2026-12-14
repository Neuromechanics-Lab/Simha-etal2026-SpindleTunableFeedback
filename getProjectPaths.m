function paths = getProjectPaths()
% GETPROJECTPATHS  Folder layout used by every script in this repository.
%
%   paths = getProjectPaths();
%
% All locations are relative to the repository root, so the code runs from
% wherever the repository is cloned. See data/README.md for what goes where.
%
%   paths.code         repository root
%   paths.data         data/
%   paths.empirical    data/empirical    digitized published recordings
%   paths.model        data/model        model inputs (activation curve)
%   paths.simulations  data/simulations  deposited simulation and optimization
%                                        results (read by the plot scripts)
%   paths.regenerated  data/regenerated  where the simulation scripts write, so
%                                        a re-run never overwrites the deposit
%   paths.results      figures/output    figures written by the plot scripts

    paths.code        = fileparts(mfilename('fullpath'));
    paths.data        = fullfile(paths.code, 'data');
    paths.empirical   = fullfile(paths.data, 'empirical');
    paths.model       = fullfile(paths.data, 'model');
    paths.simulations = fullfile(paths.data, 'simulations');
    paths.regenerated = fullfile(paths.data, 'regenerated');
    paths.results     = fullfile(paths.code, 'figures', 'output');

    if ~isfolder(paths.results),     mkdir(paths.results);     end
    if ~isfolder(paths.regenerated), mkdir(paths.regenerated); end
end
