function reproduceFigures(which)
% REPRODUCEFIGURES  Redraw every figure from the deposited simulation results.
%
%   reproduceFigures              all figures
%   reproduceFigures({'Fig3'})    only the figures named (Fig1D, Fig1E, Fig2,
%                                 Fig3, Fig4, FigS1, FigS2, FigS3, FigS4)
%
% Reads data/ (see data/README.md) and writes PDF and PNG files to
% figures/output/. Takes about a minute in all. Figure 1A was assembled by
% hand and Figures 1B-C are schematics, so none of them has a script.
%
% Each plot script also runs on its own, e.g.  >> run figures/plotFig3.m

root = fileparts(mfilename('fullpath'));
addpath(root); setupPaths();
paths = getProjectPaths();

figs = {'Fig1D','Fig1E','Fig2','Fig3','Fig4','FigS1','FigS2','FigS3','FigS4'};
if nargin < 1, which = figs; end
which = cellstr(which);
bad = setdiff(which, figs);
if ~isempty(bad), error('Unknown figure(s): %s', strjoin(bad, ', ')); end

for d = {paths.empirical, paths.model, paths.simulations}
    if ~isfolder(d{1}) || numel(dir(d{1})) <= 3   % '.', '..' and the README
        error(['%s is empty. Download the data deposit and place it as ' ...
               'described in data/README.md.'], d{1});
    end
end

nFail = 0;
for k = 1:numel(which)
    t0 = tic;
    try
        % run in the base workspace: the plot scripts begin with `clear`
        evalin('base', sprintf('run(''%s'')', fullfile(root, 'figures', ['plot' which{k} '.m'])));
        fprintf('OK    %-6s %5.1f s\n', which{k}, toc(t0));
    catch e
        nFail = nFail + 1;
        fprintf(2, 'FAIL  %-6s %s\n', which{k}, getReport(e, 'basic', 'hyperlinks', 'off'));
    end
    close all force
end
fprintf('\n%d of %d figures written to %s\n', numel(which) - nFail, numel(which), paths.results);
end
