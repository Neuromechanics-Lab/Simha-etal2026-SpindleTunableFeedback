% PLOTFIG4  Figure 4: gamma dynamic and the regulation of a trip.
%
%   A    time series: the Figure 1E gamma dynamic burst, unchanged, with the
%        trip centred inside it (plotFig4_timeSeries.m)
%   B-G  landscapes over trip centre x trip magnitude (plotFig4_landscapes.m):
%        change in receptor potential (B-D) and fascicle regulation (E-G),
%        for gamma dynamic off, gamma dynamic on, and their difference
% All panels use each arm's Ia gain refitted for its condition.
%
% Inputs   data/simulations/Figure5TripAligned_20260820.mat (fig4A_simulate.m)
%          data/simulations/PhaseMagnitudeSurface_gDyn_20260820.mat (fig4BG_phaseMagnitudeSweep.m)
% Output   figures/output/Fig4_panelA.{pdf,png}, Fig4_panelsBG.{pdf,png}

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
paths = getProjectPaths();

%% ==== Inputs (deposited files; change the dates to plot a new run) ====
cutsDate = 20260820;      % Figure5TripAligned_<date>.mat
surfDate = 20260820;      % PhaseMagnitudeSurface_gDyn_<date>.mat
%% ======================================================================

fc = pick(paths, sprintf('Figure5TripAligned_%d.mat', cutsDate));
Sc = load(fc); F = Sc.f5;
fs = pick(paths, sprintf('PhaseMagnitudeSurface_gDyn_%d.mat', surfDate));
Ss = load(fs); W = Ss.sf;

outDir = paths.results;

plotFig4_timeSeries(F, outDir, 'Fig4');
plotFig4_landscapes(W, F.GEO, outDir, 'Fig4');

function f = pick(paths, nm)
    f = fullfile(paths.simulations, nm);
    if ~isfile(f), error('Missing %s', nm); end
end
