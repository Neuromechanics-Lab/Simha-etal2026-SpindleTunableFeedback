function regenerateSimulations(stages)
% REGENERATESIMULATIONS  Re-run the simulations and optimizations behind the figures.
%
%   regenerateSimulations                     every stage except 'optimizations'
%   regenerateSimulations('all')              every stage
%   regenerateSimulations({'forward','gains'})  only the stages named
%
% Stages, in dependency order:
%   model          pCa-activation curve of each fibre type    (model_activationCurve)
%   optimizations  Figure 1D-E fusimotor drive optimizations  (fig1D/1E_optimizeGammaDrive)
%   forward        open-loop forward simulations, Figures 1D-E, 2A-C, S1, S3
%   gains          Ia and PD feedback gain fits, both gamma dynamic arms
%   sweeps         closed-loop simulations and sweeps, Figures 2D-E, 3, 4, S4
%
% Every result is written to data/regenerated/, never to data/simulations/, so
% the deposited results the figures are drawn from stay untouched.
%
% Each script reads its inputs from the deposit (data/simulations/, by the
% filenames pinned in its settings), not from earlier stages of this run. So
% each stage reproduces its own step of the paper from the same inputs the
% paper used, and the stages can be run in any order or on their own. To push
% a new upstream result through, move it into data/simulations/ and change the
% pinned filename in the downstream script's settings.
%
% To plot a regenerated result, move it into data/simulations/ and set the
% date or filename in the plot script's settings.
%
% A log with each script's run time goes to data/regenerated/.
% Runtime: see the Runtime line of each script's header.

root = fileparts(mfilename('fullpath'));
addpath(root); setupPaths();
paths = getProjectPaths();

% {stage, script, gammaDynamicOff for gains_fitIaGain ([] = not applicable)}
JOBS = { ...
    'model',         'model_activationCurve',       []; ...
    'optimizations', 'fig1D_optimizeGammaDrive',    []; ...
    'optimizations', 'fig1E_optimizeGammaDrive',    []; ...
    'forward',       'fig1D_simulateOptimum',       []; ...
    'forward',       'fig1E_simulateOptimum',       []; ...
    'forward',       'fig1E_simulatePassive',       []; ...
    'forward',       'fig2ABC_simulate',            []; ...
    'forward',       'figS1_simulate',              []; ...
    'forward',       'figS3_simulate',              []; ...
    'gains',         'gains_fitIaGain',             true; ...
    'gains',         'gains_fitIaGain',             false; ...
    'gains',         'gains_fitPdGains',            []; ...
    'sweeps',        'fig2DE_gammaStaticSweep',     []; ...
    'sweeps',        'fig3_simulate',               []; ...
    'sweeps',        'fig3DE_gammaStaticVariants',  []; ...
    'sweeps',        'fig4A_simulate',              []; ...
    'sweeps',        'fig4BG_phaseMagnitudeSweep',  []; ...
    'sweeps',        'figS4_alphaVariants',         []};
allStages = unique(JOBS(:,1), 'stable');

if nargin < 1
    stages = setdiff(allStages, {'optimizations'}, 'stable');
elseif ischar(stages) && strcmp(stages, 'all')
    stages = allStages;
end
stages = cellstr(stages);
bad = setdiff(stages, allStages);
if ~isempty(bad), error('Unknown stage(s): %s', strjoin(bad, ', ')); end

logFile = fullfile(paths.regenerated, sprintf('regenerate_log_%s.txt', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
diary(logFile);
cleanup = onCleanup(@() finish());
fprintf('Stages: %s\nOutput: %s\n\n', strjoin(stages, ', '), paths.regenerated);

nRun = 0; nFail = 0;
for j = 1:size(JOBS, 1)
    if ~ismember(JOBS{j,1}, stages), continue; end
    label = JOBS{j,2};
    if ~isempty(JOBS{j,3})
        setappdata(0, 'regenerate_gammaDynamicOff', JOBS{j,3});
        label = sprintf('%s (gammaDynamicOff = %d)', label, JOBS{j,3});
    end
    fprintf('==== %s: %s\n', JOBS{j,1}, label);
    t0 = tic; nRun = nRun + 1;
    try
        % run in the base workspace: the scripts begin with `clear`
        evalin('base', sprintf('run(''%s'')', fullfile(root, 'simulations', [JOBS{j,2} '.m'])));
        fprintf('==== OK    %-48s %8.1f min\n\n', label, toc(t0)/60);
    catch e
        nFail = nFail + 1;
        fprintf(2, '==== FAIL  %-48s %s\n\n', label, getReport(e, 'basic', 'hyperlinks', 'off'));
    end
    if isappdata(0, 'regenerate_gammaDynamicOff'), rmappdata(0, 'regenerate_gammaDynamicOff'); end
    close all force
end
fprintf('%d of %d scripts finished. Results in %s\n', nRun - nFail, nRun, paths.regenerated);

    function finish()
        if isappdata(0, 'regenerate_gammaDynamicOff'), rmappdata(0, 'regenerate_gammaDynamicOff'); end
        diary off
    end
end
