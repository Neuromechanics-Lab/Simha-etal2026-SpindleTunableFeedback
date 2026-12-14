function G = getPdGainsFromOptimization(resultsName, extrafusal_config)
% Read the PD gains from a gains_fitPdGains.m result file, so they never have
% to be copied by hand into the scripts that use them.
%
%   G = getPdGainsFromOptimization(resultsName, extrafusal_config)
%
%   resultsName        file name in data/simulations, e.g.
%                      PdGainOptimization_sine_lpf10Hz_<date>.mat. '' or [] =
%                      the most recent bare-stem PdGainOptimization_<date>.mat;
%                      gains_fitPdGains.m does not write that stem, so pass its
%                      file by name.
%   extrafusal_config  optional. If given, the extrafusal settings the gains
%                      were fitted under are compared against it and any
%                      difference is warned about -- see the note below.
%
% Returns a struct with
%   Kp, Kd             the optimized gains
%   pdGains            struct('Kp',Kp,'Kd',Kd), ready to hand to pdFeedbackAlphaSim
%   finalRmse          RMSE the optimizer converged to (nm, over the fitting disturbance)
%   rmse_noFb          RMSE with no feedback, for context on how much the gains buy
%   extrafusal_config  the extrafusal settings the gains were fitted under
%   perturbConfig      the perturbation the gains were fitted against
%   feedbackLowpassHz  cutoff (Hz) the PD error was low-passed at during the
%                      fit; 0 = fitted unfiltered. Pass it on as
%                      perturbFbConfig.pdFeedbackLowpassHz so gains and cutoff
%                      travel together, as the r gain does with its cutoff.
%   pdFeedbackDelay    delay (s) used during the fit; NaN if not recorded
%   fittedOn           e.g. 'sine 1.0%@3Hz'; 'ramp' if the file does not say
%   sourceFile, date, git_hash
%
% WHY THE CONFIG CHECK MATTERS
% The gains are fitted at one extrafusal operating point. A script that reuses
% them under a different alpha drive is running a fixed reference controller
% rather than an optimal one. That is legitimate but worth knowing, hence a
% warning rather than an error.

if nargin < 1, resultsName = ''; end
if nargin < 2, extrafusal_config = []; end

paths = getProjectPaths();
searchDirs = {paths.simulations};

if isempty(resultsName)
    [f, resultsName] = findMostRecent(searchDirs);
else
    f = '';
    for k = 1:numel(searchDirs)
        cand = fullfile(searchDirs{k}, resultsName);
        if isfile(cand), f = cand; break; end
    end
    if isempty(f), error('PD gain results not found: %s', resultsName); end
end

S = load(f);
R = S.results;

G = struct();
G.sourceFile = resultsName;   % file name only: no local path in saved results
G.Kp = R.optimalKp;
G.Kd = R.optimalKd;
G.pdGains = struct('Kp', R.optimalKp, 'Kd', R.optimalKd);
G.finalRmse = R.finalRmse;
G.rmse_noFb = getFieldOr(R, 'rmse_noFb', NaN);
G.extrafusal_config = getFieldOr(R, 'extrafusal_config', struct());
G.perturbConfig = getFieldOr(R, 'perturbConfig', struct());
G.git_hash = getFieldOr(R, 'git_hash', '');
lp = getFieldOr(R, 'pdFeedbackLowpassHz', []);
if isempty(lp) || ~(lp > 0), lp = 0; end
G.feedbackLowpassHz = lp;
G.pdFeedbackDelay = getFieldOr(R, 'pdFeedbackDelay', NaN);
% what the gains were fitted on (recorded by gains_fitPdGains.m)
G.fittedOn = getFieldOr(R, 'fittedOn', 'ramp');

tok = regexp(resultsName, '_(\d{8})\.mat$', 'tokens', 'once');
if isempty(tok), G.date = ''; else, G.date = tok{1}; end

if G.feedbackLowpassHz > 0, lpTxt = sprintf('PD error low-passed at %g Hz', G.feedbackLowpassHz);
else,                       lpTxt = 'PD error unfiltered'; end
fprintf(['PD gains from %s:\n' ...
         '  Kp = %.6f, Kd = %.6f   (fitted on %s: RMSE %.4f nm, no feedback %.4f nm)\n' ...
         '  fitted with the %s\n'], ...
    resultsName, G.Kp, G.Kd, G.fittedOn, G.finalRmse, G.rmse_noFb, lpTxt);

if ~isempty(extrafusal_config) && ~isempty(fieldnames(G.extrafusal_config))
    warnOnConfigDrift(G.extrafusal_config, extrafusal_config);
end
end

% ------------------------------------------------------------------------
function [f, name] = findMostRecent(searchDirs)
% Newest PdGainOptimization_<date>.mat by the date in the name, not by file
% mtime -- copying a file rewrites its mtime but not its date.
% The match is anchored to the BARE stem: PdGainOptimization_lpf10Hz_<date>.mat
% and any other variant are skipped, whatever their date.
    best = -inf; f = ''; name = '';
    for k = 1:numel(searchDirs)
        if ~isfolder(searchDirs{k}), continue; end
        d = dir(fullfile(searchDirs{k}, 'PdGainOptimization_*.mat'));
        for j = 1:numel(d)
            tok = regexp(d(j).name, '^PdGainOptimization_(\d{8})\.mat$', 'tokens', 'once');
            if isempty(tok), continue; end
            v = str2double(tok{1});
            if v > best
                best = v; f = fullfile(d(j).folder, d(j).name); name = d(j).name;
            end
        end
    end
    if isempty(f)
        error(['No PdGainOptimization_<date>.mat found in\n  %s\n' ...
               'Run simulations/gains_fitPdGains.m first, or name a file explicitly.'], ...
               strjoin(unique(searchDirs), [newline '  ']));
    end
end

function warnOnConfigDrift(fitted, current)
% Report any extrafusal setting that differs between the fit and this run.
    check = {'hs_length','mtu_amplitude_pct','mtu_freq','initial_act', ...
             'activating_act','act_freq','act_phaseShift_pct','tendon_stiffness'};
    msg = {};
    for k = 1:numel(check)
        fn = check{k};
        if ~isfield(fitted, fn) || ~isfield(current, fn), continue; end
        if ~isequal(fitted.(fn), current.(fn))
            msg{end+1} = sprintf('    %-20s fitted %g, this run %g', ...
                fn, fitted.(fn), current.(fn)); %#ok<AGROW>
        end
    end
    if ~isempty(msg)
        fprintf(2, ['  NOTE: the PD gains were fitted under a different extrafusal condition:\n' ...
                    '%s\n' ...
                    '  The gains are being used as a fixed reference controller, not a\n' ...
                    '  re-optimized one. Re-run simulations/gains_fitPdGains.m at this condition if you\n' ...
                    '  want gains matched to it.\n'], strjoin(msg, newline));
    end
end

function v = getFieldOr(S, fn, dflt)
    if isfield(S, fn), v = S.(fn); else, v = dflt; end
end
