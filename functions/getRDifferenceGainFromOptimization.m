function G = getRDifferenceGainFromOptimization(resultsName, extrafusal_config, sarcC_phaseShift_pct)
% Read the Ia (r-difference) gain from a gains_fitIaGain.m result file,
% together with the feedback low-pass cutoff it was fitted against.
%
%   G = getRDifferenceGainFromOptimization(resultsName, extrafusal_config, sarcC_phaseShift_pct)
%
%   resultsName          file name in data/simulations, e.g.
%                        DifferenceGainOptimization_sine_<date>.mat or
%                        RDirectGain_gDynON_<date>.mat. '' or [] = the most
%                        recent DifferenceGainOptimization_sine_<date>.mat,
%                        by the date in the file name.
%   extrafusal_config    optional. If given, the extrafusal settings the gain was
%                        fitted under are compared against it and any difference
%                        is warned about.
%   sarcC_phaseShift_pct optional. The gamma-static phase THIS run uses. The gain
%                        is fitted against r, which depends on the gamma-static
%                        drive, so a gain fitted at one phase does not transfer
%                        to another -- and this is not visible in
%                        extrafusal_config, which describes only the alpha and
%                        MTU drive. Pass it and a mismatch is warned about.
%
% Returns a struct with
%   rDifferenceGain    the optimized gain
%   feedbackLowpassHz  the cutoff the gain was fitted against -- USE THIS, do
%                      not set the cutoff independently (see below)
%   pdGains, pdFeedbackDelay, rmse_rFb_vs_pd
%                      empty / NaN: the gain is fitted by disturbance
%                      rejection, not against PD
%   extrafusal_config, perturbConfig, idealSineCondition
%   sourceFile, date, git_hash
%
% WHY THE CUTOFF TRAVELS WITH THE GAIN
% differenceFeedbackAlphaSim_r_lpf low-passes the r-difference before scaling it
% by the gain, so the two are fitted as a pair: a gain fitted at 10 Hz applies a
% different effective loop gain if the run uses 0 Hz (no filtering), and vice
% versa. Taking the cutoff from the same file as the gain is what keeps them
% together. If a file does not record feedbackLowpassHz it comes back NaN and
% the caller must decide explicitly.

if nargin < 1, resultsName = ''; end
if nargin < 2, extrafusal_config = []; end
if nargin < 3, sarcC_phaseShift_pct = []; end

paths = getProjectPaths();
searchDirs = {paths.simulations};
stem = 'DifferenceGainOptimization_sine_';

if isempty(resultsName)
    [f, resultsName] = findMostRecent(searchDirs, stem);
else
    f = '';
    for k = 1:numel(searchDirs)
        cand = fullfile(searchDirs{k}, resultsName);
        if isfile(cand), f = cand; break; end
    end
    if isempty(f), error('r-difference gain results not found: %s', resultsName); end
end

S = load(f);
R = S.results;

G = struct();
G.sourceFile         = resultsName;   % file name only: no local path in saved results
G.rDifferenceGain    = R.optimalRDifferenceGain;
G.feedbackLowpassHz  = getFieldOr(R, 'feedbackLowpassHz', NaN);
G.pdGains            = getFieldOr(R, 'pdGains', struct());
G.pdFeedbackDelay    = getFieldOr(R, 'pdFeedbackDelay', NaN);
G.rmse_rFb_vs_pd     = getFieldOr(R, 'rmse_rFb_vs_pd', NaN);
G.rmse_noFb_vs_ref   = getFieldOr(R, 'rmse_noFb_vs_ref', NaN);
G.extrafusal_config  = getFieldOr(R, 'extrafusal_config', struct());
G.perturbConfig      = getFieldOr(R, 'perturbConfig', struct());
G.idealSineCondition = getFieldOr(R, 'idealSineCondition', struct());
G.git_hash           = getFieldOr(R, 'git_hash', '');
% gamma-static phase the gain was fitted at. Falls back to the inherited
% condition's own phase for files written before the override existed.
G.sarcC_phaseShift_pct = getFieldOr(R, 'sarcC_phaseShift_pct', ...
    getFieldOr(G.idealSineCondition, 'sarcC_phaseShift_pct', NaN));
G.sarcC_phaseLockedToAlpha = getFieldOr(R, 'sarcC_phaseLockedToAlpha', false);

tok = regexp(resultsName, '_(\d{8})\.mat$', 'tokens', 'once');
if isempty(tok), G.date = ''; else, G.date = tok{1}; end

if isnan(G.feedbackLowpassHz)
    lpTxt = 'NOT RECORDED';
else
    lpTxt = sprintf('%g Hz', G.feedbackLowpassHz);
end
fprintf('r-difference gain from %s:\n  rDifferenceGain = %.6f   (feedback low-pass %s)\n', ...
    resultsName, G.rDifferenceGain, lpTxt);
% Gains fitted to reproduce the PD controller record pdGains; gains fitted
% directly to fascicle error record an objective string instead. Print whichever
% applies rather than a row of NaNs.
G.objective = getFieldOr(R, 'objective', '');
G.fittedOn  = getFieldOr(R, 'fittedOn', '');
if isfield(G.pdGains,'Kp')
    fprintf('  matched to PD Kp = %.6f, Kd = %.6f  (RMSE %.4f nm)\n', ...
        G.pdGains.Kp, G.pdGains.Kd, G.rmse_rFb_vs_pd);
elseif ~isempty(G.objective)
    fprintf('  objective: %s\n    fitted on %s, cost %.4f nm\n', ...
        G.objective, G.fittedOn, getFieldOr(R,'objectiveCost',NaN));
else
    fprintf('  (no objective recorded in this file)\n');
end

if isnan(G.feedbackLowpassHz)
    fprintf(2, ['  NOTE: this file predates feedbackLowpassHz being saved, so the\n' ...
                '  cutoff the gain was fitted against is unknown. Set it explicitly at\n' ...
                '  the call site, or re-run simulations/gains_fitIaGain.m.\n']);
end

if ~isempty(extrafusal_config) && ~isempty(fieldnames(G.extrafusal_config))
    warnOnConfigDrift(G.extrafusal_config, extrafusal_config);
end

if ~isempty(sarcC_phaseShift_pct) && ~isnan(G.sarcC_phaseShift_pct) && ...
        abs(G.sarcC_phaseShift_pct - sarcC_phaseShift_pct) > 1e-6
    fprintf(2, ['  NOTE: this gain was fitted with gamma static at %.2f%% of the cycle,\n' ...
                '  but this run puts it at %.2f%%. The gain acts on r, and r depends on\n' ...
                '  the gamma-static drive, so it does not transfer between phases.\n' ...
                '  Re-run simulations/gains_fitIaGain.m at this phase.\n'], ...
        G.sarcC_phaseShift_pct, sarcC_phaseShift_pct);
end
end

% ------------------------------------------------------------------------
function [f, name] = findMostRecent(searchDirs, stem)
% Newest <stem><date>.mat by the date in the name, not by file mtime --
% copying a file rewrites its mtime but not its date.
    best = -inf; f = ''; name = '';
    for k = 1:numel(searchDirs)
        if ~isfolder(searchDirs{k}), continue; end
        d = dir(fullfile(searchDirs{k}, [stem '*.mat']));
        for j = 1:numel(d)
            tok = regexp(d(j).name, '_(\d{8})\.mat$', 'tokens', 'once');
            if isempty(tok), continue; end
            v = str2double(tok{1});
            if v > best
                best = v; f = fullfile(d(j).folder, d(j).name); name = d(j).name;
            end
        end
    end
    if isempty(f)
        error(['No %s<date>.mat found in\n  %s\n' ...
               'Run simulations/gains_fitIaGain.m first, ' ...
               'or name a file explicitly.'], ...
               stem, strjoin(unique(searchDirs), [newline '  ']));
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
        fprintf(2, ['  NOTE: the r-difference gain was fitted under a different ' ...
                    'extrafusal condition:\n%s\n' ...
                    '  Re-run simulations/gains_fitIaGain.m at this condition\n' ...
                    '  if the gain is meant to be matched to it.\n'], strjoin(msg, newline));
    end
end

function v = getFieldOr(S, fn, dflt)
    if isfield(S, fn), v = S.(fn); else, v = dflt; end
end
