function C = getIdealSineCondition(resultsName, solIdx, gammaDynamicOff)
% Pull the COMPLETE input condition of an IdealSine optimization out of its
% result file, so a downstream script reproduces that condition exactly instead
% of re-typing it: MTU length drive, extrafusal (alpha) activation drive, the
% tendon/passive properties, and the optimized gamma drive.
%
%   C = getIdealSineCondition(resultsName, solIdx, gammaDynamicOff)
%
%   resultsName      file name of a HybridOptResultsSim*_IdealSine_grid*.mat
%                    (in data/simulations)
%   solIdx           row of X_opt to use. [] = best (lowest cost).
%                    The manuscript uses solution 7: solutions 1-5 buy a 4%
%                    cost advantage by holding gamma static at 100% activation
%                    for a fifth of the cycle, a parameter-bound artifact;
%                    solution 7 reaches the same fit with gamma static
%                    peaking at 98%.
%   gammaDynamicOff  true (default) = force the gamma-dynamic preset to zero.
%                    Figure 3 and the gain fits use gamma dynamic OFF, even
%                    though the Figure 1E optimum itself has it on;
%                    passing false returns the optimum's own gamma dynamic.
%
% Returns
%   C.extrafusal_config   COMPLETE extrafusal struct, ready to assign straight
%                         to simConfig.extrafusal. The MTU/alpha fields come
%                         from the saved extrafusal_config; the tendon and
%                         passive-force fields are read back off the sarcE that
%                         actually ran (the optimization script never set them,
%                         so they came from getDefaultSarcE and would otherwise
%                         have to be guessed).
%   C.cycle_period, C.act_freq, C.sineStart
%   C.sarcC_initial_act, C.sarcC_activating_act, C.sarcC_phaseShift_pct
%   C.sarcB_initial_act, C.sarcB_activating_act, C.gDynOnPct, C.gDynOffPct
%                         gamma drive in ACTIVATION PERCENT (not pCa)
%   C.solIdx, C.cost, C.sourceFile, C.git_hash, C.ActCurve
%
% Anything the caller cannot inherit -- the activation curve, the time base --
% is checked against this run and any difference is warned about.

if nargin < 2, solIdx = []; end
if nargin < 3 || isempty(gammaDynamicOff), gammaDynamicOff = true; end

paths = getProjectPaths();
f = fullfile(paths.simulations, resultsName);
if ~isfile(f), error('IdealSine results not found: %s', resultsName); end
S = load(f);

if isempty(solIdx), [~, solIdx] = min(S.F); end
x = S.X_opt(solIdx, :);
% x = [sarcB.activating_pCa, gDynOnPct, gDynOffPct, sarcC.initial_pCa, sarcC.activating_pCa, phaseShift_s]

pcaC2act = createFineGrid(S.pCatoAct.pCaList, S.pCatoAct.fracBoundNormC);   % chain
pcaB2act = createFineGrid(S.pCatoAct.pCaList, S.pCatoAct.fracBoundNormB);   % bag

C = struct();
C.sourceFile   = resultsName;   % file name only: no local path in saved results
C.solIdx       = solIdx;
C.cost         = S.F(solIdx);
C.cycle_period = S.cycle_period;
C.git_hash     = getFieldOr(S, 'git_hash', '');

%% ---- the drive the optimization ran against ----
E = S.extrafusal_config;                 % MTU + alpha, as configured
sE = S.testDataMTU.sarcE;                % as resolved, incl. getDefaultSarcE fill-in

% tendon / passive properties were never set by the optimization script, so
% they have to be recovered from the fibre that ran, not re-typed
inherit = {'isTendon','tendon_stiffness','passive_force_mode','hsl_slack', ...
           'k_passive','passive_sigma','passive_L'};
for k = 1:numel(inherit)
    if isfield(sE, inherit{k}), E.(inherit{k}) = sE.(inherit{k}); end
end
C.extrafusal_config = E;
C.act_freq  = getFieldOr(S.testDataMTU, 'act_freq', E.act_freq);
C.sineStart = getFieldOr(S.testDataMTU, 'sineStart', 1500);

%% ---- optimized gamma drive, in activation percent ----
C.sarcC_initial_act    = pcaC2act(x(4)) * 100;
C.sarcC_activating_act = pcaC2act(x(5)) * 100;
C.sarcC_phaseShift_pct = x(6) / S.cycle_period * 100;

if gammaDynamicOff
    C.sarcB_initial_act    = 0;
    C.sarcB_activating_act = 0;
    C.gDynOnPct            = 0;
    C.gDynOffPct           = 0;
    C.gammaDynamicOff      = true;
else
    C.sarcB_initial_act    = pcaB2act(9) * 100;      % optimizer fixes the baseline at pCa 9
    C.sarcB_activating_act = pcaB2act(x(1)) * 100;
    C.gDynOnPct            = x(2);
    C.gDynOffPct           = x(3);
    C.gammaDynamicOff      = false;
end

%% ---- provenance of things the caller supplies for itself ----
oc = getFieldOr(S, 'config', struct());
C.ActCurve = struct('SimNo', getFieldOr(oc,'ActCurveSimNo',NaN), ...
                    'Date',  getFieldOr(oc,'ActCurveDate',NaN));
C.time_step = getFieldOr(S, 'time_step', NaN);
C.t_end     = lastOr(getFieldOr(S, 't', []), NaN);

fprintf(['Condition from %s (solution %d, cost %.6f):\n' ...
         '  MTU           %g nm, %g%% amplitude, %g Hz\n' ...
         '  alpha         %g -> %g %%, %g Hz, phase %g %% of cycle\n' ...
         '  gamma static  %.2f -> %.2f %%, phase %.2f %% of cycle\n' ...
         '  gamma dynamic %.2f -> %.2f %%, ON %.2f-%.2f %%%s\n'], ...
    resultsName, C.solIdx, C.cost, ...
    E.hs_length, E.mtu_amplitude_pct, E.mtu_freq, ...
    E.initial_act, E.activating_act, E.act_freq, E.act_phaseShift_pct, ...
    C.sarcC_initial_act, C.sarcC_activating_act, C.sarcC_phaseShift_pct, ...
    C.sarcB_initial_act, C.sarcB_activating_act, C.gDynOnPct, C.gDynOffPct, ...
    conditionalStr(gammaDynamicOff, '  (forced OFF for this condition)', ''));

warnOnEnvironmentDrift(C, sE);
end

% ------------------------------------------------------------------------
function warnOnEnvironmentDrift(C, sE)
% The caller builds its own activation curve and time base; those cannot be
% inherited through extrafusal_config, so check them instead of assuming.
    cfg = getSimulationConfig();
    msg = {};
    if ~isnan(C.ActCurve.Date) && ...
       ~isequal([C.ActCurve.SimNo C.ActCurve.Date], [cfg.ActCurveSimNo cfg.ActCurveDate])
        msg{end+1} = sprintf('    activation curve  optimization ActCurveSim%d%d, this run ActCurveSim%d%d', ...
            C.ActCurve.SimNo, C.ActCurve.Date, cfg.ActCurveSimNo, cfg.ActCurveDate); %#ok<AGROW>
    end
    if ~isnan(C.time_step) && ~isequal(C.time_step, cfg.time_step)
        msg{end+1} = sprintf('    time_step         optimization %g, this run %g', ...
            C.time_step, cfg.time_step); %#ok<AGROW>
    end
    if ~isnan(C.t_end) && ~isequal(C.t_end, cfg.t_end)
        msg{end+1} = sprintf('    t_end             optimization %g, this run %g', ...
            C.t_end, cfg.t_end); %#ok<AGROW>
    end
    % referenceAlphaSim hard-codes these two rather than reading them from the
    % config struct, so a saved run that used different values cannot be
    % reproduced by handing back extrafusal_config alone
    hard = struct('power_stroke', 2.5, 'compliance_factor', 0.5);
    fn = fieldnames(hard);
    for k = 1:numel(fn)
        if isfield(sE, fn{k}) && ~isequal(sE.(fn{k}), hard.(fn{k}))
            msg{end+1} = sprintf(['    %-17s optimization %g, but referenceAlphaSim ' ...
                'hard-codes %g'], fn{k}, sE.(fn{k}), hard.(fn{k})); %#ok<AGROW>
        end
    end
    if ~isempty(msg)
        fprintf(2, ['  NOTE: this run does not match the optimization in:\n%s\n' ...
                    '  These are not carried by extrafusal_config -- fix them at the\n' ...
                    '  call site if the conditions are meant to be identical.\n'], ...
                    strjoin(msg, newline));
    end
end

function v = lastOr(x, dflt)
    if isempty(x), v = dflt; else, v = x(end); end
end

function v = getFieldOr(S, fn, dflt)
    if isfield(S, fn), v = S.(fn); else, v = dflt; end
end

function s = conditionalStr(c, a, b)
    if c, s = a; else, s = b; end
end
