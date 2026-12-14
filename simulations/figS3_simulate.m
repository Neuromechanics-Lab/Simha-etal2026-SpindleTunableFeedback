% FIGS3_SIMULATE  Feedforward versus feedback control of alpha (Figure S3).
%
% Four closed-loop simulations of the Figure 2 muscle (1.5 Hz, 1% L0 sinusoid
% at 1280 nm, with tendon) in which alpha is a weighted sum of a feedforward
% sinusoid (48-76% activation) and direct Ia feedback (receptor potential,
% low-passed at 10 Hz). Gamma static swings 50 to 95% activation; gamma dynamic
% is off. Only the weights and the gamma static phase differ:
%   1  pure feedforward      ffW 1,   fbW 0      gamma static phase 55%   panel B
%   2  pure feedback         ffW 0,   fbW 1.5    gamma static phase 55%   panel C
%   3  mixed                 ffW 0.5, fbW 0.75   gamma static phase 55%   panels D, E
%   4  mixed, shifted gamma  ffW 0.5, fbW 0.75   gamma static phase 5%    panel E
% Each condition is run with and without feedback (initializeFeedbackSimulation
% -> feedbackDrivenAlphaSim).
%
% Input    data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/IaFbControlTimeSeriesSim{1..4}_<today>.mat
% Runtime  about 3 min (see README)
% Next     figures/plotFigS3.m

clear

%% ===================== Conditions (manuscript values) =====================
newDate = str2double(datestr(now, 'yyyymmdd'));

% --- shared across all four conditions ---
common.extrafusal = struct( ...
    'mtu_amplitude_pct', 1, 'mtu_freq', 1.5, 'hs_length', 1280, ...
    'initial_act', 48, 'activating_act', 76, 'act_freq', 1.5, ...
    'act_phaseShift_pct', 50, ...
    'isTendon', 1, 'tendon_stiffness', 5000, ...
    'passive_force_mode', 'exponential', 'hsl_slack', 850, ...
    'k_passive', 10, 'passive_sigma', 1, 'passive_L', 45);
common.gStat_act   = [50 95];   % chain activation [initial peak] %
common.gDyn_act    = [0 0];     % gamma dynamic off in all four
common.gDynOnPct   = 0;
common.gDynOffPct  = 0;
common.useReference     = false;   % direct Ia feedback (no efference copy)
common.useIFRFeedback   = false;   % continuous r feedback, not spike-based
common.runNoFeedbackSim = true;    % also run the fb_OFF comparison
common.usePerturbFeedbackGain = false;
common.perturbFeedbackWeight  = 1;
common.perturbEnable = false;      % no perturbation in Figure S3
% Low-pass on the Ia signal that drives alpha, the same 10 Hz cutoff as in
% Figures 3 and 4. Only the control path is filtered; r and Ia are not.
common.feedbackLowpassHz = 10;

% --- per condition ---
k = 0;
k=k+1; C(k).name='pure feedforward';       C(k).ffW=1.0; C(k).fbW=0.00; C(k).gStat_phase_pct=55;
k=k+1; C(k).name='pure feedback';          C(k).ffW=0.0; C(k).fbW=1.50; C(k).gStat_phase_pct=55;
k=k+1; C(k).name='mixed FF/FB';            C(k).ffW=0.5; C(k).fbW=0.75; C(k).gStat_phase_pct=55;
k=k+1; C(k).name='mixed, gamma phase 5%';  C(k).ffW=0.5; C(k).fbW=0.75; C(k).gStat_phase_pct=5;
%% ==================================================================

addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();
t = 0:config.time_step:config.t_end;

outDir = paths.regenerated;

acName = sprintf('ActCurveSim%d%d.mat', config.ActCurveSimNo, config.ActCurveDate);
acFile = fullfile(paths.model, acName);
pCatoAct = load(acFile);
fprintf('Activation curve: %s\n', acFile);

sarcE_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormE);
sarcE_ActToPcaGridded = createFineGrid(pCatoAct.fracBoundNormE, pCatoAct.pCaList);
sarcC_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormC);
sarcC_ActToPcaGridded = createFineGrid(pCatoAct.fracBoundNormC, pCatoAct.pCaList);
sarcB_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormB);
sarcB_ActToPcaGridded = createFineGrid(pCatoAct.fracBoundNormB, pCatoAct.pCaList);

cycle_period = 1 / common.extrafusal.mtu_freq;
act_freq     = common.extrafusal.act_freq;

% perturbation is disabled for Figure 3, but the feedback functions expect the
% config, so build a disabled one once
perturbConfig = struct('enable', common.perturbEnable, 'type', 'none');
perturbFbConfig = struct('usePerturbFeedbackGain', common.usePerturbFeedbackGain, ...
    'perturbFeedbackWeight', common.perturbFeedbackWeight, ...
    'perturbEnabled', common.perturbEnable, 'perturbStart', [], 'perturbEnd', [], ...
    'feedbackLowpassHz', common.feedbackLowpassHz);

fprintf('\n%-26s %6s %6s %10s %10s\n','condition','ffW','fbW','gStatPh','Ia mean');
for i = 1:numel(C)
    c = C(i);
    tic

    simConfig = struct();
    simConfig.extrafusal            = common.extrafusal;
    simConfig.sarcC_initial_pCa     = sarcC_ActToPcaGridded(common.gStat_act(1)/100);
    simConfig.sarcC_activating_pCa  = sarcC_ActToPcaGridded(common.gStat_act(2)/100);
    simConfig.sarcC_phaseShift_pct  = c.gStat_phase_pct;
    simConfig.sarcB_initial_pCa     = sarcB_ActToPcaGridded(common.gDyn_act(1)/100);
    simConfig.sarcB_activating_pCa  = sarcB_ActToPcaGridded(common.gDyn_act(2)/100);
    simConfig.gDynOnPct             = common.gDynOnPct;
    simConfig.gDynOffPct            = common.gDynOffPct;
    simConfig.cycle_period          = cycle_period;
    simConfig.act_freq              = act_freq;
    simConfig.sarcE_ActToPcaGridded = sarcE_ActToPcaGridded;
    simConfig.sarcC_ActToPcaGridded = sarcC_ActToPcaGridded;
    simConfig.sarcC_pCaToActGridded = sarcC_pCaToActGridded;
    simConfig.sarcB_pCaToActGridded = sarcB_pCaToActGridded;

    % initialise (direct Ia mode), then reference / no-feedback / feedback
    [initData, sineStart, cdl] = initializeFeedbackSimulation(t, simConfig);
    cdl_perturbed = cdl;   % no perturbation in Figure 3

    refData     = feedbackDrivenAlphaSim(t, initData, c.fbW, c.ffW, ...
                    sarcE_ActToPcaGridded, sineStart, cdl, 1, common.useReference, perturbFbConfig);
    fb_OFF_Data = [];
    if common.runNoFeedbackSim
        fb_OFF_Data = feedbackDrivenAlphaSim(t, initData, 0, 1, ...
                    sarcE_ActToPcaGridded, sineStart, cdl_perturbed, 0, common.useReference, perturbFbConfig);
    end
    fb_ON_Data  = feedbackDrivenAlphaSim(t, initData, c.fbW, c.ffW, ...
                    sarcE_ActToPcaGridded, sineStart, cdl_perturbed, 1, common.useReference, perturbFbConfig);

    % pCa -> activation for plotting
    fb_ON_Data = addActFields(fb_ON_Data, sarcE_pCaToActGridded, sarcC_pCaToActGridded, sarcB_pCaToActGridded);
    if ~isempty(fb_OFF_Data)
        fb_OFF_Data = addActFields(fb_OFF_Data, sarcE_pCaToActGridded, sarcC_pCaToActGridded, sarcB_pCaToActGridded);
    end

    [t_firing, r_IFR] = integrateAndFire_v2(fb_ON_Data.r_t, fb_ON_Data.r, 0);

    results = struct();
    results.t = t; results.sineStart = sineStart;
    results.cycle_period = cycle_period; results.act_freq = act_freq;
    results.config = struct( ...
        'useReference', common.useReference, 'runNoFeedbackSim', common.runNoFeedbackSim, ...
        'useIFRFeedback', common.useIFRFeedback, 'extrafusal', common.extrafusal, ...
        'sarcC_initial_act', common.gStat_act(1), 'sarcC_activating_act', common.gStat_act(2), ...
        'sarcC_phaseShift_pct', c.gStat_phase_pct, ...
        'sarcB_initial_act', common.gDyn_act(1), 'sarcB_activating_act', common.gDyn_act(2), ...
        'gDynOnPct', common.gDynOnPct, 'gDynOffPct', common.gDynOffPct, ...
        'feedbackWeight', c.fbW, 'feedforwardWeight', c.ffW, ...
        'usePerturbFeedbackGain', common.usePerturbFeedbackGain, ...
        'perturbFeedbackWeight', common.perturbFeedbackWeight, ...
        'feedbackLowpassHz', common.feedbackLowpassHz, ...
        'perturbConfig', perturbConfig, 'caseName', c.name, 'ActCurve', acName);
    results.cdl = cdl; results.cdl_perturbed = cdl_perturbed;
    results.fb_ON_Data = fb_ON_Data; results.fb_OFF_Data = fb_OFF_Data;
    results.spindleResults = struct('r_t', fb_ON_Data.r_t, 'r', fb_ON_Data.r, ...
        'rs', fb_ON_Data.rs, 'rd', fb_ON_Data.rd, 't_firing', t_firing, 'r_IFR', r_IFR);
    results.simTime = toc; results.date = newDate; results.simNo = i;
    results.git_hash = git_hash; results.pCatoAct = pCatoAct;

    save(fullfile(outDir, sprintf('IaFbControlTimeSeriesSim%d_%d.mat', i, newDate)), 'results', '-v7.3');
    fprintf('%-26s %6g %6g %9g%% %10.1f\n', c.name, c.ffW, c.fbW, c.gStat_phase_pct, ...
        mean(r_IFR(isfinite(r_IFR))));   % r_IFR(1) is Inf by construction
end
fprintf('\nSaved %d conditions (date %d) to %s\n', numel(C), newDate, outDir);

%% ------------------------------------------------------------------
function D = addActFields(D, gE, gC, gB)
    D.sarcE.actToPlot = gE(D.sarcE.pCa);  D.sarcE.act = D.sarcE.actToPlot;
    D.sarcC.actToPlot = gC(D.sarcC.pCa);  D.sarcC.act = D.sarcC.actToPlot;
    D.sarcB.actToPlot = gB(D.sarcB.pCa);  D.sarcB.act = D.sarcB.actToPlot;
end
