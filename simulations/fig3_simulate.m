% FIG3_SIMULATE  Ia versus PD feedback against ramp and trip perturbations (Figure 3).
%
% The condition is the Figure 1E optimum (solution 7) with gamma dynamic off
% and gamma static phase-locked to alpha. Each perturbation is simulated four
% times: unperturbed reference, perturbed with no feedback, perturbed with Ia
% feedback, perturbed with PD feedback.
%
%   Ia feedback  receptor potential minus the unperturbed reference, low-passed
%                at 10 Hz, times the Ia gain (gains_fitIaGain.m), added to alpha
%   PD feedback  fascicle length error and its derivative, low-passed at 10 Hz,
%                weighted by the PD gains (gains_fitPdGains.m), added to alpha
% Each gain is run under the filter it was fitted with; the cutoff is read from
% its gain file.
%
% Stage A, panels A-C: time series at 2% L0.
%   A  ramp (slow stretch during lengthening, 82.7-140.2% of the cycle)
%   B  trip (fast stretch during shortening, 35.2-50.2% of the cycle)
%   C  ramp and trip in one trial, with gamma static leading alpha by a quarter
%      cycle while the Ia reference is still the locked-phase one: an
%      efference copy that has not followed the change in gamma drive. The
%      Ia difference signal is then non-zero all cycle, so the controller acts
%      before any perturbation arrives. PD is not run in this column: it acts
%      on length error, never sees gamma, and would repeat columns A and B.
% Stage B, panels D-E: the locked condition swept over perturbation magnitude,
%   densely up to where alpha saturates (0.04 L0) and sparsely above it.
%   Scored over the perturbation only: RMSE of fascicle length for the ramp,
%   peak fascicle error for the trip, both relative to the reference.
%
% The trip is placed in the first shortening phase (pulseCycleShift = -1) so a
% full cycle of recovery is visible on the 0-150% axis.
%
% Inputs   data/simulations/HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat
%          data/simulations/PdGainOptimization_sine_lpf10Hz_20260910.mat
%          data/simulations/DifferenceGainOptimization_sine_20260816.mat
%          data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/Figure4Conditions_pdSineLpf10Hz_<today>.mat
%          (named with the preprint's figure number)
% Runtime  about 10 min (see README)
% Next     fig3DE_gammaStaticVariants.m, then figures/plotFig3.m

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();
time_step = config.time_step;
t = 0:time_step:config.t_end;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Settings (manuscript values)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

idealSineResults = 'HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat';
idealSineSolIdx  = 7;
gammaDynamicOff  = true;      % Figure 3 is the gamma-dynamic-off condition
pdGainResults    = 'PdGainOptimization_sine_lpf10Hz_20260910.mat';   % from gains_fitPdGains.m
rGainResults     = 'DifferenceGainOptimization_sine_20260816.mat';   % from gains_fitIaGain.m
% [] = run the PD arm under the cutoff its gains were fitted with (manuscript).
% A number runs the same gains through a different cutoff instead; the output
% is then tagged _sameGains_ so it cannot be mistaken for a refit.
pdLowpassOverrideHz = [];

baselineMagnitude = 0.02;     % panels A-C, L0
% Dense up to 0.04 L0, where the trip first saturates alpha; 0.06 and 0.10 show
% the saturated regime.
sweepMagnitudes   = [0.005 0.01 0.015 0.02 0.025 0.03 0.035 0.04 0.06 0.10];

rampOffsetSteps  = 50;        % ramp starts this many steps after the first trough
pulseCycleShift  = -1;        % trip in the first shortening phase
pdFeedbackDelay  = 0;
% Score over the perturbation only, so the metric and the plotted 0-150% window
% describe the same interval.
tailSteps        = 0;

% column C: gamma static phase lead, feedback reference left at the locked phase
leadOffsetPct    = 25;        % quarter cycle earlier than alpha

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% End of settings
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

runDate = str2double(datestr(now,'yyyymmdd'));
outDir = paths.regenerated;

acName = sprintf('ActCurveSim%d%d.mat', config.ActCurveSimNo, config.ActCurveDate);
pCatoAct = load(fullfile(paths.model, acName));
E2A = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormE);
E2P = createFineGrid(pCatoAct.fracBoundNormE, pCatoAct.pCaList);
C2A = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormC);
C2P = createFineGrid(pCatoAct.fracBoundNormC, pCatoAct.pCaList);
B2A = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormB);
B2P = createFineGrid(pCatoAct.fracBoundNormB, pCatoAct.pCaList);

%% ---- condition: Figure 1E optimum, gamma static phase-locked to alpha ----
C = getIdealSineCondition(idealSineResults, idealSineSolIdx, gammaDynamicOff);
C.sarcC_phaseShift_pct_optimized = C.sarcC_phaseShift_pct;
C.sarcC_phaseShift_pct = C.extrafusal_config.act_phaseShift_pct;
fprintf('Gamma static phase locked to alpha: %.2f%% (optimum was %.2f%%)\n', ...
    C.sarcC_phaseShift_pct, C.sarcC_phaseShift_pct_optimized);
hsL = C.extrafusal_config.hs_length;

%% ---- gains ----
RG = getRDifferenceGainFromOptimization(rGainResults, C.extrafusal_config, C.sarcC_phaseShift_pct);
rDifferenceGain   = RG.rDifferenceGain;
feedbackLowpassHz = RG.feedbackLowpassHz;
if isnan(feedbackLowpassHz)
    error(['The r-gain file does not record feedbackLowpassHz. Re-run ' ...
           'gains_fitIaGain.m.']);
end
PG = getPdGainsFromOptimization(pdGainResults, C.extrafusal_config);
pdGains = PG.pdGains;
pdFeedbackLowpassHz = PG.feedbackLowpassHz;      % 10 Hz for the manuscript gains
% file tag names the PD variant; the manuscript gains give 'pdSineLpf10Hz_'
fitTag = ''; if contains(PG.fittedOn, 'sine'), fitTag = 'Sine'; end
fileTag = 'pdSineLpf10Hz_';
if ~isempty(pdLowpassOverrideHz)
    fprintf(2, ['PD cutoff OVERRIDDEN: gains fitted at %g Hz, run at %g Hz. This is a fixed ' ...
                'reference controller, not a refit.\n'], pdFeedbackLowpassHz, pdLowpassOverrideHz);
    pdFeedbackLowpassHz = pdLowpassOverrideHz;
    fileTag = sprintf('pd%sLpf%gHz_sameGains_', fitTag, pdFeedbackLowpassHz);
elseif pdFeedbackLowpassHz > 0
    fileTag = sprintf('pd%sLpf%gHz_', fitTag, pdFeedbackLowpassHz);
elseif ~isempty(fitTag)
    fileTag = sprintf('pd%s_', fitTag);
end
if pdFeedbackLowpassHz > 0
    fprintf('PD error low-passed at %g Hz -> Figure4Conditions_%s<date>.mat\n', pdFeedbackLowpassHz, fileTag);
end

simConfig = struct('extrafusal',C.extrafusal_config, ...
    'sarcC_initial_pCa',C2P(C.sarcC_initial_act/100), ...
    'sarcC_activating_pCa',C2P(C.sarcC_activating_act/100), ...
    'sarcC_phaseShift_pct',C.sarcC_phaseShift_pct, ...
    'sarcB_initial_pCa',B2P(C.sarcB_initial_act/100), ...
    'sarcB_activating_pCa',B2P(C.sarcB_activating_act/100), ...
    'gDynOnPct',C.gDynOnPct,'gDynOffPct',C.gDynOffPct, ...
    'cycle_period',C.cycle_period,'act_freq',C.act_freq, ...
    'sarcE_ActToPcaGridded',E2P,'sarcC_ActToPcaGridded',C2P, ...
    'sarcC_pCaToActGridded',C2A,'sarcB_pCaToActGridded',B2A);

%% ---- reference (shared by both stages) ----
fprintf('\n===== reference =====\n');
[initData, sineStart, cdl] = referenceAlphaSim(t, E2P, C2P, simConfig);
refData = differenceFeedbackAlphaSim_r_lpf(t, initData, zeros(size(t)), 0, ...
    E2P, sineStart, cdl, 0, mkFb(feedbackLowpassHz, [], []));
refHs = refData.mtData.hs_length;
refLen = refHs/1300;
normStd = struct('position',std(refLen),'velocity',std([0 diff(refLen)]/time_step));
[refData.t_firing, refData.r_IFR] = integrateAndFire_v2(refData.r_t, refData.r, 0);
fprintf('  mean r %.4f | r gain %.4f at %g Hz | PD Kp %.4f Kd %.4f at %g Hz\n', ...
    mean(refData.r), rDifferenceGain, feedbackLowpassHz, pdGains.Kp, pdGains.Kd, pdFeedbackLowpassHz);

types = {'ramp','pulse'};

%% ================= STAGE A: panels A/B/C =================
% Each column declares its gamma-static phase, which reference r the feedback
% compares against, and its perturbation. Columns A and B are the locked
% condition; column C is the phase-lead / stale-reference case.
% runPD is false for column C: that column is about what an unmatched efference
% copy does to the Ia loop, and PD (which acts on length error and never sees
% gamma) would just repeat column A/B's PD trace with no added information.
COL = struct('label',{'A','B','C'}, ...
             'type',{'ramp','pulse','both'}, ...
             'variant',{'locked','locked','lead'}, ...
             'gammaPhasePct',{C.sarcC_phaseShift_pct, C.sarcC_phaseShift_pct, ...
                              C.sarcC_phaseShift_pct + leadOffsetPct}, ...
             'refIsLocked',{true,true,true}, ...   % column C deliberately reuses the locked r
             'runPD',{true,true,false});

fprintf('\n===== STAGE A: %d columns at %.3f L0 =====\n', numel(COL), baselineMagnitude);
A = struct('label',{},'type',{},'variant',{},'gammaPhasePct',{},'magnitude',{}, ...
           'perturbConfig',{},'cdl_perturbed',{},'refData',{}, ...
           'noFb',{},'rFb',{},'pdFb',{},'refIsLocked',{},'runPD',{});

rLockedRef = refData.r;      % the phase-50% unperturbed r -- the fixed reference

for ci = 1:numel(COL)
    K = COL(ci);

    % gamma static for this column; everything else is the inherited condition
    if strcmp(K.variant,'locked')
        initC = initData; sineStartC = sineStart; cdlC = cdl;
        refC = refData; refHsC = refHs; normStdC = normStd;
    else
        sC = simConfig; sC.sarcC_phaseShift_pct = K.gammaPhasePct;
        [initC, sineStartC, cdlC] = referenceAlphaSim(t, E2P, C2P, sC);
        refC = differenceFeedbackAlphaSim_r_lpf(t, initC, zeros(size(t)), 0, ...
            E2P, sineStartC, cdlC, 0, mkFb(feedbackLowpassHz, [], []));
        [refC.t_firing, refC.r_IFR] = integrateAndFire_v2(refC.r_t, refC.r, 0);
        refHsC = refC.mtData.hs_length;
        rl = refHsC/1300;
        normStdC = struct('position',std(rl),'velocity',std([0 diff(rl)]/time_step));
    end

    [cdlP, pc] = buildPerturb(cdlC, K.type, baselineMagnitude, sineStartC, ...
        simConfig.cycle_period, time_step, hsL, rampOffsetSteps, pulseCycleShift);
    [p0,p1] = windowOf(pc, K.type);
    fbR  = mkFb(feedbackLowpassHz, p0, p1);
    fbPD = fbR; fbPD.perturbPdGains = pdGains;
    fbPD.pdFeedbackLowpassHz = pdFeedbackLowpassHz;   % its own field; feedbackLowpassHz is the r arm's

    % which r the controller compares against
    rRef = rLockedRef;                       % fixed / locked-phase reference
    if ~K.refIsLocked, rRef = refC.r; end    % updated reference (not used in Figure 3)

    noFb = differenceFeedbackAlphaSim_r_lpf(t, initC, rRef, 0, ...
        E2P, sineStartC, cdlP, 0, fbR);
    rFb  = differenceFeedbackAlphaSim_r_lpf(t, initC, rRef, rDifferenceGain, ...
        E2P, sineStartC, cdlP, 1, fbR);
    pdFb = [];
    if K.runPD
        pdFb = pdFeedbackAlphaSim(t, initC, refHsC, pdGains, normStdC, ...
            E2P, sineStartC, cdlP, 1, fbPD, pdFeedbackDelay);
        [pdFb.t_firing, pdFb.r_IFR] = integrateAndFire_v2(pdFb.r_t, pdFb.r, 0);
        pdFb = addAct(pdFb, E2A, C2A, B2A);
    end
    noFb = addAct(noFb, E2A, C2A, B2A);
    rFb  = addAct(rFb,  E2A, C2A, B2A);

    A(ci) = struct('label',K.label,'type',K.type,'variant',K.variant, ...
        'gammaPhasePct',K.gammaPhasePct,'magnitude',baselineMagnitude, ...
        'perturbConfig',pc,'cdl_perturbed',cdlP,'refData',refC, ...
        'noFb',noFb,'rFb',rFb,'pdFb',pdFb,'refIsLocked',K.refIsLocked, ...
        'runPD',K.runPD);

    if strcmp(K.type,'both')
        fprintf(['  %s %-5s gamma %s (phase %.0f%%) | pulse %.1f-%.1f%%, ramp %.1f-%.1f%% ' ...
                 '| peak alpha r %.3f, PD %.3f\n'], K.label, K.type, K.variant, K.gammaPhasePct, ...
            pctCycle(pc.pulse_start,sineStartC,simConfig.cycle_period,time_step), ...
            pctCycle(pc.pulse_end,  sineStartC,simConfig.cycle_period,time_step), ...
            pctCycle(pc.ramp_start, sineStartC,simConfig.cycle_period,time_step), ...
            pctCycle(pc.ramp_end,   sineStartC,simConfig.cycle_period,time_step), ...
            max(rFb.sarcE.act), pdPeak(pdFb));
    else
        fprintf('  %s %-5s gamma %s (phase %.0f%%) | window %.1f-%.1f%% | peak alpha r %.3f, PD %.3f\n', ...
            K.label, K.type, K.variant, K.gammaPhasePct, ...
            pctCycle(p0,sineStartC,simConfig.cycle_period,time_step), ...
            pctCycle(p1,sineStartC,simConfig.cycle_period,time_step), ...
            max(rFb.sarcE.act), pdPeak(pdFb));
    end
end

%% ================= STAGE B: panels D/E =================
nM = numel(sweepMagnitudes);
fprintf('\n===== STAGE B: %d magnitudes x %d types =====\n', nM, numel(types));
SW = struct('type',{},'magnitude',{},'perturbConfig',{},'noFb',{},'rFb',{},'pdFb',{});
for ti = 1:numel(types)
    res = cell(1,nM);
    parfor mi = 1:nM
        [cdlP, pc] = buildPerturb(cdl, types{ti}, sweepMagnitudes(mi), sineStart, ...
            simConfig.cycle_period, time_step, hsL, rampOffsetSteps, pulseCycleShift);
        [p0,p1] = windowOf(pc, types{ti});
        fbR  = mkFb(feedbackLowpassHz, p0, p1);
        fbPD = fbR; fbPD.perturbPdGains = pdGains;
        fbPD.pdFeedbackLowpassHz = pdFeedbackLowpassHz;

        dn = differenceFeedbackAlphaSim_r_lpf(t, initData, refData.r, 0, E2P, sineStart, cdlP, 0, fbR);
        dr = differenceFeedbackAlphaSim_r_lpf(t, initData, refData.r, rDifferenceGain, E2P, sineStart, cdlP, 1, fbR);
        dp = pdFeedbackAlphaSim(t, initData, refHs, pdGains, normStd, E2P, sineStart, cdlP, 1, fbPD, pdFeedbackDelay);
        res{mi} = struct('pc',pc,'noFb',slim(dn),'rFb',slim(dr),'pdFb',slim(dp));
    end
    for mi = 1:nM
        SW(end+1) = struct('type',types{ti},'magnitude',sweepMagnitudes(mi), ...
            'perturbConfig',res{mi}.pc,'noFb',res{mi}.noFb,'rFb',res{mi}.rFb, ...
            'pdFb',res{mi}.pdFb); %#ok<SAGROW>
    end
    fprintf('  %s done\n', types{ti});
end

%% ---- sweep metrics: RMSE (panel D) and peak error (panel E), both as %% L0 ----
L0 = 1300;
M = struct();
for ti = 1:numel(types)
    for mi = 1:nM
        S = SW(strcmp({SW.type},types{ti}) & [SW.magnitude]==sweepMagnitudes(mi));
        [p0,p1] = windowOf(S.perturbConfig, types{ti});
        w = p0:min(p1+tailSteps, numel(t));
        for f = {'noFb','rFb','pdFb'}
            e = S.(f{1}).hs_length(w) - refHs(w);
            M.(types{ti}).rmsePct.(f{1})(mi) = 100*sqrt(mean(e.^2))/L0;
            M.(types{ti}).peakPct.(f{1})(mi) = 100*max(abs(e))/L0;
            M.(types{ti}).peakAlpha.(f{1})(mi) = max(S.(f{1}).act(w));
        end
    end
end
fprintf('\n%-6s %8s | %-26s | %-26s | %s\n','type','mag', ...
    'RMSE [%L0] noFb/r/PD','peak err [%L0] noFb/r/PD','peak alpha r (sat?)');
for ti = 1:numel(types)
    for mi = 1:nM
        m = M.(types{ti});
        sat = ''; if m.peakAlpha.rFb(mi) >= 0.999, sat = ' *'; end
        fprintf('%-6s %8.3f | %7.3f %7.3f %7.3f    | %7.3f %7.3f %7.3f    | %.3f%s\n', ...
            types{ti}, sweepMagnitudes(mi), ...
            m.rmsePct.noFb(mi), m.rmsePct.rFb(mi), m.rmsePct.pdFb(mi), ...
            m.peakPct.noFb(mi), m.peakPct.rFb(mi), m.peakPct.pdFb(mi), ...
            m.peakAlpha.rFb(mi), sat);
    end
end

%% ---- save ----
fig4 = struct();
fig4.t = t; fig4.time_step = time_step; fig4.sineStart = sineStart; fig4.cdl = cdl;
fig4.cycle_period = simConfig.cycle_period; fig4.L0 = L0; fig4.tailSteps = tailSteps;
fig4.C = C; fig4.pdGains = pdGains; fig4.rDifferenceGain = rDifferenceGain;
fig4.feedbackLowpassHz = feedbackLowpassHz;
fig4.pdFeedbackLowpassHz = pdFeedbackLowpassHz; fig4.pdFeedbackDelay = pdFeedbackDelay;
fig4.pdGainsFittedAtHz = PG.feedbackLowpassHz;   % differs from pdFeedbackLowpassHz only under the override
fig4.sources = struct('idealSine',idealSineResults,'idealSineSolIdx',idealSineSolIdx, ...
                      'pdGain',PG.sourceFile,'rGain',RG.sourceFile);
fig4.refData = refData; fig4.normStd = normStd;
fig4.baselineMagnitude = baselineMagnitude; fig4.sweepMagnitudes = sweepMagnitudes;
fig4.types = types; fig4.rampOffsetSteps = rampOffsetSteps;
fig4.pulseCycleShift = pulseCycleShift;
fig4.COL = COL; fig4.leadOffsetPct = leadOffsetPct; fig4.rLockedRef = rLockedRef;
fig4.A = A; fig4.SW = SW; fig4.metrics = M;
fig4.sarcE_pCaToAct = E2A; fig4.sarcC_pCaToAct = C2A; fig4.sarcB_pCaToAct = B2A;
fig4.git_hash = git_hash; fig4.date = runDate; fig4.ActCurve = acName;

outFile = fullfile(outDir, sprintf('Figure4Conditions_%s%d.mat', fileTag, runDate));
save(outFile,'fig4','-v7.3');
fprintf('\nSaved %s\n', outFile);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function fb = mkFb(lp,a,b)
    fb = struct('usePerturbFeedbackGain',false,'perturbRDifferenceGain',0, ...
        'perturbEnabled',~isempty(a),'perturbStart',a,'perturbEnd',b, ...
        'feedbackLowpassHz',lp);
end

function [cdlP, pc] = buildPerturb(cdl, type, mag, sineStart, cp, dt, hsL, rampOff, pulseShift)
    pc = struct('enable',true,'type',type,'magnitude',mag, ...
        'rampOffsetSteps',rampOff,'pulseCycleShift',pulseShift);
    [cdlP, pc] = getRampPulsePerturbation(cdl, pc, sineStart, cp, dt, hsL);
end

function [p0,p1] = windowOf(pc, type)
    switch type
        case 'ramp',  p0 = pc.ramp_start;  p1 = pc.ramp_end;
        case 'pulse', p0 = pc.pulse_start; p1 = pc.pulse_end;
        case 'both'   % span both, so the feedback window covers the whole trial
            p0 = min(pc.ramp_start, pc.pulse_start);
            p1 = max(pc.ramp_end,   pc.pulse_end);
    end
end

function p = pctCycle(idx, sineStart, cp, dt)
    p = 100*(idx - sineStart)*dt/cp;
end

function v = pdPeak(pdFb)
% NaN when PD was not run for this column, so the printout stays aligned
    if isempty(pdFb), v = NaN; else, v = max(pdFb.sarcE.act); end
end

function D = addAct(D, gE, gC, gB)
    D.sarcE.actToPlot = gE(D.sarcE.pCa);
    D.sarcC.actToPlot = gC(D.sarcC.pCa);
    D.sarcB.actToPlot = gB(D.sarcB.pCa);
end

function s = slim(d)
% the sweep keeps 60 simulations; the full structs carry bin_pops (81 x nSteps
% per fibre) and would make the result file unmanageable.
% Fields are guarded: pdFeedbackAlphaSim returns no spike train (t_firing /
% r_IFR are added afterwards by integrateAndFire_v2), and panels D/E need only
% length and activation anyway.
    s = struct('hs_length',d.mtData.hs_length,'act',d.sarcE.act,'r',d.r, ...
               't_firing',[],'r_IFR',[],'fb',[]);
    if isfield(d,'t_firing'), s.t_firing = d.t_firing; end
    if isfield(d,'r_IFR'),    s.r_IFR    = d.r_IFR;    end
    if isfield(d,'sarcE_feedback_component'), s.fb = d.sarcE_feedback_component; end
end
