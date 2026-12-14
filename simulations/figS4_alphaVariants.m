% FIGS4_ALPHAVARIANTS  Alpha variants swept over perturbation magnitude (Figure S4).
%
% The alpha counterpart of fig3DE_gammaStaticVariants.m: the feedforward alpha
% drive is changed while gamma static stays at the locked condition's waveform
% (so for lead and lag, gamma is no longer locked to alpha). Does a change in
% alpha behave like the change in gamma static of Figure 3?
%
% Variants: locked (alpha unchanged), lead (+25% of the cycle), lag (-25%),
% tonic (zero amplitude, held at the baseline level). Reference conventions as
% in fig3DE_gammaStaticVariants.m:
%   matched  reference receptor potential recomputed with the variant's alpha
%   fixed    reference is the locked condition's unperturbed receptor potential
%
% Scoring. Unlike gamma static, alpha moves the muscle, so the unperturbed
% trajectory differs per variant. Two scorings are stored:
%   own      against the variant's own unperturbed trajectory (plotted)
%   locked   against the locked condition's unperturbed trajectory
% Otherwise as Figure 3 D-E: RMSE (ramp) and peak error (trip), % L0, over the
% perturbation only. Magnitude 0 is simulated.
%
% The script also runs an alpha-lead analogue of Figure 3 column C (ramp and
% trip in one trial at 0.02 L0, fixed reference). It is saved but not in the
% manuscript.
%
% Check: the locked variant and the no-feedback arm must reproduce
% GammaStaticSweepBothRefs_20260927.mat exactly; the script stops without
% saving otherwise.
%
% Inputs   data/simulations/HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat
%          data/simulations/DifferenceGainOptimization_sine_20260816.mat
%          data/simulations/GammaStaticSweepBothRefs_20260927.mat (check only)
%          data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/AlphaVariantSweepBothRefs_<today>.mat
% Runtime  about 1 h (see README)
% Next     figures/plotFigS4.m

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();
time_step = config.time_step;
t = 0:time_step:config.t_end;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Settings (manuscript values; must match fig3DE_gammaStaticVariants.m)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

idealSineResults = 'HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat';
idealSineSolIdx  = 7;
gammaDynamicOff  = true;
rGainResults     = 'DifferenceGainOptimization_sine_20260816.mat';

sweepMagnitudes = [0 0.005 0.01 0.015 0.02 0.025 0.03 0.035 0.04 0.06 0.10];
phaseOffsetPct  = 25;
rampOffsetSteps = 50;
pulseCycleShift = -1;
tailSteps       = 0;
baselineMagnitude = 0.02;                              % column C analogue

checkGsFile = 'GammaStaticSweepBothRefs_20260927.mat'; % locked + noFb to reproduce
checkTol    = 1e-9;                                    % % L0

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

C = getIdealSineCondition(idealSineResults, idealSineSolIdx, gammaDynamicOff);
C.sarcC_phaseShift_pct_optimized = C.sarcC_phaseShift_pct;
C.sarcC_phaseShift_pct = C.extrafusal_config.act_phaseShift_pct;   % gamma locked to ORIGINAL alpha
hsL = C.extrafusal_config.hs_length;
aPh = C.extrafusal_config.act_phaseShift_pct;
E0  = C.extrafusal_config;

RG = getRDifferenceGainFromOptimization(rGainResults, E0, C.sarcC_phaseShift_pct);
rDifferenceGain = RG.rDifferenceGain; feedbackLowpassHz = RG.feedbackLowpassHz;

V = struct('name',{'locked','lead','lag','tonic'}, ...
           'alphaPhasePct',{aPh, aPh+phaseOffsetPct, aPh-phaseOffsetPct, aPh}, ...
           'alphaActAct',{E0.activating_act, E0.activating_act, E0.activating_act, ...
                          E0.initial_act});           % tonic: zero amplitude
types = {'ramp','pulse'};
refNames = {'matched','fixed'};
nV = numel(V); nM = numel(sweepMagnitudes); nT = numel(types);
L0 = 1300;

fprintf('\nr gain %.4f at %g Hz | gamma static phase %.2f%% in every variant\n', ...
    rDifferenceGain, feedbackLowpassHz, C.sarcC_phaseShift_pct);
fprintf('%d alpha variants x {matched, fixed} x %d magnitudes (incl. 0) x %d types\n', nV, nM, nT);

%% ---- per-variant setup: only the extrafusal drive changes ----
ARM = struct(); REF = cell(1,nV);
for v = 1:nV
    Ev = E0; Ev.act_phaseShift_pct = V(v).alphaPhasePct; Ev.activating_act = V(v).alphaActAct;
    s = struct('extrafusal',Ev, ...
        'sarcC_initial_pCa',C2P(C.sarcC_initial_act/100), ...
        'sarcC_activating_pCa',C2P(C.sarcC_activating_act/100), ...
        'sarcC_phaseShift_pct',C.sarcC_phaseShift_pct, ...
        'sarcB_initial_pCa',B2P(C.sarcB_initial_act/100), ...
        'sarcB_activating_pCa',B2P(C.sarcB_activating_act/100), ...
        'gDynOnPct',C.gDynOnPct,'gDynOffPct',C.gDynOffPct, ...
        'cycle_period',C.cycle_period,'act_freq',C.act_freq, ...
        'sarcE_ActToPcaGridded',E2P,'sarcC_ActToPcaGridded',C2P, ...
        'sarcC_pCaToActGridded',C2A,'sarcB_pCaToActGridded',B2A);
    [initData, sineStart, cdl] = referenceAlphaSim(t, E2P, C2P, s);
    refData = differenceFeedbackAlphaSim_r_lpf(t, initData, zeros(size(t)), 0, ...
        E2P, sineStart, cdl, 0, mkFb(feedbackLowpassHz, [], []));
    ARM(v).initData = initData; ARM(v).sineStart = sineStart; ARM(v).cdl = cdl;
    ARM(v).r = refData.r; ARM(v).refHs = refData.mtData.hs_length;
    REF{v} = refData;                 % kept out of ARM: parfor broadcasts ARM
    fprintf('  %-7s alpha phase %6.2f%%, %.1f->%.1f%% | mean r %.4f | fascicle %.1f-%.1f nm\n', ...
        V(v).name, V(v).alphaPhasePct, Ev.initial_act, Ev.activating_act, mean(refData.r), ...
        min(refData.mtData.hs_length(sineStart:end)), max(refData.mtData.hs_length(sineStart:end)));
end
% gamma static must be identical across variants (only alpha changes)
for v = 2:nV
    dg = max(abs(ARM(v).initData.sarcC.pCa(:) - ARM(1).initData.sarcC.pCa(:)));
    if dg > 0, error('Gamma static differs for %s by %g pCa.', V(v).name, dg); end
    if ~isequal(ARM(v).cdl, ARM(1).cdl), error('MTU drive differs for %s.', V(v).name); end
end
rFixed = ARM(1).r;           % locked r: the stale efference copy
refHsLocked = ARM(1).refHs;

%% ---- sweep: no feedback + matched per variant, fixed for lead/lag/tonic ----
jobs = struct('v',{},'ref',{});
for v = 1:nV
    jobs(end+1) = struct('v',v,'ref','none');    %#ok<SAGROW>
    jobs(end+1) = struct('v',v,'ref','matched'); %#ok<SAGROW>
    if v > 1, jobs(end+1) = struct('v',v,'ref','fixed'); end %#ok<SAGROW>
end
nJ = numel(jobs);
fprintf('\n===== %d arms x %d magnitudes x %d types = %d simulations =====\n', nJ, nM, nT, nJ*nM*nT);

[JJ, MM, TT] = ndgrid(1:nJ, 1:nM, 1:nT);
flat = cell(1, numel(JJ));
tic
parfor q = 1:numel(JJ)
    jb = jobs(JJ(q)); mi = MM(q); ti = TT(q);
    Av = ARM(jb.v);
    pc = struct('enable',true,'type',types{ti},'magnitude',sweepMagnitudes(mi), ...
        'rampOffsetSteps',rampOffsetSteps,'pulseCycleShift',pulseCycleShift);
    [cdlP, pc] = getRampPulsePerturbation(Av.cdl, pc, Av.sineStart, C.cycle_period, time_step, hsL);
    [p0,p1] = winOf(pc, types{ti});
    fb = mkFb(feedbackLowpassHz, p0, p1);
    % a sim that blows up (non-finite MTU force -> fzero error) is recorded as
    % NaN with its message rather than killing the whole sweep
    try
        switch jb.ref
            case 'none',    d = differenceFeedbackAlphaSim_r_lpf(t, Av.initData, Av.r, 0, E2P, Av.sineStart, cdlP, 0, fb);
            case 'matched', d = differenceFeedbackAlphaSim_r_lpf(t, Av.initData, Av.r, rDifferenceGain, E2P, Av.sineStart, cdlP, 1, fb);
            case 'fixed',   d = differenceFeedbackAlphaSim_r_lpf(t, Av.initData, rFixed, rDifferenceGain, E2P, Av.sineStart, cdlP, 1, fb);
            otherwise,      error('unknown reference convention %s', jb.ref);
        end
    catch err
        flat{q} = struct('rmsePct',NaN,'peakPct',NaN,'rmsePctVsLocked',NaN,'peakPctVsLocked',NaN, ...
            'peakAlpha',NaN,'meanFbWindow',NaN,'meanFbBeforePert',NaN,'failed',err.message);
        continue
    end
    w = p0:min(p1+tailSteps, numel(t));
    eOwn = d.mtData.hs_length(w) - Av.refHs(w);
    eLk  = d.mtData.hs_length(w) - refHsLocked(w);
    fbc = d.sarcE_feedback_component(:);
    flat{q} = struct('rmsePct',100*sqrt(mean(eOwn.^2))/L0, 'peakPct',100*max(abs(eOwn))/L0, ...
        'rmsePctVsLocked',100*sqrt(mean(eLk.^2))/L0, 'peakPctVsLocked',100*max(abs(eLk))/L0, ...
        'peakAlpha',max(d.sarcE.act(w)), 'meanFbWindow',mean(fbc(w)), ...
        'meanFbBeforePert',mean(fbc(Av.sineStart+1:p0-1)),'failed','');
end
fprintf('sweep: %.0f s\n', toc);

RES = struct('variant',{},'ref',{},'type',{},'magnitude',{},'rmsePct',{},'peakPct',{}, ...
             'rmsePctVsLocked',{},'peakPctVsLocked',{},'peakAlpha',{}, ...
             'meanFbWindow',{},'meanFbBeforePert',{},'failed',{});
for q = 1:numel(JJ)
    c = flat{q}; jb = jobs(JJ(q));
    RES(end+1) = struct('variant',V(jb.v).name,'ref',jb.ref,'type',types{TT(q)}, ...
        'magnitude',sweepMagnitudes(MM(q)),'rmsePct',c.rmsePct,'peakPct',c.peakPct, ...
        'rmsePctVsLocked',c.rmsePctVsLocked,'peakPctVsLocked',c.peakPctVsLocked, ...
        'peakAlpha',c.peakAlpha,'meanFbWindow',c.meanFbWindow, ...
        'meanFbBeforePert',c.meanFbBeforePert,'failed',c.failed); %#ok<SAGROW>
    if ~isempty(c.failed)
        fprintf(2,'  FAILED: alpha %s, ref %s, %s, magnitude %.3f -- %s\n', V(jb.v).name, jb.ref, ...
            types{TT(q)}, sweepMagnitudes(MM(q)), strtok(c.failed, newline));
    end
end
pick = @(vn,rf,ty,m) RES(strcmp({RES.variant},vn) & strcmp({RES.ref},rf) & strcmp({RES.type},ty) & [RES.magnitude]==m);

%% ---- check: locked + no feedback reproduce the gamma-static sweep ----
GS = loadRes(paths, checkGsFile); GS = GS.gb;
worst = 0;
for g = GS.RES(strcmp({GS.RES.variant},'locked') | strcmp({GS.RES.variant},'none'))
    vn = g.variant; rf = g.ref; if strcmp(vn,'none'), vn = 'locked'; end
    q = pick(vn, rf, g.type, g.magnitude);
    worst = max([worst, abs(q.rmsePct - g.rmsePct), abs(q.peakPct - g.peakPct)]);
end
fprintf('\nlocked + no-feedback vs %s: max |d| = %.3g %% L0\n', checkGsFile, worst);
if worst > checkTol, error('Reproduction check failed -- not saving.'); end

%% ---- column C analogue: alpha lead, both perturbations, fixed reference ----
fprintf('\n===== column C analogue: alpha lead, both, %.3f, fixed reference =====\n', baselineMagnitude);
Av = ARM(2);
pc = struct('enable',true,'type','both','magnitude',baselineMagnitude, ...
    'rampOffsetSteps',rampOffsetSteps,'pulseCycleShift',pulseCycleShift);
[cdlP, pc] = getRampPulsePerturbation(Av.cdl, pc, Av.sineStart, C.cycle_period, time_step, hsL);
p0 = min(pc.ramp_start, pc.pulse_start); p1 = max(pc.ramp_end, pc.pulse_end);
fb = mkFb(feedbackLowpassHz, p0, p1);
TS = struct();
TS.variant = 'lead'; TS.magnitude = baselineMagnitude; TS.perturbConfig = pc; TS.cdl_perturbed = cdlP;
TS.refData = addAct(REF{2}, E2A, C2A, B2A);
TS.lockedRefData = addAct(REF{1}, E2A, C2A, B2A);
TS.noFb = addAct(differenceFeedbackAlphaSim_r_lpf(t, Av.initData, rFixed, 0, E2P, Av.sineStart, cdlP, 0, fb), E2A, C2A, B2A);
TS.rFb  = addAct(differenceFeedbackAlphaSim_r_lpf(t, Av.initData, rFixed, rDifferenceGain, E2P, Av.sineStart, cdlP, 1, fb), E2A, C2A, B2A);
TS.rFbMatched = addAct(differenceFeedbackAlphaSim_r_lpf(t, Av.initData, Av.r, rDifferenceGain, E2P, Av.sineStart, cdlP, 1, fb), E2A, C2A, B2A);
for nm = {'refData','lockedRefData','noFb','rFb','rFbMatched'}
    [TS.(nm{1}).t_firing, TS.(nm{1}).r_IFR] = integrateAndFire_v2(TS.(nm{1}).r_t, TS.(nm{1}).r, 0);
end
fprintf('  peak alpha: fixed ref %.3f | matched ref %.3f | feedforward %.3f\n', ...
    max(TS.rFb.sarcE.act), max(TS.rFbMatched.sarcE.act), max(REF{2}.sarcE.act));

%% ---- report ----
magPct = sweepMagnitudes*hsL/L0*100;
for sc = {'', 'VsLocked'}
    for ti = 1:nT
        if strcmp(types{ti},'ramp'), fld = ['rmsePct' sc{1}]; lab = 'RMSE'; else, fld = ['peakPct' sc{1}]; lab = 'peak error'; end
        scTxt = 'own unperturbed'; if ~isempty(sc{1}), scTxt = 'LOCKED unperturbed'; end
        fprintf('\n===== %s: %s vs %s [%% L0] (* alpha saturated) =====\n', ...
            upper(strrep(types{ti},'pulse','trip')), lab, scTxt);
        fprintf('%8s | %7s %7s |', 'mag %L0', 'noFb lk', 'locked');
        for v = 2:nV, fprintf(' %8s', [V(v).name ' N']); end
        for v = 2:nV, fprintf(' %8s', [V(v).name ' M']); end
        for v = 2:nV, fprintf(' %8s', [V(v).name ' F']); end
        fprintf('\n');
        for mi = 1:nM
            m = sweepMagnitudes(mi);
            lk = pick('locked','matched',types{ti},m);
            fprintf('%8.2f | %7.3f %6.3f%s |', magPct(mi), pick('locked','none',types{ti},m).(fld), lk.(fld), star(lk));
            for rf = {'none','matched','fixed'}
                for v = 2:nV
                    q = pick(V(v).name, rf{1}, types{ti}, m);
                    fprintf(' %7.3f%s', q.(fld), star(q));
                end
            end
            fprintf('\n');
        end
    end
end
fprintf('\nstanding feedback before the perturbation (mean, ramp, magnitude 0):\n');
for v = 2:nV
    fprintf('  %-6s matched %.3f | fixed %.3f\n', V(v).name, ...
        pick(V(v).name,'matched','ramp',0).meanFbBeforePert, pick(V(v).name,'fixed','ramp',0).meanFbBeforePert);
end

%% ---- save ----
av = struct();
av.t = t; av.L0 = L0; av.hsL = hsL; av.tailSteps = tailSteps; av.C = C; av.V = V;
av.types = types; av.refNames = refNames; av.sweepMagnitudes = sweepMagnitudes;
av.magPct = magPct; av.phaseOffsetPct = phaseOffsetPct;
av.rDifferenceGain = rDifferenceGain; av.feedbackLowpassHz = feedbackLowpassHz;
av.sineStart = ARM(1).sineStart; av.cdl = ARM(1).cdl; av.cycle_period = C.cycle_period;
av.RES = RES; av.TS = TS; av.sarcC_pCaToAct = C2A;
av.checks = struct('vsGammaSweep',worst,'gsFile',checkGsFile);
av.git_hash = git_hash; av.date = runDate;
av.sources = struct('idealSine',idealSineResults,'rGain',RG.sourceFile);
outFile = fullfile(outDir, sprintf('AlphaVariantSweepBothRefs_%d.mat', runDate));
save(outFile,'av','-v7.3');
fprintf('\nSaved %s\n', outFile);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function fb = mkFb(lp,a,b)
    fb = struct('usePerturbFeedbackGain',false,'perturbRDifferenceGain',0, ...
        'perturbEnabled',~isempty(a),'perturbStart',a,'perturbEnd',b,'feedbackLowpassHz',lp);
end
function [p0,p1] = winOf(pc, type)
    if strcmp(type,'ramp'), p0=pc.ramp_start; p1=pc.ramp_end;
    else,                   p0=pc.pulse_start; p1=pc.pulse_end; end
end
function s = star(q), if q.peakAlpha >= 0.999, s = '*'; else, s = ' '; end, end
function D = addAct(D, gE, gC, gB)
    D.sarcE.actToPlot = gE(D.sarcE.pCa);
    D.sarcC.actToPlot = gC(D.sarcC.pCa);
    D.sarcB.actToPlot = gB(D.sarcB.pCa);
end
function S = loadRes(paths, name)
    f = fullfile(paths.simulations, name);
    if ~isfile(f), error('Missing %s', name); end
    S = load(f);
end
