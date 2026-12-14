% FIG3DE_GAMMASTATICVARIANTS  Gamma static variants for the Figure 3 D-E envelopes.
%
% Repeats the Figure 3 D-E magnitude sweep with gamma static changed away
% from the locked waveform, under two conventions for the Ia feedback
% reference:
%   matched  the reference receptor potential is recomputed with each
%            variant's own gamma static: the efference copy follows the change
%            in gamma (purple envelope).
%   fixed    the reference is always the locked variant's unperturbed receptor
%            potential: the efference copy has not followed it, as in Figure 3
%            column C (red envelope).
% Variants: locked (phase 50%, with alpha), lead (+25% of the cycle), lag
% (-25%), tonic (held at the baseline level). For the locked variant the two
% conventions are the same signal, so it is run once.
%
% Magnitude 0 is simulated, not assumed: with a fixed reference the Ia
% difference is non-zero all cycle, so the controller acts before any
% perturbation and the error at zero magnitude is not zero.
%
% Scoring as in Figure 3: RMSE (ramp) and peak error (trip) of fascicle
% length against the unperturbed trajectory, over the perturbation only, in
% % L0. With no feedback, gamma static never reaches the muscle, so the
% unperturbed trajectory and the no-feedback arm are the same for every
% variant (checked).
%
% Check: the locked variant and the no-feedback arm must reproduce the Ia and
% no-feedback arms of the deposited Figure 3 sweep, at every magnitude; the
% script stops without saving if they differ.
%
% Inputs   data/simulations/HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat
%          data/simulations/DifferenceGainOptimization_sine_20260816.mat
%          data/simulations/Figure4Conditions_pdSineLpf10Hz_20260910.mat (check only)
%          data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/GammaStaticSweepBothRefs_<today>.mat
% Runtime  about 12 min (see README)
% Next     figures/plotFig3.m

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();
time_step = config.time_step;
t = 0:time_step:config.t_end;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Settings (manuscript values; must match fig3_simulate.m)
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

checkFig3File = 'Figure4Conditions_pdSineLpf10Hz_20260910.mat';   % Figure 3 sweep to reproduce
checkTol      = 1e-9;                                            % % L0

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% End of settings
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

runDate = str2double(datestr(now,'yyyymmdd'));
outDir = paths.regenerated;

acName = sprintf('ActCurveSim%d%d.mat', config.ActCurveSimNo, config.ActCurveDate);
pCatoAct = load(fullfile(paths.model, acName));
E2P = createFineGrid(pCatoAct.fracBoundNormE, pCatoAct.pCaList);
C2A = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormC);
C2P = createFineGrid(pCatoAct.fracBoundNormC, pCatoAct.pCaList);
B2A = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormB);
B2P = createFineGrid(pCatoAct.fracBoundNormB, pCatoAct.pCaList);

C = getIdealSineCondition(idealSineResults, idealSineSolIdx, gammaDynamicOff);
C.sarcC_phaseShift_pct_optimized = C.sarcC_phaseShift_pct;
C.sarcC_phaseShift_pct = C.extrafusal_config.act_phaseShift_pct;
hsL = C.extrafusal_config.hs_length;
aPh = C.extrafusal_config.act_phaseShift_pct;

RG = getRDifferenceGainFromOptimization(rGainResults, C.extrafusal_config, C.sarcC_phaseShift_pct);
rDifferenceGain = RG.rDifferenceGain; feedbackLowpassHz = RG.feedbackLowpassHz;

V = struct('name',{'locked','lead','lag','tonic'}, ...
           'phasePct',{aPh, aPh+phaseOffsetPct, aPh-phaseOffsetPct, aPh}, ...
           'initAct',{C.sarcC_initial_act,C.sarcC_initial_act,C.sarcC_initial_act,C.sarcC_initial_act}, ...
           'actAct',{C.sarcC_activating_act,C.sarcC_activating_act,C.sarcC_activating_act, ...
                     C.sarcC_initial_act});   % tonic: zero amplitude
types = {'ramp','pulse'};
refNames = {'matched','fixed'};
nV = numel(V); nM = numel(sweepMagnitudes); nT = numel(types);
L0 = 1300;

fprintf('\nr gain %.4f at %g Hz | %d variants x {matched, fixed} x %d magnitudes (incl. 0) x %d types\n', ...
    rDifferenceGain, feedbackLowpassHz, nV, nM, nT);

%% ---- per-variant setup ----
ARM = struct();
for v = 1:nV
    s = struct('extrafusal',C.extrafusal_config, ...
        'sarcC_initial_pCa',C2P(V(v).initAct/100), ...
        'sarcC_activating_pCa',C2P(V(v).actAct/100), ...
        'sarcC_phaseShift_pct',V(v).phasePct, ...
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
    fprintf('  %-7s phase %6.2f%% | mean r %.4f\n', V(v).name, V(v).phasePct, mean(refData.r));
end
% the unperturbed extrafusal trajectory must not depend on gamma static
for v = 2:nV
    dd = max(abs(ARM(v).refHs - ARM(1).refHs));
    if dd > 0, error('Unperturbed trajectory differs for %s by %g nm.', V(v).name, dd); end
end
refHs = ARM(1).refHs;
rFixed = ARM(1).r;          % the locked variant's r: the stale efference copy

%% ---- run: no feedback once, then every variant x convention ----
% job list: (variant, convention) pairs; locked is run once as 'matched'
jobs = struct('v',{},'ref',{});
jobs(end+1) = struct('v',0,'ref','none');                   % no feedback
for v = 1:nV
    jobs(end+1) = struct('v',v,'ref','matched'); %#ok<SAGROW>
    if v > 1, jobs(end+1) = struct('v',v,'ref','fixed'); end %#ok<SAGROW>
end
nJ = numel(jobs);
fprintf('\n===== %d arms x %d magnitudes x %d types = %d simulations =====\n', nJ, nM, nT, nJ*nM*nT);

cells = cell(nJ, nM, nT);
[JJ, MM, TT] = ndgrid(1:nJ, 1:nM, 1:nT);
flat = cell(1, numel(JJ));
parfor q = 1:numel(JJ)
    jb = jobs(JJ(q)); mi = MM(q); ti = TT(q);
    vv = max(jb.v, 1); Av = ARM(vv);
    pc = struct('enable',true,'type',types{ti},'magnitude',sweepMagnitudes(mi), ...
        'rampOffsetSteps',rampOffsetSteps,'pulseCycleShift',pulseCycleShift);
    [cdlP, pc] = getRampPulsePerturbation(Av.cdl, pc, Av.sineStart, C.cycle_period, time_step, hsL);
    [p0,p1] = winOf(pc, types{ti});
    fb = mkFb(feedbackLowpassHz, p0, p1);
    switch jb.ref
        case 'none',    d = differenceFeedbackAlphaSim_r_lpf(t, Av.initData, Av.r, 0, E2P, Av.sineStart, cdlP, 0, fb);
        case 'matched', d = differenceFeedbackAlphaSim_r_lpf(t, Av.initData, Av.r, rDifferenceGain, E2P, Av.sineStart, cdlP, 1, fb);
        case 'fixed',   d = differenceFeedbackAlphaSim_r_lpf(t, Av.initData, rFixed, rDifferenceGain, E2P, Av.sineStart, cdlP, 1, fb);
        otherwise,      error('unknown reference convention %s', jb.ref);
    end
    w = p0:min(p1+tailSteps, numel(t));
    e = d.mtData.hs_length(w) - refHs(w);
    fbc = d.sarcE_feedback_component(:);
    flat{q} = struct('rmsePct',100*sqrt(mean(e.^2))/L0, 'peakPct',100*max(abs(e))/L0, ...
        'peakAlpha',max(d.sarcE.act(w)), 'meanFbWindow',mean(fbc(w)), ...
        'meanFbBeforePert',mean(fbc(Av.sineStart+1:p0-1)), 'w',[p0 w(end)]);
end
for q = 1:numel(JJ), cells{JJ(q),MM(q),TT(q)} = flat{q}; end

%% ---- assemble ----
RES = struct('variant',{},'ref',{},'type',{},'magnitude',{},'rmsePct',{},'peakPct',{}, ...
             'peakAlpha',{},'rejRmsePct',{},'rejPeakPct',{},'meanFbWindow',{},'meanFbBeforePert',{});
for j = 1:nJ
    if jobs(j).v == 0, vname = 'none'; else, vname = V(jobs(j).v).name; end
    for ti = 1:nT
        for mi = 1:nM
            c = cells{j,mi,ti}; n = cells{1,mi,ti};
            RES(end+1) = struct('variant',vname,'ref',jobs(j).ref,'type',types{ti}, ...
                'magnitude',sweepMagnitudes(mi),'rmsePct',c.rmsePct,'peakPct',c.peakPct, ...
                'peakAlpha',c.peakAlpha, ...
                'rejRmsePct',100*(1-c.rmsePct/n.rmsePct),'rejPeakPct',100*(1-c.peakPct/n.peakPct), ...
                'meanFbWindow',c.meanFbWindow,'meanFbBeforePert',c.meanFbBeforePert); %#ok<SAGROW>
        end
    end
end
pick = @(vn,rf,ty,m) RES(strcmp({RES.variant},vn) & strcmp({RES.ref},rf) & strcmp({RES.type},ty) & [RES.magnitude]==m);

%% ---- check against the deposited Figure 3 sweep ----
fprintf('\n--- reproduction check ---\n');
F4 = loadRes(paths, checkFig3File); F4 = F4.fig4;
worst4 = 0;
for ti = 1:nT
    for mi = 1:numel(F4.sweepMagnitudes)
        m = F4.sweepMagnitudes(mi); q = pick('locked','matched',types{ti},m);
        worst4 = max([worst4, abs(q.rmsePct - F4.metrics.(types{ti}).rmsePct.rFb(mi)), ...
                              abs(q.peakPct - F4.metrics.(types{ti}).peakPct.rFb(mi))]);
        qn = pick('none','none',types{ti},m);
        worst4 = max([worst4, abs(qn.rmsePct - F4.metrics.(types{ti}).rmsePct.noFb(mi))]);
    end
end
fprintf('  locked + no-feedback vs %s: max |d| = %.3g %% L0\n', checkFig3File, worst4);
if worst4 > checkTol
    error('Reproduction check failed -- not saving. Something differs from the published Figure 3 sweep.');
end
fprintf('  OK\n');

%% ---- report ----
magPct = sweepMagnitudes*hsL/L0*100;
for ti = 1:nT
    if strcmp(types{ti},'ramp'), fld = 'rmsePct'; lab = 'RMSE'; else, fld = 'peakPct'; lab = 'peak error'; end
    fprintf('\n===== %s: %s [%% L0] (* alpha saturated) =====\n', upper(strrep(types{ti},'pulse','trip')), lab);
    fprintf('%8s | %7s %7s |', 'mag %L0', 'noFb', 'locked');
    for v = 2:nV, fprintf(' %8s', [V(v).name ' M']); end
    for v = 2:nV, fprintf(' %8s', [V(v).name ' F']); end
    fprintf('\n');
    for mi = 1:nM
        m = sweepMagnitudes(mi);
        fprintf('%8.2f | %7.3f %6.3f%s |', magPct(mi), pick('none','none',types{ti},m).(fld), ...
            pick('locked','matched',types{ti},m).(fld), star(pick('locked','matched',types{ti},m)));
        for rf = refNames
            for v = 2:nV
                q = pick(V(v).name, rf{1}, types{ti}, m);
                fprintf(' %7.3f%s', q.(fld), star(q));
            end
        end
        fprintf('\n');
    end
end
fprintf('\nstanding feedback before the perturbation (mean, ramp, magnitude 0):\n');
for v = 2:nV
    fprintf('  %-6s matched %.3f | fixed %.3f\n', V(v).name, ...
        pick(V(v).name,'matched','ramp',0).meanFbBeforePert, pick(V(v).name,'fixed','ramp',0).meanFbBeforePert);
end

%% ---- save ----
gb = struct();
gb.t = t; gb.L0 = L0; gb.hsL = hsL; gb.tailSteps = tailSteps; gb.C = C; gb.V = V;
gb.types = types; gb.refNames = refNames; gb.sweepMagnitudes = sweepMagnitudes;
gb.magPct = magPct; gb.phaseOffsetPct = phaseOffsetPct;
gb.rDifferenceGain = rDifferenceGain; gb.feedbackLowpassHz = feedbackLowpassHz;
gb.RES = RES; gb.checks = struct('vsFig3',worst4,'fig3File',checkFig3File);
gb.git_hash = git_hash; gb.date = runDate;
gb.sources = struct('idealSine',idealSineResults,'rGain',RG.sourceFile);
outFile = fullfile(outDir, sprintf('GammaStaticSweepBothRefs_%d.mat', runDate));
save(outFile,'gb','-v7.3');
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
function S = loadRes(paths, name)
    f = fullfile(paths.simulations, name);
    if ~isfile(f), error('Missing %s', name); end
    S = load(f);
end
