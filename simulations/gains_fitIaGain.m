% GAINS_FITIAGAIN  Fit the Ia feedback gain by disturbance rejection.
%
% The Ia controller adds gain x (receptor potential - unperturbed reference),
% low-passed at 10 Hz, to alpha. The gain is chosen to minimize
%
%   RMSE( unperturbed fascicle length , fascicle length with Ia feedback )
%
% under a 1% L0, 3 Hz sinusoidal length disturbance (samples 2500-3633), on
% the Figure 1E optimum (solution 7) with gamma static locked to alpha.
% gains_fitPdGains.m fits the PD gains on the same disturbance with the same
% objective and filter, so both controllers are selected by one criterion, and
% the ramp and trip of Figures 3 and 4 are out of sample for both.
%
% Why this disturbance: 1% at 3 Hz is twice the locomotor peak velocity and
% is rejected with alpha unsaturated (peak 0.78 with gamma dynamic off, 0.74
% on). Faster or larger sines saturate alpha below gain 3, which pins the
% optimum to the clipping boundary; a small ramp never saturates alpha, so its
% cost falls monotonically and the fit is unbounded.
%
% Search: a grid, then fminbnd bracketed by the grid minimum's neighbours.
% With gamma dynamic on the cost has a cliff rather than a bowl, and a
% bracketed search cannot leave it. The fit is reported both over the
% disturbance and over the disturbance plus a 400-sample tail, which would
% reveal a gain that overshoots after the disturbance ends; the manuscript
% uses the disturbance-only fit.
%
% Run twice:
%   gammaDynamicOff = true   -> DifferenceGainOptimization_sine_<today>.mat
%                               (Figures 3, S4 and the gamma dynamic off arm of 4)
%   gammaDynamicOff = false  -> RDirectGain_gDynON_<today>.mat
%                               (gamma dynamic on arm of Figure 4)
%
% Inputs   data/simulations/HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat
%          data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/DifferenceGainOptimization_sine_<today>.mat or
%          data/regenerated/RDirectGain_gDynON_<today>.mat (see above)
% Runtime  about 5 min per arm (see README)
% Next     gains_fitPdGains.m, then fig3_simulate.m and fig4A_simulate.m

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
gammaDynamicOff  = true;         % true: gamma dynamic off arm; false: on arm (see header)
% regenerateSimulations.m runs this script for both arms and passes the arm in
% here (a workspace variable would not survive the `clear` above)
if isappdata(0, 'regenerate_gammaDynamicOff')
    gammaDynamicOff = getappdata(0, 'regenerate_gammaDynamicOff');
end
feedbackLowpassHz = 10;

fitSine    = struct('pct',1.0,'freq',3);      % 1% L0 at 3 Hz: 2x the locomotor peak velocity
sineWindow = [2500 3633];
tailSteps  = 400;                % extra samples scored after the perturbation
useWindow  = 'perturbation';     % which fit is saved: 'perturbation' (manuscript) or 'extended'

% grid brackets the search; the on arm's optimum is an order of magnitude lower
if gammaDynamicOff
    gainGrid = [0.5 1 2 4 6 8 12 16 24 32];
else
    gainGrid = [0.1 0.2 0.35 0.5 0.75 1 1.5 2 3 4 6 8];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% End of settings
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

pCatoAct = load(fullfile(paths.model, ...
    sprintf('ActCurveSim%d%d.mat', config.ActCurveSimNo, config.ActCurveDate)));
E2P = createFineGrid(pCatoAct.fracBoundNormE, pCatoAct.pCaList);
C2P = createFineGrid(pCatoAct.fracBoundNormC, pCatoAct.pCaList);
C2A = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormC);
B2P = createFineGrid(pCatoAct.fracBoundNormB, pCatoAct.pCaList);
B2A = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormB);

%% Condition: Figure 1E optimum, gamma static phase locked to alpha (as in Figure 3)
C = getIdealSineCondition(idealSineResults, idealSineSolIdx, gammaDynamicOff);
C.sarcC_phaseShift_pct_optimized = C.sarcC_phaseShift_pct;
C.sarcC_phaseShift_pct = C.extrafusal_config.act_phaseShift_pct;
hsL = C.extrafusal_config.hs_length;
fprintf('Gamma static phase locked to alpha: %.2f%% (optimum was %.2f%%)\n', ...
    C.sarcC_phaseShift_pct, C.sarcC_phaseShift_pct_optimized);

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

%% Reference
fprintf('\n=== Reference simulation ===\n');
[initData, sineStart, cdl] = referenceAlphaSim(t, E2P, C2P, simConfig);
refData = differenceFeedbackAlphaSim_r_lpf(t, initData, zeros(size(t)), 0, ...
    E2P, sineStart, cdl, 0, mkFb(feedbackLowpassHz, [], []));
refHs = refData.mtData.hs_length;

vloc = max(abs([0 diff(cdl(sineStart+1:end))]/time_step));
vfit = fitSine.pct/100*hsL*2*pi*fitSine.freq;
fprintf('  locomotor peak %.1f nm/s | fitting sine peak %.1f nm/s (%.2fx)\n', ...
    vloc, vfit, vfit/vloc);

%% Fitting perturbation and the two scoring windows
cdlFit = cdl;
idx = sineWindow(1):min(sineWindow(2), numel(t));
tp = (idx - sineWindow(1))*time_step;
cdlFit(idx) = cdlFit(idx) + (fitSine.pct/100)*hsL*sin(2*pi*fitSine.freq*tp);
fb = mkFb(feedbackLowpassHz, sineWindow(1), sineWindow(2));

WIN = struct('name',{'perturbation','extended'}, ...
             'w',{sineWindow(1):min(sineWindow(2),numel(t)), ...
                  sineWindow(1):min(sineWindow(2)+tailSteps,numel(t))});

%% Stage 1: grid
fprintf('\n=== Grid (%d gains) ===\n', numel(gainGrid));
nG = numel(gainGrid);
costP = nan(1,nG); costE = nan(1,nG); peakA = nan(1,nG); satPct = nan(1,nG);
parfor j = 1:nG
    d = differenceFeedbackAlphaSim_r_lpf(t, initData, refData.r, gainGrid(j), ...
        E2P, sineStart, cdlFit, 1, fb);
    costP(j) = rmse(refHs(WIN(1).w), d.mtData.hs_length(WIN(1).w));
    costE(j) = rmse(refHs(WIN(2).w), d.mtData.hs_length(WIN(2).w));
    peakA(j) = max(d.sarcE.act(WIN(2).w));
    satPct(j) = 100*mean(d.sarcE.act(WIN(2).w) >= 0.999);
end
for j = 1:nG
    fprintf('  gain %6.2f : perturbation %7.3f | extended %7.3f | peak a %.3f (%.1f%% clipped)\n', ...
        gainGrid(j), costP(j), costE(j), peakA(j), satPct(j));
end

%% Stage 2: bracketed refinement, on each window
fprintf('\n=== Bracketed refinement ===\n');
gOpt = nan(1,2); fOpt = nan(1,2); brk = nan(2,2);
for q = 1:2
    cc = costP; if q == 2, cc = costE; end
    [~,k] = min(cc);
    lo = gainGrid(max(1,k-1)); hi = gainGrid(min(nG,k+1));
    obj = @(gn) objRej(gn, t, initData, refData, E2P, sineStart, cdlFit, fb, WIN(q).w, refHs);
    [g, f] = fminbnd(obj, lo, hi, optimset('TolX',1e-3,'Display','off'));
    gOpt(q) = g; fOpt(q) = f; brk(:,q) = [lo; hi];
    fprintf('  %-13s window: bracket [%g %g] -> gain %.4f (RMSE %.4f nm)\n', ...
        WIN(q).name, lo, hi, g, f);
end
fprintf('  difference between the two windows: %.1f%% of the gain\n', ...
    100*abs(gOpt(1)-gOpt(2))/mean(gOpt));

%% Final simulation at the reported optimum
qUse = find(strcmp({WIN.name}, useWindow), 1);
optimalGain = gOpt(qUse);
dOpt = differenceFeedbackAlphaSim_r_lpf(t, initData, refData.r, optimalGain, ...
    E2P, sineStart, cdlFit, 1, fb);
dNo  = differenceFeedbackAlphaSim_r_lpf(t, initData, refData.r, 0, ...
    E2P, sineStart, cdlFit, 0, fb);
peakAtOpt = max(dOpt.sarcE.act(WIN(2).w));
satAtOpt  = 100*mean(dOpt.sarcE.act(WIN(2).w) >= 0.999);
rejP = 100*(1 - rmse(refHs(WIN(1).w), dOpt.mtData.hs_length(WIN(1).w)) / ...
                rmse(refHs(WIN(1).w), dNo.mtData.hs_length(WIN(1).w)));
rejE = 100*(1 - rmse(refHs(WIN(2).w), dOpt.mtData.hs_length(WIN(2).w)) / ...
                rmse(refHs(WIN(2).w), dNo.mtData.hs_length(WIN(2).w)));

fprintf('\n=== RESULT (%s window) ===\n', useWindow);
fprintf('  rDifferenceGain = %.6f\n', optimalGain);
fprintf('  peak alpha %.3f (%.1f%% clipped) -- ', peakAtOpt, satAtOpt);
if satAtOpt > 0
    fprintf(2,'WARNING: the optimum is in the clipped regime, so it is a saturation\n');
    fprintf(2,'  boundary rather than a rejection optimum. Reduce the fitting sine.\n');
else
    fprintf('clear of saturation\n');
end
fprintf('  rejection: %.1f%% (perturbation window), %.1f%% (extended)\n', rejP, rejE);

%% Save in the shape getRDifferenceGainFromOptimization expects
results = struct();
results.optimalRDifferenceGain = optimalGain;
results.feedbackLowpassHz = feedbackLowpassHz;
results.pdGains = struct();          % not fitted against PD; kept for the reader getRDifferenceGainFromOptimization
results.pdFeedbackDelay = 0;
results.rmse_rFb_vs_pd = NaN;
results.rmse_noFb_vs_ref = rmse(refHs(WIN(qUse).w), dNo.mtData.hs_length(WIN(qUse).w));
results.objective = 'RMSE of fascicle length vs the unperturbed reference (rejection)';
results.objectiveCost = fOpt(qUse);
results.fittedOn = sprintf('sine %.1f%%@%gHz', fitSine.pct, fitSine.freq);
results.scoringWindow = useWindow;
results.gainBothWindows = struct('perturbation',gOpt(1),'extended',gOpt(2));
results.peakAlphaAtOptimum = peakAtOpt;
results.clippedPctAtOptimum = satAtOpt;
results.rejectionPct = struct('perturbation',rejP,'extended',rejE);
results.gainGrid = gainGrid; results.costPerturbation = costP; results.costExtended = costE;
results.peakAlphaGrid = peakA; results.clippedPctGrid = satPct;
results.fitPerturbation = struct('type','sine','amplitude_pct',fitSine.pct, ...
    'freq_Hz',fitSine.freq,'window',sineWindow,'peakVelocity_nm_s',vfit, ...
    'xLocomotorPeak',vfit/vloc);
results.perturbConfig = results.fitPerturbation;
results.extrafusal_config = C.extrafusal_config;
results.idealSineCondition = C;
results.sarcC_phaseShift_pct = C.sarcC_phaseShift_pct;
results.sarcC_phaseLockedToAlpha = true;
results.gammaDynamicOn = ~gammaDynamicOff;
results.refData = refData; results.rFbData_optimal = dOpt; results.noFbData = dNo;
results.t = t; results.git_hash = git_hash;

date = str2double(datestr(now,'yyyymmdd'));
if gammaDynamicOff
    outFile = fullfile(paths.regenerated, sprintf('DifferenceGainOptimization_sine_%d.mat', date));
else
    % a different name, so the on-arm gain is only ever used when named explicitly
    outFile = fullfile(paths.regenerated, sprintf('RDirectGain_gDynON_%d.mat', date));
end
save(outFile,'results','-v7.3');
fprintf('\nSaved %s\n', outFile);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function fb = mkFb(lp,a,b)
    fb = struct('usePerturbFeedbackGain',false,'perturbRDifferenceGain',0, ...
        'perturbEnabled',~isempty(a),'perturbStart',a,'perturbEnd',b,'feedbackLowpassHz',lp);
end
function e = rmse(a,b), e = sqrt(mean((a(:)-b(:)).^2)); end
function c = objRej(gn,t,initData,refData,E2P,sineStart,cdlP,fb,w,refHs)
    try
        d = differenceFeedbackAlphaSim_r_lpf(t, initData, refData.r, gn, E2P, sineStart, cdlP, 1, fb);
        c = sqrt(mean((refHs(w)-d.mtData.hs_length(w)).^2));
    catch, c = 1e6; end
end
