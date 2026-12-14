% GAINS_FITPDGAINS  Fit the PD feedback gains by disturbance rejection.
%
% The PD controller adds Kp x (fascicle length error) + Kd x (its derivative),
% low-passed at 10 Hz, to alpha. Kp and Kd are chosen exactly as
% gains_fitIaGain.m chooses the Ia gain:
%
%   objective(Kp,Kd) = RMSE( unperturbed fascicle length , with PD feedback )
%   disturbance      = 1% L0 sine at 3 Hz, samples 2500-3633
%   control path     = PD error low-passed at 10 Hz, the Ia arm's cutoff
%
% so the two controllers in Figure 3 are selected by the same criterion on the
% same disturbance under the same filter, and the ramp and trip stay out of
% sample. Fitting on a ramp instead does not work: alpha saturates for most of
% a large ramp, flattening the cost, and on a small ramp the cost falls
% monotonically with gain, so either way the fitting magnitude, not the
% controller, sets the gains.
%
% Search: a log-spaced Kp x Kd grid (parallel), then fminsearch in log10 space
% from the grid minimum. The grid is printed in full; the script warns if the
% minimum is on a grid edge or the optimum saturates alpha.
%
% Inputs   data/simulations/HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat
%          data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/PdGainOptimization_sine_lpf10Hz_<today>.mat
%          (fig3_simulate.m reads it by name, set in pdGainResults)
% Runtime  about 15 min (see README)
% Next     fig3_simulate.m

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();
time_step = config.time_step;
t = 0:time_step:config.t_end;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Settings (manuscript values; must match gains_fitIaGain.m)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

idealSineResults = 'HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat';
idealSineSolIdx  = 7;
gammaDynamicOff  = true;
feedbackLowpassHz   = 10;     % the Ia arm's cutoff (used for the gain-0 reference runs)
pdFeedbackLowpassHz = 10;     % the PD error is filtered at the same cutoff
pdFeedbackDelay     = 0;

fitSine    = struct('pct',1.0,'freq',3);      % 1% L0 at 3 Hz: 2x the locomotor peak velocity
sineWindow = [2500 3633];
tailSteps  = 400;
useWindow  = 'perturbation';     % which fit is saved: 'perturbation' (manuscript) or 'extended'

KpGrid = [0.25 0.5 1 2 4 8 16 32 64];
KdGrid = [0.025 0.05 0.1 0.2 0.4 0.8 1.6 3.2];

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

%% Reference (gain 0 on the r path, as every other fit and figure builds it)
fprintf('\n=== Reference simulation ===\n');
[initData, sineStart, cdl] = referenceAlphaSim(t, E2P, C2P, simConfig);
refData = differenceFeedbackAlphaSim_r_lpf(t, initData, zeros(size(t)), 0, ...
    E2P, sineStart, cdl, 0, mkFb(feedbackLowpassHz, [], []));
refHs = refData.mtData.hs_length;
refLen = refHs/1300;
normStd = struct('position',std(refLen),'velocity',std([0 diff(refLen)]/time_step));
fprintf('  normalisation std: position %.6f, velocity %.6f\n', normStd.position, normStd.velocity);

vloc = max(abs([0 diff(cdl(sineStart+1:end))]/time_step));
vfit = fitSine.pct/100*hsL*2*pi*fitSine.freq;
fprintf('  locomotor peak %.1f nm/s | fitting sine peak %.1f nm/s (%.2fx)\n', vloc, vfit, vfit/vloc);

%% Fitting perturbation and the two scoring windows
cdlFit = cdl;
idx = sineWindow(1):min(sineWindow(2), numel(t));
tp = (idx - sineWindow(1))*time_step;
cdlFit(idx) = cdlFit(idx) + (fitSine.pct/100)*hsL*sin(2*pi*fitSine.freq*tp);
fbPD = mkFb(feedbackLowpassHz, sineWindow(1), sineWindow(2));
fbPD.perturbPdGains = struct('Kp',0,'Kd',0);      % unused: usePerturbFeedbackGain is false
fbPD.pdFeedbackLowpassHz = pdFeedbackLowpassHz;

WIN = struct('name',{'perturbation','extended'}, ...
             'w',{sineWindow(1):min(sineWindow(2),numel(t)), ...
                  sineWindow(1):min(sineWindow(2)+tailSteps,numel(t))});

%% Stage 1: grid
nP = numel(KpGrid); nD = numel(KdGrid);
[KPg, KDg] = ndgrid(KpGrid, KdGrid);
fprintf('\n=== Grid (%d x %d = %d gain pairs) ===\n', nP, nD, nP*nD);
costP = nan(nP,nD); costE = nan(nP,nD); peakA = nan(nP,nD); satPct = nan(nP,nD);
parfor j = 1:nP*nD
    g = struct('Kp',KPg(j),'Kd',KDg(j));
    try
        d = pdFeedbackAlphaSim(t, initData, refHs, g, normStd, E2P, sineStart, cdlFit, 1, fbPD, pdFeedbackDelay);
        costP(j) = rmse(refHs(WIN(1).w), d.mtData.hs_length(WIN(1).w));
        costE(j) = rmse(refHs(WIN(2).w), d.mtData.hs_length(WIN(2).w));
        peakA(j) = max(d.sarcE.act(WIN(2).w));
        satPct(j) = 100*mean(d.sarcE.act(WIN(2).w) >= 0.999);
    catch
        costP(j) = NaN; costE(j) = NaN; peakA(j) = NaN; satPct(j) = NaN;
    end
end
fprintf('perturbation-window RMSE [nm], rows Kp, columns Kd (* = alpha clipped)\n');
fprintf('%8s |', 'Kp \ Kd'); fprintf(' %8.3g', KdGrid); fprintf('\n');
for i = 1:nP
    fprintf('%8.3g |', KpGrid(i));
    for j = 1:nD
        s = ' '; if satPct(i,j) > 0, s = '*'; end
        fprintf(' %7.3f%s', costP(i,j), s);
    end
    fprintf('\n');
end
fprintf('peak alpha, same layout\n');
fprintf('%8s |', 'Kp \ Kd'); fprintf(' %8.3g', KdGrid); fprintf('\n');
for i = 1:nP
    fprintf('%8.3g |', KpGrid(i)); fprintf(' %8.3f', peakA(i,:)); fprintf('\n');
end

%% Stage 2: fminsearch in log10 space from the grid minimum, on each window
fprintf('\n=== Nelder-Mead refinement in log10(Kp), log10(Kd) ===\n');
gOpt = nan(2,2); fOpt = nan(1,2); outp = cell(1,2); edgeWarn = false(1,2);
opts = optimset('Display','off','TolX',1e-2,'TolFun',1e-3,'MaxIter',60,'MaxFunEvals',120);
for q = 1:2
    cc = costP; if q == 2, cc = costE; end
    [~,k] = min(cc(:)); [i,j] = ind2sub(size(cc), k);
    edgeWarn(q) = (i == 1 || i == nP || j == 1 || j == nD);
    x0 = log10([KpGrid(i), KdGrid(j)]);
    obj = @(x) objRej(10.^x, t, initData, refHs, normStd, E2P, sineStart, cdlFit, fbPD, pdFeedbackDelay, WIN(q).w);
    [x, f, ~, o] = fminsearch(obj, x0, opts);
    gOpt(:,q) = 10.^x(:); fOpt(q) = f; outp{q} = o;
    fprintf('  %-13s window: grid min (Kp %g, Kd %g, %.4f nm) -> Kp %.4f, Kd %.4f (RMSE %.4f nm, %d evals)\n', ...
        WIN(q).name, KpGrid(i), KdGrid(j), cc(k), gOpt(1,q), gOpt(2,q), f, o.funcCount);
    if edgeWarn(q)
        fprintf(2, '  WARNING: the grid minimum for the %s window is on the grid EDGE -- widen the grid.\n', WIN(q).name);
    end
end
fprintf('  difference between the two windows: Kp %.1f%%, Kd %.1f%%\n', ...
    100*abs(diff(gOpt(1,:)))/mean(gOpt(1,:)), 100*abs(diff(gOpt(2,:)))/mean(gOpt(2,:)));

%% Final simulation at the reported optimum
qUse = find(strcmp({WIN.name}, useWindow), 1);
optimalKp = gOpt(1,qUse); optimalKd = gOpt(2,qUse);
optimalPdGains = struct('Kp',optimalKp,'Kd',optimalKd);
dOpt = pdFeedbackAlphaSim(t, initData, refHs, optimalPdGains, normStd, E2P, sineStart, cdlFit, 1, fbPD, pdFeedbackDelay);
dNo  = differenceFeedbackAlphaSim_r_lpf(t, initData, refData.r, 0, E2P, sineStart, cdlFit, 0, ...
    mkFb(feedbackLowpassHz, sineWindow(1), sineWindow(2)));
peakAtOpt = max(dOpt.sarcE.act(WIN(2).w));
satAtOpt  = 100*mean(dOpt.sarcE.act(WIN(2).w) >= 0.999);
rmseNoP = rmse(refHs(WIN(1).w), dNo.mtData.hs_length(WIN(1).w));
rmseNoE = rmse(refHs(WIN(2).w), dNo.mtData.hs_length(WIN(2).w));
rejP = 100*(1 - rmse(refHs(WIN(1).w), dOpt.mtData.hs_length(WIN(1).w))/rmseNoP);
rejE = 100*(1 - rmse(refHs(WIN(2).w), dOpt.mtData.hs_length(WIN(2).w))/rmseNoE);

fprintf('\n=== RESULT (%s window) ===\n', useWindow);
fprintf('  Kp = %.6f, Kd = %.6f  (PD error low-passed at %g Hz)\n', optimalKp, optimalKd, pdFeedbackLowpassHz);
fprintf('  peak alpha %.3f (%.1f%% clipped) -- ', peakAtOpt, satAtOpt);
if satAtOpt > 0
    fprintf(2,'WARNING: the optimum is in the clipped regime, so it is a saturation\n');
    fprintf(2,'  boundary rather than a rejection optimum. Reduce the fitting sine.\n');
else
    fprintf('clear of saturation\n');
end
fprintf('  rejection: %.1f%% (perturbation window), %.1f%% (extended)\n', rejP, rejE);

%% Save in the shape getPdGainsFromOptimization expects
results = struct();
results.optimalKp = optimalKp;
results.optimalKd = optimalKd;
results.finalRmse = fOpt(qUse);
results.rmse_noFb = rmseNoP;
results.rmse_optimal = rmse(refHs(WIN(qUse).w), dOpt.mtData.hs_length(WIN(qUse).w));
results.initialKp = NaN; results.initialKd = NaN;      % grid-started, no single start
results.normStd = normStd;
results.pdFeedbackLowpassHz = pdFeedbackLowpassHz;
results.pdFeedbackDelay = pdFeedbackDelay;
results.feedbackLowpassHz = feedbackLowpassHz;         % the r arm's, for the record
results.objective = 'RMSE of fascicle length vs the unperturbed reference (rejection)';
results.objectiveCost = fOpt(qUse);
results.fittedOn = sprintf('sine %.1f%%@%gHz', fitSine.pct, fitSine.freq);
results.scoringWindow = useWindow;
results.gainsBothWindows = struct('perturbation',gOpt(:,1)','extended',gOpt(:,2)');
results.peakAlphaAtOptimum = peakAtOpt;
results.clippedPctAtOptimum = satAtOpt;
results.rejectionPct = struct('perturbation',rejP,'extended',rejE);
results.KpGrid = KpGrid; results.KdGrid = KdGrid;
results.costPerturbation = costP; results.costExtended = costE;
results.peakAlphaGrid = peakA; results.clippedPctGrid = satPct;
results.gridMinOnEdge = edgeWarn;
results.optimizationOutput = outp{qUse};
results.optimizerOptions = opts;
results.fitPerturbation = struct('type','sine','amplitude_pct',fitSine.pct, ...
    'freq_Hz',fitSine.freq,'window',sineWindow,'peakVelocity_nm_s',vfit,'xLocomotorPeak',vfit/vloc);
results.perturbConfig = results.fitPerturbation;
results.extrafusal_config = C.extrafusal_config;
results.idealSineCondition = C;
results.sarcC_phaseShift_pct = C.sarcC_phaseShift_pct;
results.sarcC_phaseShift_pct_optimized = C.sarcC_phaseShift_pct_optimized;
results.sarcC_phaseLockedToAlpha = true;
results.gammaDynamicOn = ~gammaDynamicOff;
results.t = t; results.refData = refData; results.noFbData = dNo; results.pdFbData_optimal = dOpt;
results.git_hash = git_hash;

date = str2double(datestr(now,'yyyymmdd'));
outFile = fullfile(paths.regenerated, sprintf('PdGainOptimization_sine_lpf%gHz_%d.mat', pdFeedbackLowpassHz, date));
save(outFile,'results','-v7.3');
fprintf('\nSaved %s\n', outFile);

%% Quick look
figure('Color','w','Position',[100 100 1000 400]);
subplot(1,2,1);
contourf(log10(KdGrid), log10(KpGrid), costP, 20); colorbar; hold on;
plot(log10(optimalKd), log10(optimalKp), 'wp', 'MarkerSize', 12, 'MarkerFaceColor', 'w');
xlabel('log_{10} Kd'); ylabel('log_{10} Kp'); title('RMSE [nm], perturbation window');
subplot(1,2,2); hold on;
w = WIN(2).w;
plot(t(w), refHs(w)/1300, 'Color', [1 0.6 0], 'LineWidth', 1.5);
plot(t(w), dNo.mtData.hs_length(w)/1300, 'Color', [0.5 0.5 0.5]);
plot(t(w), dOpt.mtData.hs_length(w)/1300, 'Color', [0.2 0.6 0.2]);
xlabel('Time [s]'); ylabel('Fascicle length [L_0]');
legend({'reference','no feedback',sprintf('PD Kp %.2f Kd %.3f',optimalKp,optimalKd)}, 'Location','best');
title(sprintf('sine %.1f%% @ %g Hz, PD error at %g Hz', fitSine.pct, fitSine.freq, pdFeedbackLowpassHz));
figFolder = paths.regenerated;
saveas(gcf, fullfile(figFolder, sprintf('PdGainOptimization_sine_lpf%gHz_%d.png', pdFeedbackLowpassHz, date)));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function fb = mkFb(lp,a,b)
    fb = struct('usePerturbFeedbackGain',false,'perturbRDifferenceGain',0, ...
        'perturbEnabled',~isempty(a),'perturbStart',a,'perturbEnd',b,'feedbackLowpassHz',lp);
end
function e = rmse(a,b), e = sqrt(mean((a(:)-b(:)).^2)); end
function c = objRej(g, t, initData, refHs, normStd, E2P, sineStart, cdlP, fbPD, delay, w)
    try
        d = pdFeedbackAlphaSim(t, initData, refHs, struct('Kp',g(1),'Kd',g(2)), normStd, ...
            E2P, sineStart, cdlP, 1, fbPD, delay);
        c = sqrt(mean((refHs(w)-d.mtData.hs_length(w)).^2));
        fprintf('  Kp=%.4f, Kd=%.4f -> RMSE=%.4f\n', g(1), g(2), c);
    catch ME
        fprintf('  Kp=%.4f, Kd=%.4f -> FAILED: %s\n', g(1), g(2), ME.message);
        c = 1e6;
    end
end
