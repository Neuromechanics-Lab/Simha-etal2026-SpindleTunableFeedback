% FIG1E_SIMULATEOPTIMUM  Re-simulate the Figure 1E optimization solutions.
%
% Loads the solutions saved by fig1E_optimizeGammaDrive.m and runs each one
% over the full simulation length, keeping the traces plotted in Figure 1E.
% Fit metrics are computed with the optimizer's own cost (receptor potential
% against recorded Ia); the fit of model Ia firing is also printed, for
% reference only. One diagnostic figure per solution.
%
% Input    data/simulations/HybridOptResultsSim1_IdealSine_grid_rPotential_<date>.mat
% Output   data/regenerated/OptimizedSimResults_HybridOpt_IdealSine_grid_rPotential_Sim1_<date>.mat
% Runtime  under 1 min (see README)
% Next     figures/plotFig1E.m

clear
close all

addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Which optimization run to re-simulate (the deposited run is 20260814)
simNo = 1;
date = 20260814;   % date in the optimization results filename
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

resultsFile = fullfile(paths.simulations, ...
    sprintf('HybridOptResultsSim%d_IdealSine_grid_rPotential_%d.mat', simNo, date));
fprintf('Loading ideal-sinusoid grid results from: %s\n', resultsFile);
optimizedVals = load(resultsFile);

nSol = size(optimizedVals.X_opt, 1);
fprintf('Found %d solutions (timing fixed at On=%.1f%%, Off=%.1f%%)\n', ...
        nSol, optimizedVals.timing_opt(1), optimizedVals.timing_opt(2));

%% Extract saved quantities
t = optimizedVals.t;                 % full-length
time_step = optimizedVals.time_step;
TaylorData = optimizedVals.testDataSpindle;
testDataMTU = optimizedVals.testDataMTU;
MTUfreq = testDataMTU.MTUfreq;
cycle_period = optimizedVals.cycle_period;
sineStart_time = t(testDataMTU.sineStart);
extrafusal_config = optimizedVals.extrafusal_config;
pCatoAct = optimizedVals.pCatoAct;
sarcB_base = optimizedVals.sarcB_base;
sarcC_base = optimizedVals.sarcC_base;
scaleVec_inner = optimizedVals.scaleVec_inner;
smoothWin = optimizedVals.smoothWin;

sarcE_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormE);
sarcB_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormB);
sarcC_pCaToActGridded = optimizedVals.sarcC_pCaToActGridded;
sarcC_ActToPcaGridded = optimizedVals.sarcC_ActToPcaGridded;

time_offset = sineStart_time + cycle_period;
normalize_time = @(tv) (tv - time_offset) / cycle_period;

fprintf('  Ideal sinusoid: MTU %.4f Hz (cycle %.3fs), act %.0f-%.0f%%, smoothWin=%d\n', ...
    MTUfreq, cycle_period, extrafusal_config.initial_act, extrafusal_config.activating_act, smoothWin);

%% Loop over solutions
tic
for i = 1:nSol
    fprintf('\n=== Solution %d of %d ===\n', i, nSol);
    x_opt = optimizedVals.X_opt(i, :);   % [pCa, On, Off, init, act, phase]

    sarcB = sarcB_base; sarcC = sarcC_base;
    sarcB.initial_pCa = 9; sarcB.activating_pCa = x_opt(1);
    gDynOnPct = x_opt(2); gDynOffPct = x_opt(3);
    sarcC.initial_pCa = x_opt(4); sarcC.activating_pCa = x_opt(5); sarcC.act_phaseShift_s = x_opt(6);

    fprintf('  gDynMag(pCa)=%.3f  On=%.1f%%  Off=%.1f%%  gStat init=%.3f act=%.3f phase=%.3fs  cost=%.6f\n', ...
        x_opt(1), gDynOnPct, gDynOffPct, x_opt(4), x_opt(5), x_opt(6), optimizedVals.F(i));

    % ---- Full-length re-simulation for figures ----
    [r_t, hsL, mL, r, rs, rd, hsB, dataB, hsC, dataC] = runSpindleSimForOpt_IdealSine(...
        t, testDataMTU.sineStart, testDataMTU.MTUfreq, testDataMTU.act_freq, ...
        sarcC, sarcB, gDynOnPct, gDynOffPct, ...
        testDataMTU.mtData, sarcC_pCaToActGridded, sarcC_ActToPcaGridded, cycle_period);
    [t_firing, r_IFR] = integrateAndFire_v2(r_t, r, 1);

    [sarcC, sarcB] = getIntrafusal_pCa_IdealSine(...
        t, testDataMTU.sineStart, testDataMTU.act_freq, sarcC, sarcB, gDynOnPct, gDynOffPct, ...
        sarcC_pCaToActGridded, sarcC_ActToPcaGridded, cycle_period);

    sarcE.actToPlot = sarcE_pCaToActGridded(testDataMTU.sarcE.pCa);
    sarcC.actToPlot = sarcC_pCaToActGridded(sarcC.pCa);
    sarcB.actToPlot = sarcB_pCaToActGridded(sarcB.pCa);

    % ---- Ia fit metrics from the EXACT objective comparison ----
    x_inner_scaled = x_opt([1 4 5 6]) .* scaleVec_inner;
    [costVal, tr] = objFuncWithFixedTiming_IdealSine_rPotential(x_inner_scaled, scaleVec_inner, ...
        gDynOnPct, gDynOffPct, sarcC_base, sarcB_base, TaylorData, testDataMTU, t, ...
        sarcC_pCaToActGridded, sarcC_ActToPcaGridded, cycle_period, smoothWin);
    if ~isempty(tr.model) && numel(tr.model) > 1
        mN = tr.model(:); tN = tr.taylor(:);
        pearson_r = corr(mN, tN);
        SS_res = sum((tN-mN).^2); SS_tot = sum((tN-mean(tN)).^2);
        residual_R2 = 1 - SS_res/SS_tot; rmse = sqrt(mean((mN-tN).^2));
    else
        pearson_r = NaN; residual_R2 = NaN; rmse = NaN;
    end

    fiberResults(i).sarcE = testDataMTU.sarcE; fiberResults(i).sarcB = sarcB; fiberResults(i).sarcC = sarcC;
    fiberResults(i).hsE = testDataMTU.hsE; fiberResults(i).hsB = hsB; fiberResults(i).hsC = hsC;
    fiberResults(i).mtData = testDataMTU.mtData; fiberResults(i).dataB = dataB; fiberResults(i).dataC = dataC;
    fiberResults(i).gstat_initial_pCa = x_opt(4); fiberResults(i).gstat_activating_pCa = x_opt(5); fiberResults(i).phase_shift = x_opt(6);
    spindleResults(i).r_t = r_t; spindleResults(i).hsL = hsL; spindleResults(i).mL = mL;
    spindleResults(i).r = r; spindleResults(i).rs = rs; spindleResults(i).rd = rd;
    spindleResults(i).t_firing = t_firing; spindleResults(i).r_IFR = r_IFR; spindleResults(i).cost = costVal;
    spindleResults(i).pearson_r = pearson_r; spindleResults(i).residual_R2 = residual_R2; spindleResults(i).rmse = rmse;

    % ---- IFR shape fit (REFERENCE ONLY -- not the optimized quantity) ----
    % Same window/normalization as the objective, applied to the IFR at spike times.
    t_firing_pct = (t_firing - time_offset) / cycle_period * 100;
    vf = t_firing_pct > 0 & t_firing_pct < 150 & ~isnan(r_IFR);
    tayAtSpikes = TaylorData.activeIaTA_fineGridded(t_firing_pct(vf));
    ok = ~isnan(tayAtSpikes);
    ifrN = r_IFR(vf); ifrN = ifrN(ok) / mean(ifrN(ok));
    tayN_ifr = tayAtSpikes(ok) / mean(tayAtSpikes(ok));
    ifr_phase = t_firing_pct(vf); ifr_phase = ifr_phase(ok);
    if numel(ifrN) > 1
        ifr_r = corr(ifrN(:), tayN_ifr(:));
        ifr_rmse = sqrt(mean((ifrN(:) - tayN_ifr(:)).^2));
    else
        ifr_r = NaN; ifr_rmse = NaN;
    end
    spindleResults(i).ifr_pearson_r = ifr_r; spindleResults(i).ifr_rmse = ifr_rmse;

    t_norm = normalize_time(t); r_t_norm = normalize_time(t_firing);
    t_pct = t_norm * 100;

    %% One comprehensive figure per solution
    % rows: lengths | activations | r vs Taylor (THE OPTIMIZED COMPARISON) | IFR vs Taylor (reference)
    figure(100 + i); clf; set(gcf, 'Position', [60 40 1100 950], 'Color', 'w');
    cA = [0.8392 0.1529 0.1569]; cS = [0.1216 0.4667 0.7059]; cD = [0.1725 0.6275 0.1725];
    cR = [1 0.6 0]; cI = [0.5 0.2 0.8]; cE = [0.1 0.1 0.1];

    ax(1) = subplot(4,1,1); hold on;
    plot(t_pct, fiberResults(i).mtData.cmd_length/1300, 'k-', 'LineWidth', 1.5, 'DisplayName', 'MTU commanded');
    plot(t_pct, fiberResults(i).mtData.hs_length/1300, '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 2, 'DisplayName', 'Fascicle');
    ylabel('Length [L_0]'); legend('Location','best','Box','off'); grid on;
    title(sprintf('Solution %d: cost = %.6f  |  gDyn pCa %.3f (%.1f%% act) ON %.1f-%.1f%%  |  gStat pCa %.3f/%.3f, phase %.3f s', ...
        i, optimizedVals.F(i), x_opt(1), 100*sarcB_pCaToActGridded(x_opt(1)), gDynOnPct, gDynOffPct, x_opt(4), x_opt(5), x_opt(6)), ...
        'FontWeight', 'normal');

    ax(2) = subplot(4,1,2); hold on;
    plot(t_pct, fiberResults(i).sarcE.act, '-', 'Color', cA, 'LineWidth', 2, 'DisplayName', '\alpha (extrafusal)');
    plot(t_pct, fiberResults(i).sarcC.actToPlot, '-', 'Color', cS, 'LineWidth', 2, 'DisplayName', '\gamma_{static} (sinusoid)');
    plot(t_pct, fiberResults(i).sarcB.actToPlot, '-', 'Color', cD, 'LineWidth', 2, 'DisplayName', '\gamma_{dynamic} (pulse)');
    ylabel('Activation'); legend('Location','best','Box','off'); grid on; ylim([-0.02 1.02]);

    ax(3) = subplot(4,1,3); hold on;
    plot(tr.phase*100, tr.taylor, 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', cE, 'MarkerEdgeColor', cE, 'DisplayName', 'Taylor Ia (mean-norm)');
    plot(tr.phase*100, tr.model, '-', 'Color', cR, 'LineWidth', 2, 'DisplayName', 'model receptor potential (mean-norm)');
    ylabel('r / mean'); legend('Location','best','Box','off'); grid on;
    title(sprintf('OPTIMIZED comparison: receptor potential vs Taylor  --  r = %.3f, R^2 = %.3f, RMSE = %.4f', ...
        pearson_r, residual_R2, rmse), 'FontWeight', 'normal');

    ax(4) = subplot(4,1,4); hold on;
    plot(ifr_phase, tayN_ifr, 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', cE, 'MarkerEdgeColor', cE, 'DisplayName', 'Taylor Ia (mean-norm, at spike times)');
    plot(ifr_phase, ifrN, '.', 'Color', cI, 'MarkerSize', 9, 'DisplayName', 'model IFR (mean-norm)');
    ylabel('IFR / mean'); xlabel('% gait cycle'); legend('Location','best','Box','off'); grid on;
    title(sprintf('REFERENCE (not optimized): IFR vs Taylor  --  r = %.3f, RMSE = %.4f   [raw IFR max %.0f spikes/s]', ...
        ifr_r, ifr_rmse, max(r_IFR(vf))), 'FontWeight', 'normal');
    linkaxes(ax, 'x'); xlim([0 150]);

    fprintf('  r-potential fit (OPTIMIZED): r=%.4f, R^2=%.4f, RMSE=%.4f, cost=%.6f\n', pearson_r, residual_R2, rmse, costVal);
    fprintf('  IFR fit (reference only)   : r=%.4f, RMSE=%.4f\n', ifr_r, ifr_rmse);
end

%% Save
outputFile = fullfile(paths.regenerated, ...
    sprintf('OptimizedSimResults_HybridOpt_IdealSine_grid_rPotential_Sim%d_%d.mat', simNo, date));
save(outputFile, 'fiberResults', 'spindleResults', 'optimizedVals', ...
     'TaylorData', 'testDataMTU', 'MTUfreq', 'cycle_period', 'time_offset', ...
     'extrafusal_config', 't', 'time_step', 'smoothWin', 'git_hash');

fprintf('\n=== Done. Results saved to: %s ===\n', outputFile);
fprintf('Total time: %.1f s\n', toc);
