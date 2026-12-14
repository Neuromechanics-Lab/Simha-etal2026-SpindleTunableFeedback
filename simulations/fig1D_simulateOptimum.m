% FIG1D_SIMULATEOPTIMUM  Re-simulate the Figure 1D optimization solutions.
%
% Loads the solutions saved by fig1D_optimizeGammaDrive.m and runs each one
% over the full simulation length, keeping the traces plotted in Figure 1D.
% Fit metrics (r, R^2, RMSE) are computed with the optimizer's own cost; Ia
% firing (integrate-and-fire) is computed for plotting.
%
% Input    data/simulations/HybridOptResultsSim1_Bspline_5cp_gDynBspline5_grid_rPotential_<date>.mat
% Output   data/regenerated/OptimizedSimResults_HybridOpt_gDynBspline5_rPotential_Sim1_<date>.mat
% Runtime  about 2 min (see README)
% Next     figures/plotFig1D.m

clear
close all

%% Shared configuration
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Which optimization run to re-simulate (the deposited run is 20260814)
simNo = 1;
nCP_gDyn_file = 5;   % nCP_gDyn of the run (appears in the results filename)
date = 20260814;     % date in the optimization results filename
nSolToRun = [];      % [] = all polish solutions; or e.g. 1:3 (best-first order)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

resultsFile = fullfile(paths.simulations, ...
    sprintf('HybridOptResultsSim%d_Bspline_5cp_gDynBspline%d_grid_rPotential_%d.mat', ...
    simNo, nCP_gDyn_file, date));
fprintf('Loading optimization results from: %s\n', resultsFile);
optimizedVals = load(resultsFile);

nB = optimizedVals.nCP_gDyn;
nSol = size(optimizedVals.X_opt, 1);
if isempty(nSolToRun), nSolToRun = 1:nSol; end
fprintf('Found %d polish solutions (gDyn phase fixed at %.4f s); running %d\n', ...
    nSol, optimizedVals.gDynPhase_fixed, numel(nSolToRun));

%% Extract saved quantities (full-length t / data)
t = optimizedVals.t;
time_step = optimizedVals.time_step;
TaylorData = optimizedVals.testDataSpindle;
testDataMTU = optimizedVals.testDataMTU;
MTUfreq = testDataMTU.MTUfreq;
cycle_period = 1 / MTUfreq;
sineStart_time = t(testDataMTU.sineStart);
pCatoAct = optimizedVals.pCatoAct;
sarcB_base = optimizedVals.sarcB_base;
sarcC_base = optimizedVals.sarcC_base;
scaleVec_inner = optimizedVals.scaleVec_inner;
smoothWin = optimizedVals.smoothWin;
gDynPhase_fixed = optimizedVals.gDynPhase_fixed;

sarcE_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormE);
sarcC_pCaToActGridded = optimizedVals.sarcC_pCaToActGridded;
sarcC_ActToPcaGridded = optimizedVals.sarcC_ActToPcaGridded;
sarcB_pCaToActGridded = optimizedVals.sarcB_pCaToActGridded;
sarcB_ActToPcaGridded = optimizedVals.sarcB_ActToPcaGridded;

time_offset = sineStart_time + cycle_period;
normalize_time = @(tv) (tv - time_offset) / cycle_period;

%% Loop over solutions (X_opt rows: [gDyn cp 1..nB, gStat cp 1..5, gStat phase])
tic
for j = 1:numel(nSolToRun)
    i = nSolToRun(j);
    fprintf('\n=== Solution %d of %d ===\n', i, nSol);
    x_opt = optimizedVals.X_opt(i, :);
    gDyn_control_points  = x_opt(1:nB)';
    sarcC_control_points = x_opt(nB+1:nB+5)';
    sarcC_phaseShift_s   = x_opt(nB+6);

    sarcB = sarcB_base; sarcC = sarcC_base;
    fprintf('  gDyn cp(pCa)=[%s] phase=%.4fs | gStat cp=[%s] phase=%.3fs | cost=%.6f\n', ...
        sprintf('%.3f ', gDyn_control_points), gDynPhase_fixed, ...
        sprintf('%.3f ', sarcC_control_points), sarcC_phaseShift_s, optimizedVals.F(i));

    % ---- Full-length re-simulation ----
    [r_t, hsL, mL, r, rs, rd, hsB, dataB, hsC, dataC] = runSpindleSimForOpt_Bspline_5cp_gDynBspline(...
        t, testDataMTU.sineStart, testDataMTU.MTUfreq, testDataMTU.act_freq, ...
        sarcC, sarcB, gDyn_control_points, gDynPhase_fixed, ...
        sarcC_control_points, sarcC_phaseShift_s, ...
        testDataMTU.mtData, sarcC_pCaToActGridded, sarcC_ActToPcaGridded, ...
        sarcB_pCaToActGridded, sarcB_ActToPcaGridded);
    [t_firing, r_IFR] = integrateAndFire_v2(r_t, r, 1);

    [sarcC, sarcB] = getIntrafusal_pCa_Bspline_5cp_gDynBspline(...
        t, testDataMTU.sineStart, testDataMTU.MTUfreq, testDataMTU.act_freq, ...
        sarcC, sarcB, gDyn_control_points, gDynPhase_fixed, ...
        sarcC_control_points, sarcC_phaseShift_s, ...
        sarcC_pCaToActGridded, sarcC_ActToPcaGridded, ...
        sarcB_pCaToActGridded, sarcB_ActToPcaGridded);

    sarcE.actToPlot = sarcE_pCaToActGridded(testDataMTU.sarcE.pCa);
    sarcC.actToPlot = sarcC_pCaToActGridded(sarcC.pCa);
    sarcB.actToPlot = sarcB_pCaToActGridded(sarcB.pCa);

    % ---- Fit metrics from the EXACT optimizer cost (receptor potential) ----
    x_inner_scaled = x_opt .* scaleVec_inner;
    [costVal, tr] = objFuncWithFixedPhase_Bspline_5cp_gDynBspline_rPotential(x_inner_scaled, scaleVec_inner, ...
        gDynPhase_fixed, sarcC_base, sarcB_base, TaylorData, testDataMTU, t, ...
        sarcC_pCaToActGridded, sarcC_ActToPcaGridded, sarcB_pCaToActGridded, sarcB_ActToPcaGridded, ...
        nB, smoothWin);
    if ~isempty(tr.model) && numel(tr.model) > 1
        mN = tr.model(:); tN = tr.taylor(:);
        pearson_r = corr(mN, tN);
        SS_res = sum((tN - mN).^2); SS_tot = sum((tN - mean(tN)).^2);
        residual_R2 = 1 - SS_res/SS_tot;
        rmse = sqrt(mean((mN - tN).^2));
    else
        pearson_r = NaN; residual_R2 = NaN; rmse = NaN;
    end

    % Store
    fiberResults(i).sarcE = testDataMTU.sarcE; fiberResults(i).sarcB = sarcB; fiberResults(i).sarcC = sarcC;
    fiberResults(i).hsE = testDataMTU.hsE; fiberResults(i).hsB = hsB; fiberResults(i).hsC = hsC;
    fiberResults(i).mtData = testDataMTU.mtData; fiberResults(i).dataB = dataB; fiberResults(i).dataC = dataC;
    fiberResults(i).gDyn_control_points = gDyn_control_points; fiberResults(i).gDynPhase_s = gDynPhase_fixed;
    fiberResults(i).control_points = sarcC_control_points; fiberResults(i).phase_shift = sarcC_phaseShift_s;
    spindleResults(i).r_t = r_t; spindleResults(i).hsL = hsL; spindleResults(i).mL = mL;
    spindleResults(i).r = r; spindleResults(i).rs = rs; spindleResults(i).rd = rd;
    spindleResults(i).t_firing = t_firing; spindleResults(i).r_IFR = r_IFR;
    spindleResults(i).cost = costVal;
    spindleResults(i).pearson_r = pearson_r; spindleResults(i).residual_R2 = residual_R2; spindleResults(i).rmse = rmse;

    t_norm = normalize_time(t);
    r_t_norm = normalize_time(t_firing);

    %% Fig 1: drives + lengths + receptor potential + Ia IFR
    figure(100 + i); clf; set(gcf, 'Position', [100 100 1200 900]);
    cpTimes = linspace(0, 1, nB + 1); cpTimes = cpTimes(1:end-1);
    ax(1) = subplot(5,1,1); hold on;
    plot(t_norm, fiberResults(i).sarcE.act, '-', 'Color', [0.8392 0.1529 0.1569], 'LineWidth', 2.5, 'DisplayName', '\alpha motor (extrafusal)');
    plot(t_norm, fiberResults(i).sarcC.actToPlot, '-', 'Color', [0.1216 0.4667 0.7059], 'LineWidth', 2, 'DisplayName', '\gamma static (B-spline 5cp)');
    plot(t_norm, fiberResults(i).sarcB.actToPlot, '-', 'Color', [0.1725 0.6275 0.1725], 'LineWidth', 2, 'DisplayName', sprintf('\\gamma dynamic (B-spline %dcp)', nB));
    plot([0 0.2 0.4 0.6 0.8], sarcC_pCaToActGridded(sarcC_control_points), 'ko', 'MarkerSize', 9, 'MarkerFaceColor', [0.1216 0.4667 0.7059], 'DisplayName', '\gamma_s control points');
    plot(cpTimes + gDynPhase_fixed/cycle_period, sarcB_pCaToActGridded(gDyn_control_points), 'ks', 'MarkerSize', 9, 'MarkerFaceColor', [0.1725 0.6275 0.1725], 'DisplayName', '\gamma_d control points');
    ylabel('Activation'); legend('Location','best'); grid on;
    title(sprintf('Solution %d: cost = %.6f (receptor-potential shape cost)', i, optimizedVals.F(i)));
    ax(2) = subplot(5,1,2); hold on;
    plot(t_norm, fiberResults(i).sarcC.pCa, '-', 'Color', [0.1216 0.4667 0.7059], 'LineWidth', 2, 'DisplayName', '\gamma static (pCa)');
    plot(t_norm, fiberResults(i).sarcB.pCa, '-', 'Color', [0.1725 0.6275 0.1725], 'LineWidth', 2, 'DisplayName', '\gamma dynamic (pCa)');
    ylabel('pCa'); set(gca,'YDir','reverse'); legend('Location','best'); grid on; title('Gamma drives (pCa)');
    ax(3) = subplot(5,1,3); hold on;
    plot(t_norm, fiberResults(i).mtData.cmd_length/1300, 'k-', 'LineWidth', 1.5, 'DisplayName', 'MTU commanded');
    plot(t_norm, fiberResults(i).mtData.hs_length/1300, '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 2, 'DisplayName', 'Fascicle');
    ylabel('Length [L_0]'); legend('Location','best'); grid on;
    ax(4) = subplot(5,1,4); hold on;
    plot(t_norm, r, 'k-', 'LineWidth', 1.5); ylabel('Receptor potential'); grid on;
    ax(5) = subplot(5,1,5); hold on;
    plot(r_t_norm, r_IFR, 'k.', 'MarkerSize', 8, 'DisplayName', 'Model Ia IFR (reference)'); ylabel('Ia IFR [spikes/s]'); xlabel('Time [gait cycles]'); legend('Location','best'); grid on;
    linkaxes(ax, 'x'); xlim([0 2.5]);

    %% Fig 2: normalized (shape) overlay used for metrics
    figure(200 + i); clf; set(gcf, 'Position', [200 150 800 600], 'Color', 'w');
    plot(tr.phase*100, tr.model, '-', 'LineWidth', 1.6, 'Color', [1 0.6 0], 'DisplayName', 'Model r (mean-normalized)'); hold on;
    plot(tr.phase*100, tr.taylor, 'o', 'MarkerSize', 5, 'MarkerFaceColor', [0.1 0.1 0.1], 'MarkerEdgeColor', [0.1 0.1 0.1], 'DisplayName', 'Taylor Ia (mean-normalized)');
    xlabel('% gait cycle'); ylabel('Mean-normalized signal'); grid on; legend('Location','best','Box','off');
    title(sprintf('Solution %d: r=%.3f, R^2=%.3f, RMSE=%.4f (receptor-potential shape cost)', i, pearson_r, residual_R2, rmse));

    fprintf('  Fit (r shape): r=%.4f, R^2=%.4f, RMSE=%.4f, cost=%.6f\n', pearson_r, residual_R2, rmse, costVal);
end

%% Save
outputFile = fullfile(paths.regenerated, ...
    sprintf('OptimizedSimResults_HybridOpt_gDynBspline%d_rPotential_Sim%d_%d.mat', nB, simNo, date));
save(outputFile, 'fiberResults', 'spindleResults', 'optimizedVals', ...
     'TaylorData', 'testDataMTU', 'MTUfreq', 'cycle_period', 'time_offset', ...
     't', 'time_step', 'smoothWin', 'git_hash');

fprintf('\n=== Done. Results saved to: %s ===\n', outputFile);
fprintf('Total time: %.1f s\n', toc);
