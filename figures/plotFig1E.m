% PLOTFIG1E  Figure 1E: gamma drive inferred for an idealized sinusoidal stretch.
%
% Rows, 0-150% of the cycle, all model:
%   1  MTU and fascicle length
%   2  alpha activation
%   3  gamma static activation
%   4  gamma dynamic activation
%   5  receptor potential (the fitted quantity); passive dashed
%   6  Ia firing; active closed circles, passive open circles
% Activation rows share one [0 1] scale. The fit of the receptor potential to
% the recorded Ia firing (Taylor et al. 2006) is printed with the optimized
% parameters. Lengths are in L0 = 1300 nm, the resting length (the simulation
% operates about 1280 nm).
%
% Inputs   data/simulations/OptimizedSimResults_HybridOpt_IdealSine_grid_rPotential_Sim1_20260814.mat
%          (fig1E_simulateOptimum.m)
%          data/simulations/GammaDriveFwdSim_IdealSinePassive_20260815.mat (fig1E_simulatePassive.m)
% Output   figures/output/Fig1E.{pdf,png,fig}

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
paths = getProjectPaths();

%% ==== Inputs (deposited run; change these to plot a new run) ====
simNo = 1;
date = 20260814;                                                 % optimization run date
passiveFile = 'GammaDriveFwdSim_IdealSinePassive_20260815.mat';  % '' to omit
solIdx = [7];              % manuscript: solution 7; [] = lowest cost
%% ================================================================

outDir = paths.results;

colors.mtu = [0, 0, 0]; colors.fascicle = [0.5, 0.5, 0.5];
colors.emg = [0.8, 0.2, 0.2]; colors.gstat = [0.2, 0.4, 0.8];
colors.gdyn = [0.2, 0.6, 0.3]; colors.Ia = [0.5, 0.2, 0.6];
colors.Ia_light = [0.7, 0.5, 0.8]; colors.r = [1.0, 0.6, 0.0];
fp.width = 8; fp.height = 11.5; fp.fontName = 'Arial'; fp.fontSize = 10; fp.lineWidth = 1.5; fp.markerSize = 4;

optName = sprintf('OptimizedSimResults_HybridOpt_IdealSine_grid_rPotential_Sim%d_%d.mat', simNo, date);
f = fullfile(paths.simulations, optName);
fprintf('Loading %s\n', f);
D = load(f);

costs = D.optimizedVals.F;
if isempty(solIdx), [~, solIdx] = min(costs); end
fprintf('Solution %d of %d, cost %.6f\n', solIdx, numel(costs), costs(solIdx));

t = D.t; time_offset = D.time_offset; cycle_period = D.cycle_period;
t_pct = (t - time_offset)/cycle_period*100;
vr = t_pct >= 0 & t_pct <= 150;
L0 = 1300;   % resting length, nm; not the 1280 nm operating length

FR = D.fiberResults(solIdx); SP = D.spindleResults(solIdx);

pr = [];
if ~isempty(passiveFile)
    pf = fullfile(paths.simulations, passiveFile);
    if isfile(pf), P = load(pf); pr = P.results; else, warning('Passive file not found: %s', passiveFile); end
end

fig = figure('Units','inches','Position',[1 1 fp.width fp.height],'Color','w','PaperPositionMode','auto');

ax1 = subplot(6,1,1); hold on;
plot(t_pct(vr), FR.mtData.cmd_length(vr)/L0, '-', 'Color', colors.mtu, 'LineWidth', fp.lineWidth);
plot(t_pct(vr), FR.mtData.hs_length(vr)/L0,  '-', 'Color', colors.fascicle, 'LineWidth', fp.lineWidth);
ylabel(sprintf('Length (L_0 = %g nm)', L0), 'FontSize', fp.fontSize, 'FontName', fp.fontName);
title('Ideal Sinusoid Inputs — receptor-potential fit', 'FontSize', fp.fontSize, 'FontName', fp.fontName, 'FontWeight','normal');
set(gca,'XTickLabel',[],'FontSize',fp.fontSize,'FontName',fp.fontName); xlim([0 150]); box off;

ax2 = subplot(6,1,2); hold on;
plot(t_pct(vr), FR.sarcE.act(vr), '-', 'Color', colors.emg, 'LineWidth', fp.lineWidth);
ylabel('\alpha Activation','FontSize',fp.fontSize,'FontName',fp.fontName);
set(gca,'XTickLabel',[],'FontSize',fp.fontSize,'FontName',fp.fontName); xlim([0 150]); ylim([0 1]); set(gca,'YTick',[0 0.5 1]); box off;

ax3 = subplot(6,1,3); hold on;
gs = FR.sarcC.actToPlot;
plot(t_pct(vr), gs(vr), '-', 'Color', colors.gstat, 'LineWidth', fp.lineWidth);
ylabel('\gamma_{static}','FontSize',fp.fontSize,'FontName',fp.fontName);
set(gca,'XTickLabel',[],'FontSize',fp.fontSize,'FontName',fp.fontName); xlim([0 150]);
ylim([0 1]); set(gca,'YTick',[0 0.5 1]); box off;

ax4 = subplot(6,1,4); hold on;
gd = FR.sarcB.actToPlot;
plot(t_pct(vr), gd(vr), '-', 'Color', colors.gdyn, 'LineWidth', fp.lineWidth);
ylabel('\gamma_{dynamic}','FontSize',fp.fontSize,'FontName',fp.fontName);
set(gca,'XTickLabel',[],'FontSize',fp.fontSize,'FontName',fp.fontName); xlim([0 150]);
ylim([0 1]); set(gca,'YTick',[0 0.5 1]); box off;

%% Row 5: receptor potential (the fitted quantity)
ax5 = subplot(6,1,5); hold on;
rp = (SP.r_t - time_offset)/cycle_period*100; vrr = rp >= 0 & rp <= 150;
hR = plot(rp(vrr), SP.r(vrr), '-', 'Color', colors.r, 'LineWidth', fp.lineWidth);
lblR = {'Active (fitted)'};
if ~isempty(passiveFile) && exist('pr','var') && ~isempty(pr)
    rpp = (pr.spindleResults.r_t - (pr.t(pr.sineStart) + pr.cycle_period))/pr.cycle_period*100;
    vpp = rpp >= 0 & rpp <= 150;
    hRp = plot(rpp(vpp), pr.spindleResults.r(vpp), '--', 'Color', colors.r, 'LineWidth', fp.lineWidth);
    legend([hR hRp], [lblR {'Passive'}], 'Location','best','Box','off','FontSize',8);
end
ylabel('Receptor potential r (a.u.)','FontSize',fp.fontSize,'FontName',fp.fontName);
set(gca,'XTickLabel',[],'FontSize',fp.fontSize,'FontName',fp.fontName); xlim([0 150]); box off;

%% Row 6: Ia firing rate -- closed circles active, open circles passive
ax6 = subplot(6,1,6); hold on;
tf_pct = (SP.t_firing - time_offset)/cycle_period*100;
vf = tf_pct >= 0 & tf_pct <= 150 & isfinite(SP.r_IFR);
h = markers(gca, tf_pct(vf), SP.r_IFR(vf), colors.Ia, fp.markerSize, true);
lbl = {'Active (optimized)'};
if ~isempty(passiveFile) && exist('pr','var') && ~isempty(pr)
    tp = (pr.spindleResults.t_firing - (pr.t(pr.sineStart) + pr.cycle_period))/pr.cycle_period*100;
    vp = tp >= 0 & tp <= 150 & isfinite(pr.spindleResults.r_IFR);
    hp = markers(gca, tp(vp), pr.spindleResults.r_IFR(vp), colors.Ia, fp.markerSize, false);
    h = [h hp]; lbl{end+1} = 'Passive';
end
ylabel('Ia (spikes/s)','FontSize',fp.fontSize,'FontName',fp.fontName);
xlabel('% Gait Cycle','FontSize',fp.fontSize,'FontName',fp.fontName);
set(gca,'FontSize',fp.fontSize,'FontName',fp.fontName); xlim([0 150]); box off;
legend(h, lbl, 'Location','best','Box','off','FontSize',8);

linkaxes([ax1 ax2 ax3 ax4 ax5 ax6],'x');

fprintf('\nOptimized parameters (solution %d):\n', solIdx);
xo = D.optimizedVals.X_opt(solIdx,:);
fprintf('  sarcB.activating_pCa = %.4f  (%.1f%% bag activation)\n', xo(1), 100*max(gd));
fprintf('  gDynOnPct = %.1f%%   gDynOffPct = %.1f%%\n', xo(2), xo(3));
fprintf('  sarcC.initial_pCa = %.4f   sarcC.activating_pCa = %.4f  (%.1f-%.1f%% activation)\n', ...
    xo(4), xo(5), 100*min(gs(vr)), 100*max(gs(vr)));
fprintf('  sarcC.act_phaseShift_s = %.4f s\n', xo(6));
fprintf('  r-potential fit: r = %.3f, R^2 = %.3f, RMSE = %.4f\n', ...
    SP.pearson_r, SP.residual_R2, SP.rmse);

base = 'Fig1E';
if solIdx ~= 7, base = sprintf('Fig1E_sol%d', solIdx); end
exportgraphics(fig, fullfile(outDir, [base '.png']), 'Resolution', 300);
print(fig, fullfile(outDir, [base '.pdf']), '-dpdf', '-vector', '-bestfit');
saveas(fig, fullfile(outDir, [base '.fig']));
fprintf('saved %s.{png,pdf,fig} to %s\n', base, outDir);

% ------------------------------------------------------------------------
function h = markers(ax, x, y, c, sz, filled)
% Single-path circle markers. A marker with BOTH a face and an edge colour is
% written to PDF as two overlapping paths, which Illustrator shows as two
% stacked circles per point. Setting exactly one keeps it to one path:
% closed = fill only, open = stroke only.
    if filled
        h = plot(ax, x, y, 'o', 'MarkerSize', sz, 'MarkerFaceColor', c, ...
            'MarkerEdgeColor', 'none', 'LineStyle', 'none');
    else
        h = plot(ax, x, y, 'o', 'MarkerSize', sz, 'MarkerFaceColor', 'none', ...
            'MarkerEdgeColor', c, 'LineWidth', 0.75, 'LineStyle', 'none');
    end
end
