function plotFig1D()
% PLOTFIG1D  Figure 1D: gamma drive inferred from recorded cat locomotion.
%
% Rows, 0-150% of the cycle:
%   1  MTU and fascicle length (model input)
%   2  EMG            recorded (dots, left axis) and model alpha (line, right)
%   3  gamma static   recorded firing (dots, left) and model drive (right)
%   4  gamma dynamic  recorded firing (dots, left) and model drive (right).
%                     The recorded trace comes from a different trial (Taylor
%                     et al. 2006, panel 3; see plotFigS2.m): its time axis is
%                     rescaled from that trial's 735 ms cycle to the model's
%                     and shifted by +50% of the cycle.
%   5  Ia             recorded active firing (dots, left) and model Ia
%                     firing (right)
% The drive rows are dual-axis, with limits chosen so model and recording
% overlay for comparison by eye; Figure 1E instead uses one [0 1] activation
% scale. Fit metrics are printed: correlation and RMSE of the mean-normalized
% model trace against the recording, at the recorded samples.
%
% Inputs   data/simulations/OptimizedSimResults_HybridOpt_gDynBspline5_rPotential_Sim1_20260814.mat
%          (fig1D_simulateOptimum.m; solutions are stored best-first)
%          data/empirical/TaylorTAActivePassive/Taylor_TA_{EMG,gstat,gdyn,IaActive}.csv
% Output   figures/output/Fig1D.{pdf,png,fig}

%% ==== Inputs (deposited run; change these to plot a new run) ====
simNo = 1;
nCP_gDyn_file = 5;
date = 20260814;
nShow = 1;                                        % how many of the best solutions to overlay (manuscript: 1)
%% ================================================================

addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
paths = getProjectPaths();

% Colors / props
colors.mtu = [0, 0, 0]; colors.fascicle = [0.5, 0.5, 0.5];
colors.emg = [0.8, 0.2, 0.2]; colors.gstat = [0.2, 0.4, 0.8];
colors.gdyn = [0.2, 0.6, 0.3]; colors.Ia = [0.5, 0.2, 0.6]; colors.Ia_light = [0.7, 0.5, 0.8];
colors.r = [0.44, 0.24, 0.60]; % receptor potential (purple, as published and in Figure S1)
figProps.width = 8; figProps.height = 11.5; figProps.fontName = 'Arial';
figProps.fontSize = 10; figProps.lineWidth = 1.5; figProps.markerSize = 5;
shade = @(c, f) c + f * (1 - c);                  % blend toward white
solShade = [0, 0.45, 0.68];                       % per-rank blends (best = darkest)

%% Load results
optName = sprintf('OptimizedSimResults_HybridOpt_gDynBspline%d_rPotential_Sim%d_%d.mat', ...
    nCP_gDyn_file, simNo, date);
optFile = fullfile(paths.simulations, optName);
fprintf('Loading %s\n', optFile);
optData = load(optFile);
nShow = min(nShow, numel(optData.spindleResults));
costs = optData.optimizedVals.F(1:nShow);

%% Empirical data
empDir = fullfile(paths.empirical, 'TaylorTAActivePassive');
emgData = readmatrix(fullfile(empDir, 'Taylor_TA_EMG.csv'));
gstatData = readmatrix(fullfile(empDir, 'Taylor_TA_gstat.csv'));
gdynData = readmatrix(fullfile(empDir, 'Taylor_TA_gdyn.csv'));
activeIaData = readmatrix(fullfile(empDir, 'Taylor_TA_IaActive.csv'));

t = optData.t;
time_offset = optData.time_offset;
cycle_period = optData.cycle_period;
t_norm_pct = (t - time_offset) / cycle_period * 100;
valid_range = t_norm_pct >= 0 & t_norm_pct <= 150;
L0_ref = 1300;

% Recorded gamma dynamic: rescale its 735 ms cycle to the model's and shift +50%
T_gdyn_ms = 735; T_main_ms = cycle_period * 1000;
gdyn_pct_corrected = gdynData(:,1) * (T_gdyn_ms / T_main_ms) + 50;
validGdyn = ~isnan(gdynData(:,2)) & gdyn_pct_corrected >= 0 & gdyn_pct_corrected <= 150;

fig = figure('Units', 'inches', 'Position', [1, 1, figProps.width, figProps.height], ...
    'Color', 'w', 'PaperPositionMode', 'auto');

%% Row 1: lengths
ax1 = subplot(6, 1, 1); hold on;
plot(t_norm_pct(valid_range), optData.testDataMTU.mtData.cmd_length(valid_range) / L0_ref, ...
    '-', 'Color', colors.mtu, 'LineWidth', figProps.lineWidth);
plot(t_norm_pct(valid_range), optData.testDataMTU.mtData.hs_length(valid_range) / L0_ref, ...
    '-', 'Color', colors.fascicle, 'LineWidth', figProps.lineWidth);
ylabel('Length (L_0)', 'FontSize', figProps.fontSize, 'FontName', figProps.fontName);
set(gca, 'XTickLabel', [], 'FontSize', figProps.fontSize, 'FontName', figProps.fontName);
xlim([0 150]); ylim([0.9 1]); box off;

%% Row 2: EMG
ax2 = subplot(6, 1, 2);
yyaxis right;
plot(t_norm_pct(valid_range), optData.testDataMTU.sarcE.act(valid_range), '-', ...
    'Color', colors.emg, 'LineWidth', figProps.lineWidth);
ylabel('Model', 'FontSize', figProps.fontSize); set(gca, 'YColor', colors.emg); ylim([0.3 0.7]);
yyaxis left;
plot(emgData(:,1), emgData(:,2), 'o', 'Color', colors.emg, 'MarkerSize', figProps.markerSize, 'MarkerFaceColor', colors.emg);
ylabel('Empirical', 'FontSize', figProps.fontSize);
set(gca, 'YColor', colors.emg, 'XTickLabel', [], 'FontSize', figProps.fontSize, 'FontName', figProps.fontName);
xlim([0 150]); box off;

%% Row 3: gamma static (top-N overlaid)
ax3 = subplot(6, 1, 3);
yyaxis right; hold on;
hSol = gobjects(1, nShow);
for s = nShow:-1:1
    m = optData.fiberResults(s).sarcC.actToPlot;
    hSol(s) = plot(t_norm_pct(valid_range), m(valid_range), '-', ...
        'Color', shade(colors.gstat, solShade(s)), 'LineWidth', figProps.lineWidth + 0.4*(s==1));
end
ylabel('Model', 'FontSize', figProps.fontSize); set(gca, 'YColor', colors.gstat); ylim([0 1]);
yyaxis left;
vG = ~isnan(gstatData(:,2));
plot(gstatData(vG,1), gstatData(vG,2), 'o', 'Color', colors.gstat, 'MarkerSize', figProps.markerSize, 'MarkerFaceColor', colors.gstat);
ylabel('Empirical', 'FontSize', figProps.fontSize);
set(gca, 'YColor', colors.gstat, 'XTickLabel', [], 'FontSize', figProps.fontSize, 'FontName', figProps.fontName);
g1 = optData.fiberResults(1).sarcC.actToPlot;
[r_gstat, rmse_gstat] = computeFitMetrics(t_norm_pct(valid_range), g1(valid_range), gstatData(:,1), gstatData(:,2), 0, 150);
title(sprintf('\\gamma_{static}:  best sol  r = %.2f,  RMSE = %.3f', r_gstat, rmse_gstat), ...
    'FontSize', figProps.fontSize, 'FontWeight', 'normal');
lg = legend(hSol, arrayfun(@(s) sprintf('sol %d (cost %.5f)', s, costs(s)), 1:nShow, 'UniformOutput', false), ...
    'Location', 'northeast', 'Box', 'off', 'FontSize', 8);
xlim([0 150]); box off;

%% Row 4: gamma dynamic (top-N overlaid; empirical rescaled + 50% shifted)
ax4 = subplot(6, 1, 4);
yyaxis right; hold on;
gdynMax = 0;
for s = nShow:-1:1
    m = optData.fiberResults(s).sarcB.actToPlot;
    gdynMax = max(gdynMax, max(m(valid_range)));
    plot(t_norm_pct(valid_range), m(valid_range), '-', ...
        'Color', shade(colors.gdyn, solShade(s)), 'LineWidth', figProps.lineWidth + 0.4*(s==1));
end
ylabel('Model', 'FontSize', figProps.fontSize); set(gca, 'YColor', colors.gdyn);
ylim([0, max(0.05, gdynMax*1.15)]);
yyaxis left;
plot(gdyn_pct_corrected(validGdyn), gdynData(validGdyn,2), 'o', 'Color', colors.gdyn, ...
    'MarkerSize', figProps.markerSize, 'MarkerFaceColor', colors.gdyn);
ylabel('Empirical', 'FontSize', figProps.fontSize);
set(gca, 'YColor', colors.gdyn, 'XTickLabel', [], 'FontSize', figProps.fontSize, 'FontName', figProps.fontName);
gd1 = optData.fiberResults(1).sarcB.actToPlot;
if max(gd1(valid_range)) < 1e-6
    % best solution turns gamma dynamic fully off; shape metrics are undefined
    title('\gamma_{dynamic}:  best sol = OFF (0 activation)', ...
        'FontSize', figProps.fontSize, 'FontWeight', 'normal');
else
    [r_gdyn, rmse_gdyn] = computeFitMetrics(t_norm_pct(valid_range), gd1(valid_range), gdyn_pct_corrected, gdynData(:,2), 0, 150);
    title(sprintf('\\gamma_{dynamic}:  best sol  r = %.2f,  RMSE = %.3f', r_gdyn, rmse_gdyn), ...
        'FontSize', figProps.fontSize, 'FontWeight', 'normal');
end
xlim([0 150]); box off;

%% Row 5: receptor potential (empirical active Ia repeated for reference)
ax5 = subplot(6, 1, 5);
yyaxis left;
vA = ~isnan(activeIaData(:,2));
markers(gca, activeIaData(vA,1), activeIaData(vA,2), colors.Ia, figProps.markerSize, true); hold on;
ylabel('Empirical Ia (spikes/s)', 'FontSize', figProps.fontSize); set(gca, 'YColor', colors.Ia);
yyaxis right; hold on;
for s_ = nShow:-1:1
    SP = optData.spindleResults(s_);
    rp = (SP.r_t - time_offset) / cycle_period * 100; vr = rp >= 0 & rp <= 150;
    plot(rp(vr), SP.r(vr), '-', 'Color', shade(colors.r, solShade(s_)), ...
        'LineWidth', figProps.lineWidth + 0.4*(s_==1));
end
ylabel('Model r (a.u.)', 'FontSize', figProps.fontSize); set(gca, 'YColor', colors.r);
set(gca, 'XTickLabel', [], 'FontSize', figProps.fontSize, 'FontName', figProps.fontName);
title('Receptor potential (fitted quantity)', 'FontSize', figProps.fontSize, 'FontWeight', 'normal');
xlim([0 150]); box off;

%% Row 6: Ia firing rate (empirical active Ia again, model IFR)
ax6 = subplot(6, 1, 6);
yyaxis left;
markers(gca, activeIaData(vA,1), activeIaData(vA,2), colors.Ia, figProps.markerSize, true); hold on;
ylabel('Empirical Ia (spikes/s)', 'FontSize', figProps.fontSize); set(gca, 'YColor', colors.Ia);
yyaxis right; hold on;
for s_ = nShow:-1:1
    tf = optData.spindleResults(s_).t_firing; fr = optData.spindleResults(s_).r_IFR;
    tf_pct = (tf - time_offset) / cycle_period * 100;
    vf = tf_pct >= 0 & tf_pct <= 150 & isfinite(fr);
    markers(gca, tf_pct(vf), fr(vf), shade(colors.Ia_light, solShade(s_)), ...
        figProps.markerSize - 1, true);
end
ylabel('Model Ia (spikes/s)', 'FontSize', figProps.fontSize); set(gca, 'YColor', colors.Ia_light);
tf1 = optData.spindleResults(1).t_firing; fr1 = optData.spindleResults(1).r_IFR;
tf1_pct = (tf1 - time_offset) / cycle_period * 100;
v1 = tf1_pct >= 0 & tf1_pct <= 150 & isfinite(fr1);
[r_Ia, rmse_Ia] = computeFitMetrics(tf1_pct(v1), fr1(v1), activeIaData(:,1), activeIaData(:,2), 0, 150);
title(sprintf('Ia firing:  best sol  r = %.2f,  RMSE = %.3f', r_Ia, rmse_Ia), ...
    'FontSize', figProps.fontSize, 'FontWeight', 'normal');
xlabel('% Gait Cycle', 'FontSize', figProps.fontSize);
set(gca, 'FontSize', figProps.fontSize, 'FontName', figProps.fontName);
xlim([0 150]); box off;

linkaxes([ax1 ax2 ax3 ax4 ax5 ax6], 'x');

%% Console: per-solution summary
fprintf('\n%-5s %-10s %-24s %-10s %-10s\n', 'sol', 'cost', 'gDyn act (min-max)', 'Ia r', 'gStat r');
for s = 1:nShow
    gd = optData.fiberResults(s).sarcB.actToPlot;
    tf = optData.spindleResults(s).t_firing; fr = optData.spindleResults(s).r_IFR;
    tfp = (tf - time_offset) / cycle_period * 100; vf = tfp >= 0 & tfp <= 150 & ~isnan(fr);
    rIa_s = computeFitMetrics(tfp(vf), fr(vf), activeIaData(:,1), activeIaData(:,2), 0, 150);
    gs = optData.fiberResults(s).sarcC.actToPlot;
    rGs_s = computeFitMetrics(t_norm_pct(valid_range), gs(valid_range), gstatData(:,1), gstatData(:,2), 0, 150);
    fprintf('%-5d %-10.6f %8.4f - %-13.4f %-10.3f %-10.3f\n', s, costs(s), ...
        min(gd(valid_range)), max(gd(valid_range)), rIa_s, rGs_s);
end

%% Save
outDir = paths.results;
base = 'Fig1D';
if nShow > 1, base = sprintf('Fig1D_top%d', nShow); end
print(fig, fullfile(outDir, [base '.png']), '-dpng', '-r300', '-vector');   % vector: exportgraphics drops the yyaxis data here
print(fig, fullfile(outDir, [base '.pdf']), '-dpdf', '-vector', '-bestfit');
saveas(fig, fullfile(outDir, [base '.fig']));
fprintf('saved %s.{png,pdf,fig} to %s\n', base, outDir);

end

% ------------------------------------------------------------------------
function h = markers(ax, x, y, c, sz, filled)
% Single-path circle markers. A marker with BOTH a face and an edge colour is
% written to PDF as two overlapping paths, which Illustrator then shows as two
% stacked circles per point. Setting exactly one of them keeps it to one path:
% closed = fill only, open = stroke only.
    if filled
        h = plot(ax, x, y, 'o', 'MarkerSize', sz, 'MarkerFaceColor', c, ...
            'MarkerEdgeColor', 'none', 'LineStyle', 'none');
    else
        h = plot(ax, x, y, 'o', 'MarkerSize', sz, 'MarkerFaceColor', 'none', ...
            'MarkerEdgeColor', c, 'LineWidth', 0.75, 'LineStyle', 'none');
    end
end

% ------------------------------------------------------------------------
function [r, rmse, n] = computeFitMetrics(model_x, model_y, emp_x, emp_y, xlo, xhi)
% Correlation and RMSE of mean-normalized model vs recording, at the recorded
% samples within [xlo xhi].
    model_x = model_x(:); model_y = model_y(:);
    emp_x = emp_x(:); emp_y = emp_y(:);
    ek = emp_x >= xlo & emp_x <= xhi & ~isnan(emp_y);
    emp_x = emp_x(ek); emp_y = emp_y(ek);
    [mx, ia] = unique(model_x, 'stable'); my = model_y(ia);
    [mx, so] = sort(mx); my = my(so);
    model_at_emp = interp1(mx, my, emp_x, 'linear', NaN);
    ok = ~isnan(model_at_emp) & ~isnan(emp_y);
    if sum(ok) < 2, r = NaN; rmse = NaN; n = sum(ok); return; end
    m = model_at_emp(ok); e = emp_y(ok); n = sum(ok);
    mu = mean(m); eu = mean(e);
    if mu == 0 || ~isfinite(mu) || eu == 0 || ~isfinite(eu), r = NaN; rmse = NaN; return; end
    mN = m / mu; eN = e / eu;
    cc = corrcoef(mN, eN); r = cc(1, 2);
    rmse = sqrt(mean((mN - eN).^2));
end
