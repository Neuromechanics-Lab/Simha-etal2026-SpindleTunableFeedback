% PLOTFIGS1  Figure S1: model against published Ia recordings.
%
% Three blocks, one per simulation from figS1_simulate.m, each three rows:
%   length      MTU length input
%   activation  alpha, gamma static and gamma dynamic on one axis (lines of
%               equal level overlap), scaled per block
%   Ia signal   recorded firing (grey dots), model receptor potential (purple
%               line), model Ia firing (purple dots)
% Study, drive, protocol and the correlation r are annotated at right.
%
% Spindle signals are divided by their own mean over the plotted window. r is
% the correlation of the mean-normalized receptor potential with the recorded
% Ia, sampled only where recorded points exist (no interpolation across the
% afferent's silent gaps; tolerance 3x the median recorded sample spacing).
% The receptor potential is scored above its resting value, the mean of
% samples 1:10, where every simulation has all drives off by construction.
%
% Inputs   data/simulations/GammaDriveFwdSim1_20260817.mat, GammaDriveFwdSim2_20260817.mat,
%          GammaDriveFwdSim3_gDyn6pct_20260817.mat (figS1_simulate.m)
%          data/empirical/Baumann_Hulliger_1991, data/empirical/EmonetDenad
%          data/model/ActCurveSim1<date>.mat
% Output   figures/output/FigS1.{pdf,png}

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;

%% ==== Inputs (deposited run; change the date to plot a new run) ====
simDate = 20260817;   % date on the three simulation files
%% ===================================================================

baselineIdx = 1:10;   % zero-activation baseline window (by design, in every sim)

outDir = paths.results;

% activation-curve interpolants for the pCa -> activation rows
acFile = fullfile(paths.model, ...
    sprintf('ActCurveSim%d%d.mat', config.ActCurveSimNo, config.ActCurveDate));
AC = load(acFile);
p2aB = griddedInterpolant(fliplr(AC.pCaList), fliplr(AC.fracBoundNormB), 'linear');
p2aC = griddedInterpolant(fliplr(AC.pCaList), fliplr(AC.fracBoundNormC), 'linear');
p2aE = griddedInterpolant(fliplr(AC.pCaList), fliplr(AC.fracBoundNormE), 'linear');

% colours
color_emp  = [0.30 0.30 0.30];             % dark grey -- empirical Ia
color_r    = [0.44 0.24 0.60];             % purple -- model receptor potential
color_ifr  = [0.44 0.24 0.60];             % purple -- model IFR
color_len  = [0.50 0.50 0.50];             % grey -- MTU length
color_alph = [0.8392 0.1529 0.1569];       % red -- alpha
color_gs   = [0.1216 0.4667 0.7059];       % blue -- gamma static
color_gd   = [0.1725 0.6275 0.1725];       % green -- gamma dynamic
FS = 9; FN = 'Arial';

rows = struct( ...
  'simFile', {sprintf('GammaDriveFwdSim1_%d.mat', simDate), sprintf('GammaDriveFwdSim2_%d.mat', simDate), ...
              sprintf('GammaDriveFwdSim3_gDyn6pct_%d.mat', simDate)}, ...
  'csv', {fullfile('Baumann_Hulliger_1991', 'Baumann Hulliger 1991_IFR.csv'), ...
          fullfile('EmonetDenad', 'tonicGStat.csv'), ...
          fullfile('EmonetDenad', 'tonicGDyn.csv')}, ...
  'empMode', {'window', 'shiftfirst', 'shiftfirst'}, ...
  'empStart', {9.5, NaN, NaN}, ...
  'winLen', {2, 2/1.5, 2/1.5}, ...
  'modelOffset', {2.5, 1.5 + 3*(1/1.5)/4, 1.5 + 3*(1/1.5)/4}, ...  % B&H: +1 cycle past motion onset to skip the start-up transient (phase preserved at 1 Hz)
  'study', {'Baumann & Hulliger 1991', ['Emonet-D' char(233) 'nand et al. 1977'], ...
            ['Emonet-D' char(233) 'nand et al. 1977']}, ...
  'drive', {'passive', '0.5 tonic gamma static', '0.06 tonic gamma dynamic'}, ...
  'proto', {'1 Hz, 1.2% L_0', '1.5 Hz, 4% L_0', '1.5 Hz, 4% L_0'});

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 11 9.5], 'Renderer', 'painters');

% header legend (two lines)
axH = axes('Position', [0.03 0.89 0.94 0.10]); hold(axH, 'on');
plot(axH, 0.02, 0.75, 'o', 'MarkerSize', 4, 'MarkerFaceColor', color_emp, 'MarkerEdgeColor', 'none');
text(axH, 0.04, 0.75, 'empirical Ia', 'FontSize', FS, 'FontName', FN);
plot(axH, [0.26 0.31], [0.75 0.75], '-', 'Color', color_r, 'LineWidth', 1.6);
text(axH, 0.32, 0.75, 'model receptor potential', 'FontSize', FS, 'FontName', FN);
plot(axH, 0.73, 0.75, 'o', 'MarkerSize', 4, 'MarkerFaceColor', color_ifr, 'MarkerEdgeColor', 'none');
text(axH, 0.75, 0.75, 'model IFR', 'FontSize', FS, 'FontName', FN);
plot(axH, [0.005 0.035], [0.25 0.25], '-', 'Color', color_alph, 'LineWidth', 1.4);
text(axH, 0.04, 0.25, 'alpha', 'FontSize', FS, 'FontName', FN);
plot(axH, [0.26 0.31], [0.25 0.25], '-', 'Color', color_gs, 'LineWidth', 1.4);
text(axH, 0.32, 0.25, 'gamma static', 'FontSize', FS, 'FontName', FN);
plot(axH, [0.715 0.745], [0.25 0.25], '-', 'Color', color_gd, 'LineWidth', 1.4);
text(axH, 0.75, 0.25, 'gamma dynamic', 'FontSize', FS, 'FontName', FN);
xlim(axH, [0 1]); ylim(axH, [0 1]); axis(axH, 'off');

blockH = 0.285; traceW = 0.42; traceL = 0.18;
hMtu = 0.045; hAct = 0.045; hIa = 0.11; gap = 0.012;
fprintf('\n%-52s %8s\n', 'comparison', 'r');
for i = 1:numel(rows)
    C = rows(i);
    yBlock = 0.87 - i*blockH + 0.03;

    % ---- load sim ----
    f = fullfile(paths.simulations, C.simFile);
    S = load(f);
    sp = S.results.spindleResults; t = S.results.t;
    FR = S.results.fiberResults;
    if isfield(FR.mtData, 'mtuLen'), mtuL = FR.mtData.mtuLen; else, mtuL = FR.mtData.hs_length; end
    aE = p2aE(FR.sarcE.pCa(:)'); if numel(aE) ~= numel(t), aE = zeros(size(t)); end
    aC = p2aC(FR.sarcC.pCa(:)');
    aB = p2aB(FR.sarcB.pCa(:)');
    r_t = sp.r_t(:)'; r = sp.r(:)';
    ifr_t = sp.t_firing(:)'; ifr = sp.r_IFR(:)'; ifr(ifr < 0) = 0;

    % ---- empirical ----
    ef = fullfile(paths.empirical, C.csv);
    D = readmatrix(ef);
    ex = D(:, 1); ey = D(:, 2);
    if strcmp(C.empMode, 'window')
        m = ex >= C.empStart & ex <= C.empStart + C.winLen;
        ex = ex(m) - C.empStart; ey = ey(m);
    else
        ex = ex - ex(1); m = ex <= C.winLen; ex = ex(m); ey = ey(m);
    end
    [ex, si] = sort(ex); ey = ey(si); [ex, ui] = unique(ex, 'stable'); ey = ey(ui);
    eN = ey / mean(ey);

    % ---- model traces in window ----
    rSig = r - mean(r(baselineIdx)); rSig(rSig < 0) = 0;
    mt = r_t - C.modelOffset; wm = mt >= 0 & mt <= C.winLen;
    mtw = mt(wm); mN = rSig(wm) / mean(rSig(wm));
    it = ifr_t - C.modelOffset; wi = it >= 0 & it <= C.winLen;
    itw = it(wi); fN = ifr(wi) / mean(ifr(wi));
    lt = t - C.modelOffset; wl = lt >= 0 & lt <= C.winLen;
    ltw = lt(wl);

    % ---- gap-masked r ----
    gapTol = 3 * median(diff(ex));
    dNearest = arrayfun(@(x) min(abs(ex - x)), mtw);
    near = dNearest <= gapTol;
    emp_i = interp1(ex, eN, mtw(near), 'linear');
    v = ~isnan(emp_i); mSel = mN(near);
    cc = corrcoef(mSel(v), emp_i(v)); rval = cc(1, 2);
    fprintf('%-52s %8.3f\n', C.simFile, rval);

    % ---- row 1: MTU length ----
    axM = axes('Position', [traceL, yBlock + hIa + gap + hAct + gap, traceW, hMtu]); hold(axM, 'on');
    Lw = mtuL(wl); Ln = (Lw - min(Lw)) / (max(Lw) - min(Lw));
    plot(axM, ltw, Ln, '-', 'Color', color_len, 'LineWidth', 0.9);
    xlim(axM, [0 C.winLen]); ylim(axM, [-0.15 1.15]); axis(axM, 'off');
    text(axM, -0.05*C.winLen, 0.5, 'length', 'FontSize', FS, 'FontName', FN, 'HorizontalAlignment', 'right');

    % ---- row 2: activations (lines of equal level overlap) ----
    axA = axes('Position', [traceL, yBlock + hIa + gap, traceW, hAct]); hold(axA, 'on');
    plot(axA, ltw, aE(wl), '-', 'Color', color_alph, 'LineWidth', 1.4);
    plot(axA, ltw, aC(wl), '-', 'Color', color_gs, 'LineWidth', 1.4);
    plot(axA, ltw, aB(wl), '-', 'Color', color_gd, 'LineWidth', 1.4);
    xlim(axA, [0 C.winLen]);
    aMax = max([aE(wl), aC(wl), aB(wl)], [], 'all');   % per-block scale so small levels stay visible
    ylim(axA, [-0.03, max(0.08, aMax*1.15)]); axis(axA, 'off');
    text(axA, -0.05*C.winLen, mean(ylim(axA)), 'activation', 'FontSize', FS, 'FontName', FN, 'HorizontalAlignment', 'right');

    % ---- row 3: Ia ----
    axS = axes('Position', [traceL, yBlock, traceW, hIa]); hold(axS, 'on');
    plot(axS, itw, fN, 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', color_ifr, 'MarkerEdgeColor', 'none');
    plot(axS, ex, eN, 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', color_emp, 'MarkerEdgeColor', 'none');
    plot(axS, mtw, mN, '-', 'Color', color_r, 'LineWidth', 1.6);
    xlim(axS, [0 C.winLen]);
    yl = [0, max([mN(:); eN(:); fN(:)])*1.06]; ylim(axS, yl); axis(axS, 'off');
    text(axS, -0.05*C.winLen, mean(yl), 'Ia signal', 'FontSize', FS, 'FontName', FN, 'HorizontalAlignment', 'right');

    % ---- annotation ----
    annotation(fig, 'textbox', [traceL + traceW + 0.02, yBlock, 0.40, hIa + hAct + hMtu + 2*gap], ...
        'String', {C.study, C.drive, C.proto, sprintf('r = %.2f', rval)}, ...
        'FontSize', FS, 'FontName', FN, 'EdgeColor', 'none', ...
        'VerticalAlignment', 'middle', 'Interpreter', 'tex');
end

exportgraphics(fig, fullfile(outDir, 'FigS1.png'), 'Resolution', 300);
print(fig, fullfile(outDir, 'FigS1.pdf'), '-dpdf', '-vector', '-bestfit');
fprintf('saved to %s\n', outDir);
