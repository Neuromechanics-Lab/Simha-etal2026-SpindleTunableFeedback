% FIG1E_OPTIMIZEGAMMADRIVE  Infer gamma drive for an idealized sinusoidal stretch (Figure 1E).
%
% As fig1D_optimizeGammaDrive.m, but the muscle-tendon length and alpha are
% idealized: a 1.5 Hz, 1% L0 sinusoid at a 1280 nm half-sarcomere length, with
% alpha antiphase, swinging 5-65% of maximal activation. The model's Ia receptor potential is
% fitted to the same recorded Ia firing (Taylor et al. 2006).
%
% Gamma static is a sinusoid at the stretch frequency (initial and activating
% pCa, phase shift); gamma dynamic is a rectangular pulse (ON % and OFF % of
% the cycle, activating pCa). Six variables:
%   1 sarcB.activating_pCa | 2 gDynOnPct | 3 gDynOffPct |
%   4 sarcC.initial_pCa | 5 sarcC.activating_pCa | 6 sarcC.act_phaseShift_s
% Cost: mean-normalized RMSE between baseline-subtracted receptor potential
% and recorded Ia firing (objFuncWithFixedTiming_IdealSine_rPotential).
%
% Optimization, in three stages:
%   1. Coarse nCoarse x nCoarse grid over the gamma dynamic ON/OFF timing; at
%      each node, patternsearch on the four remaining variables.
%   2. Finer grid around the best node.
%   3. At the best timing, patternsearch from the grid's best point plus
%      nPolish-1 random starts. Solutions are saved best-first.
%
% Inputs   data/empirical/TaylorTAActivePassive/*.csv, data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/HybridOptResultsSim1_IdealSine_grid_rPotential_<today>.mat
% Runtime  about 2.6 h with a parallel pool (Parallel Computing Toolbox)
% Next     fig1E_simulateOptimum.m, fig1E_simulatePassive.m
%
% The random starts in stage 3 are not seeded, so a re-run gives solutions
% close to, but not bit-identical with, the published ones. The manuscript
% uses solution 7 of the deposited run (see figures/plotFig1E.m).

clear
close all

addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();
time_step = config.time_step;

%% Settings (manuscript values)
smoothWin   = 0;      % 0 = cost on the unsmoothed receptor potential
nCoarse     = 7;      % coarse timing grid is nCoarse x nCoarse (ON x OFF)
nRefine     = 5;      % refine grid is nRefine x nRefine
nPolish     = 8;      % starts in stage 3 (1 from the grid, 7 random)
timingLo    = 2;      % grid range for ON and OFF, % of cycle
timingHi    = 98;
trimHorizon = true;   % stop each simulation after the cost window, for speed

%% Load data
pCatoAct = load(fullfile(paths.model, ...
    sprintf('ActCurveSim%d%d.mat', config.ActCurveSimNo, config.ActCurveDate)));

simNo = 1;
date = str2double(datestr(now, 'yyyymmdd'));
t_full = 0:time_step:config.t_end;

%% Idealized muscle-tendon length and alpha drive
extrafusal_config = struct();
extrafusal_config.mtu_amplitude_pct = 1;
extrafusal_config.mtu_freq = 1.5;
extrafusal_config.hs_length = 1280;
cycle_period = 1 / extrafusal_config.mtu_freq;
act_freq = extrafusal_config.mtu_freq;
extrafusal_config.initial_act = 35;
extrafusal_config.activating_act = 65;
extrafusal_config.act_freq = act_freq;
extrafusal_config.act_phaseShift_pct = 50;

% Target Ia (Taylor) + ideal-sinusoid extrafusal inputs
[testDataSpindle, ~] = getTaylorDataWithEMGActivation(t_full, pCatoAct);
[sineStart, MTUfreq, ~, hsE, mtData, sarcE] = getExtrafusalConfigurable(t_full, pCatoAct, extrafusal_config);
testDataMTU = struct('sineStart', sineStart, 'MTUfreq', MTUfreq, 'act_freq', act_freq, ...
    'mtData', mtData, 'hsE', hsE, 'sarcE', sarcE);

sarcB_base = getDefaultSarcB();
sarcC_base = getDefaultSarcC();
sarcC_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormC);
sarcC_ActToPcaGridded = createFineGrid(pCatoAct.fracBoundNormC, pCatoAct.pCaList);

max_phase_shift = cycle_period / 2;

%% Horizon trim (lossless) -- local opt copies only; full saved downstream
if trimHorizon
    t_opt_end = testDataMTU.sineStart*time_step + 2.7*cycle_period;
    n_opt = min(numel(t_full), round(t_opt_end/time_step) + 1);
    t_opt = t_full(1:n_opt);
    testDataMTU_opt = testDataMTU;
    mt = testDataMTU.mtData; fns = fieldnames(mt);
    for k = 1:numel(fns)
        v = mt.(fns{k});
        if isnumeric(v) && numel(v) == numel(t_full), mt.(fns{k}) = v(1:n_opt); end
    end
    testDataMTU_opt.mtData = mt;
    fprintf('Trimmed optimization horizon: %.3f -> %.3f s (%d -> %d steps)\n', ...
        t_full(end), t_opt(end), numel(t_full), numel(t_opt));
else
    t_opt = t_full; testDataMTU_opt = testDataMTU;
end
t = t_full;

%% Bounds (6 full; 4 inner)
scaleVec = [1, 1, 1, 1, 1, 10];
lb_full = [config.pCa_min, 0, 0, config.pCa_min, config.pCa_min, -max_phase_shift];
ub_full = [config.pCa_max, 100, 100, config.pCa_max, config.pCa_max, max_phase_shift];

scaleVec_inner = [1, 1, 1, 10];
lb_inner = [config.pCa_min, config.pCa_min, config.pCa_min, -max_phase_shift];
ub_inner = [config.pCa_max, config.pCa_max, config.pCa_max, max_phase_shift];
lb_inner_scaled = lb_inner .* scaleVec_inner;
ub_inner_scaled = ub_inner .* scaleVec_inner;
x0_inner_scaled = (lb_inner_scaled + ub_inner_scaled) / 2;

options_inner = optimoptions('patternsearch', ...
    'Display', 'off', 'MaxFunctionEvaluations', 300, 'MaxIterations', 200, ...
    'MeshTolerance', 1e-4, 'StepTolerance', 1e-8, 'UseParallel', false, ...
    'UseCompletePoll', true, 'Cache', 'off', 'AccelerateMesh', false, ...
    'PollMethod', 'GPSPositiveBasis2N');

makeObj = @(gOn, gOff) @(xs) objFuncWithFixedTiming_IdealSine_rPotential(xs, scaleVec_inner, ...
    gOn, gOff, sarcC_base, sarcB_base, testDataSpindle, testDataMTU_opt, t_opt, ...
    sarcC_pCaToActGridded, sarcC_ActToPcaGridded, cycle_period, smoothWin);

%% Phase 1: coarse timing grid (parallel)
fprintf('\n===== PHASE 1: coarse %dx%d timing grid (parallel) =====\n', nCoarse, nCoarse);
onC = linspace(timingLo, timingHi, nCoarse); offC = linspace(timingLo, timingHi, nCoarse);
[ONc, OFFc] = meshgrid(onC, offC); pairsC = [ONc(:), OFFc(:)]; nC = size(pairsC,1);
costC = zeros(nC,1); innerC = zeros(nC,4);
tic;
parfor k = 1:nC
    obj = makeObj(pairsC(k,1), pairsC(k,2));
    [xo, fo] = patternsearch(obj, x0_inner_scaled, [],[],[],[], lb_inner_scaled, ub_inner_scaled, [], options_inner);
    costC(k) = fo; innerC(k,:) = xo ./ scaleVec_inner;
end
time_coarse = toc;
[fC, kC] = min(costC); bestOn = pairsC(kC,1); bestOff = pairsC(kC,2);
fprintf('Coarse best: On=%.1f Off=%.1f cost=%.6f (%.0fs)\n', bestOn, bestOff, fC, time_coarse);

%% Phase 2: refine grid (parallel)
fprintf('\n===== PHASE 2: refine %dx%d grid (parallel) =====\n', nRefine, nRefine);
dOn = onC(2)-onC(1);
onR = linspace(max(0,bestOn-dOn), min(100,bestOn+dOn), nRefine);
offR = linspace(max(0,bestOff-dOn), min(100,bestOff+dOn), nRefine);
[ONr, OFFr] = meshgrid(onR, offR); pairsR = [ONr(:), OFFr(:)]; nR = size(pairsR,1);
costR = zeros(nR,1); innerR = zeros(nR,4);
tic;
parfor k = 1:nR
    obj = makeObj(pairsR(k,1), pairsR(k,2));
    [xo, fo] = patternsearch(obj, x0_inner_scaled, [],[],[],[], lb_inner_scaled, ub_inner_scaled, [], options_inner);
    costR(k) = fo; innerR(k,:) = xo ./ scaleVec_inner;
end
time_refine = toc;
[fR, kR] = min(costR);
if fR < fC
    bestOn = pairsR(kR,1); bestOff = pairsR(kR,2); bestInner = innerR(kR,:); fval_grid = fR;
else
    bestInner = innerC(kC,:); fval_grid = fC;
end
fprintf('Refine best: On=%.1f Off=%.1f cost=%.6f (%.0fs)\n', bestOn, bestOff, fval_grid, time_refine);

timing_opt = [bestOn, bestOff];
gDynOnPct_fixed = bestOn; gDynOffPct_fixed = bestOff; fval_phase1 = fval_grid;

%% Phase 3: multi-start inner polish at best timing (parallel)
fprintf('\n===== PHASE 3: %d-start inner polish (parallel) =====\n', nPolish);
options_phase2 = optimoptions('patternsearch', ...
    'Display', 'off', 'MaxFunctionEvaluations', 800, 'MaxIterations', 300, ...
    'MeshTolerance', 1e-5, 'StepTolerance', 1e-9, 'UseParallel', false, ...
    'UseCompletePoll', true, 'Cache', 'off', 'AccelerateMesh', false, ...
    'PollMethod', 'GPSPositiveBasis2N');

x0_phase2_collection = zeros(nPolish, 4);
x0_phase2_collection(1,:) = bestInner .* scaleVec_inner;
for i = 2:nPolish
    x0_phase2_collection(i,:) = lb_inner_scaled + (ub_inner_scaled - lb_inner_scaled) .* rand(1,4);
end

X_opt_phase2 = zeros(nPolish, 4); F_phase2 = zeros(1, nPolish);
EF_phase2 = zeros(1, nPolish); O_phase2 = cell(1, nPolish);
tic;
parfor i = 1:nPolish
    obj = makeObj(gDynOnPct_fixed, gDynOffPct_fixed);
    [xo, fo, ef, out] = patternsearch(obj, x0_phase2_collection(i,:), [],[],[],[], ...
        lb_inner_scaled, ub_inner_scaled, [], options_phase2);
    X_opt_phase2(i,:) = xo ./ scaleVec_inner; F_phase2(i) = fo; EF_phase2(i) = ef; O_phase2{i} = out;
end
time_phase2 = toc;

[best_fval, best_idx] = min(F_phase2);
best_inner = X_opt_phase2(best_idx, :);
X_opt_full = [best_inner(1), gDynOnPct_fixed, gDynOffPct_fixed, best_inner(2:4)];

fprintf('\n===== FINAL OPTIMAL PARAMETERS (IdealSine) =====\n');
fprintf('  sarcB.activating_pCa = %.4f\n', X_opt_full(1));
fprintf('  gDynOnPct = %.1f%%   gDynOffPct = %.1f%%\n', X_opt_full(2), X_opt_full(3));
fprintf('  sarcC.initial_pCa = %.4f   sarcC.activating_pCa = %.4f\n', X_opt_full(4), X_opt_full(5));
fprintf('  sarcC.act_phaseShift_s = %.4f s\n', X_opt_full(6));
fprintf('  Final cost = %.6f   (coarse %.0fs, refine %.0fs, polish %.0fs)\n', best_fval, time_coarse, time_refine, time_phase2);

%% Compatibility arrays (6-param)
[~, order] = sort(F_phase2);
X_opt = zeros(nPolish, 6); x0_collection = zeros(nPolish, 6);
x0_inner_unscaled = x0_phase2_collection ./ scaleVec_inner;
for j = 1:nPolish
    i = order(j);
    X_opt(j,:) = [X_opt_phase2(i,1), gDynOnPct_fixed, gDynOffPct_fixed, X_opt_phase2(i,2:4)];
    x0_collection(j,:) = [x0_inner_unscaled(i,1), gDynOnPct_fixed, gDynOffPct_fixed, x0_inner_unscaled(i,2:4)];
end
F = F_phase2(order); EF = EF_phase2(order); O = O_phase2(order);
lb = lb_full; ub = ub_full; options = options_phase2; numGuesses = nPolish; x_phase1 = X_opt_full;

%% Save
config = rmfield(config, 'paths');   % do not save local folder paths
outFile = fullfile(paths.regenerated, sprintf('HybridOptResultsSim%d_IdealSine_grid_rPotential_%d.mat', simNo, date));
save(outFile, ...
    'X_opt', 'F', 'EF', 'O', 'x0_collection', 'options', 'lb', 'ub', 'scaleVec', ...
    'X_opt_full', 'best_fval', 'best_idx', ...
    'timing_opt', 'fval_phase1', 'x_phase1', ...
    'X_opt_phase2', 'F_phase2', 'EF_phase2', 'O_phase2', ...
    'gDynOnPct_fixed', 'gDynOffPct_fixed', ...
    'x0_phase2_collection', 'options_inner', 'options_phase2', ...
    'lb_full', 'ub_full', 'lb_inner', 'ub_inner', 'scaleVec_inner', ...
    'onC', 'offC', 'costC', 'innerC', 'onR', 'offR', 'costR', 'innerR', ...
    'nCoarse', 'nRefine', 'nPolish', 'timingLo', 'timingHi', 'trimHorizon', ...
    'testDataSpindle', 'testDataMTU', 'extrafusal_config', 'cycle_period', ...
    'sarcB_base', 'sarcC_base', 'sarcC_pCaToActGridded', 'sarcC_ActToPcaGridded', ...
    't', 't_opt', 'time_step', 'pCatoAct', 'config', 'simNo', 'date', ...
    'time_coarse', 'time_refine', 'time_phase2', 'smoothWin', 'git_hash');

fprintf('\nSaved: %s\n', outFile);
