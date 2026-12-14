% FIG1D_OPTIMIZEGAMMADRIVE  Infer gamma drive from cat locomotion recordings (Figure 1D).
%
% Finds the gamma static and gamma dynamic drive that make the model's Ia
% receptor potential best match the tibialis anterior Ia firing recorded by
% Taylor et al. (2006), given the recorded ankle angle and EMG (alpha).
%
% Both drives are periodic B-splines over one gait cycle: gamma static has 5
% control points plus a phase shift, gamma dynamic has nCP_gDyn control points
% plus a phase. Control points are in pCa (4.5-9). The cost is the
% mean-normalized RMSE between the baseline-subtracted receptor potential and
% the recorded Ia firing (objFuncWithFixedPhase_Bspline_5cp_gDynBspline_rPotential).
%
% Optimization, in three stages:
%   1. Coarse grid over the gamma dynamic phase; at each node, patternsearch
%      on the remaining variables. The grid spans one control-point interval:
%      a shift by a full interval is a cyclic permutation of the control
%      points, which patternsearch can already reach.
%   2. Finer grid around the best coarse node.
%   3. At the best phase, patternsearch from the grid's best point plus
%      nPolish-1 random starts. Solutions are saved best-first.
%
% Inputs   data/empirical/TaylorTAActivePassive/*.csv, data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/HybridOptResultsSim1_Bspline_5cp_gDynBspline5_grid_rPotential_<today>.mat
% Runtime  about 4 h with a parallel pool (Parallel Computing Toolbox)
% Next     fig1D_simulateOptimum.m
%
% The random starts in stage 3 are not seeded, so a re-run gives solutions
% close to, but not bit-identical with, the published ones (best cost 0.001152).

clear
close all

%% Shared configuration
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();
time_step = config.time_step;

%% Settings (manuscript values)
nCP_gDyn    = 5;      % gamma-dynamic control points. 5 = same freedom as gamma
                      % static; ~8+ lets the spline represent a narrow burst.
smoothWin   = 0;      % 0 = pure normalized shape cost on r (r is already smooth)
nCoarse     = 8;      % coarse gamma-dynamic phase grid (1-D, nCoarse nodes)
nRefine     = 8;      % refine grid (1-D, nRefine nodes around the best)
nPolish     = 16;     % starts in stage 3 (1 from the grid, the rest random)
trimHorizon = true;   % truncate the sim past the cost window for speed

%% Load data
pCatoAct = load(fullfile(paths.model, ...
    sprintf('ActCurveSim%d%d.mat', config.ActCurveSimNo, config.ActCurveDate)));

simNo = 1;
date = str2double(datestr(now, 'yyyymmdd'));
t_full = 0:time_step:config.t_end;

[testDataSpindle, testDataMTU] = getTaylorDataWithEMGActivation(t_full, pCatoAct);
useTaylorData = true;

sarcB_base = getDefaultSarcB();
sarcC_base = getDefaultSarcC();
sarcC_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormC);
sarcC_ActToPcaGridded = createFineGrid(pCatoAct.fracBoundNormC, pCatoAct.pCaList);
sarcB_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormB);
sarcB_ActToPcaGridded = createFineGrid(pCatoAct.fracBoundNormB, pCatoAct.pCaList);

cycle_period = 1 / testDataMTU.MTUfreq;
max_phase_shift = cycle_period / 2;

%% Trim the optimization horizon (lossless: cost only uses up to ~phase 1.5)
if trimHorizon
    t_opt_end = testDataMTU.sineStart*time_step + 2.7*cycle_period;
    n_opt = min(numel(t_full), round(t_opt_end/time_step) + 1);
    t_opt = t_full(1:n_opt);
    testDataMTU_opt = testDataMTU;
    mt = testDataMTU.mtData; fns = fieldnames(mt);
    for k = 1:numel(fns)
        v = mt.(fns{k});
        if isnumeric(v) && numel(v) == numel(t_full)
            mt.(fns{k}) = v(1:n_opt);
        end
    end
    testDataMTU_opt.mtData = mt;
    fprintf('Trimmed optimization horizon: t_end %.3f -> %.3f s (%d -> %d steps)\n', ...
        t_full(end), t_opt(end), numel(t_full), numel(t_opt));
else
    t_opt = t_full;
    testDataMTU_opt = testDataMTU;
end
t = t_full;   % full-length vector saved for downstream scripts

%% Bounds (inner: nCP_gDyn + 6 variables)
nInner = nCP_gDyn + 6;
scaleVec_inner = [ones(1, nCP_gDyn + 5), 10];
lb_inner = [repmat(config.pCa_min, 1, nCP_gDyn + 5), -max_phase_shift];
ub_inner = [repmat(config.pCa_max, 1, nCP_gDyn + 5),  max_phase_shift];
lb_inner_scaled = lb_inner .* scaleVec_inner;
ub_inner_scaled = ub_inner .* scaleVec_inner;
x0_inner_scaled = (lb_inner_scaled + ub_inner_scaled) / 2;
fprintf('nCP_gDyn = %d -> %d inner variables, %d free parameters total\n', ...
    nCP_gDyn, nInner, nInner + 1);

%% Inner patternsearch options
options_inner = optimoptions('patternsearch', ...
    'Display', 'off', 'MaxFunctionEvaluations', 400, 'MaxIterations', 200, ...
    'MeshTolerance', 1e-4, 'StepTolerance', 1e-8, 'UseParallel', false, ...
    'UseCompletePoll', true, 'Cache', 'off', 'AccelerateMesh', false, ...
    'PollMethod', 'GPSPositiveBasis2N');

makeObj = @(gPhase) @(xs) objFuncWithFixedPhase_Bspline_5cp_gDynBspline_rPotential(xs, scaleVec_inner, ...
    gPhase, sarcC_base, sarcB_base, testDataSpindle, testDataMTU_opt, t_opt, ...
    sarcC_pCaToActGridded, sarcC_ActToPcaGridded, sarcB_pCaToActGridded, sarcB_ActToPcaGridded, ...
    nCP_gDyn, smoothWin);

%% ===== Phase 1: coarse 1-D gamma-dynamic phase grid (parallel) =====
% Phase spans one control-point interval; the endpoint is redundant (cyclic
% permutation), so nodes cover [0, phaseHi) exclusive of phaseHi.
phaseHi = cycle_period / nCP_gDyn;
edgesC = linspace(0, phaseHi, nCoarse + 1);
phasesC = edgesC(1:end-1);
fprintf('\n===== PHASE 1: coarse %d-node gamma-dynamic phase grid (parallel) =====\n', nCoarse);
nC = numel(phasesC);
costC = zeros(nC, 1); innerC = zeros(nC, nInner);
tic;
parfor k = 1:nC
    obj = makeObj(phasesC(k));
    [xo, fo] = patternsearch(obj, x0_inner_scaled, [],[],[],[], lb_inner_scaled, ub_inner_scaled, [], options_inner);
    costC(k) = fo; innerC(k,:) = xo ./ scaleVec_inner;
end
time_coarse = toc;
[fC, kC] = min(costC);
bestPhase = phasesC(kC);
fprintf('Coarse best: phase = %.4f s (%.1f%% of interval) cost = %.6f (%.0fs, %d nodes)\n', ...
    bestPhase, 100*bestPhase/phaseHi, fC, time_coarse, nC);

%% ===== Phase 2: refine grid around the coarse best (parallel) =====
fprintf('\n===== PHASE 2: refine %d-node grid around best (parallel) =====\n', nRefine);
dP = phasesC(2) - phasesC(1);
phasesR = linspace(bestPhase - dP, bestPhase + dP, nRefine);
phasesR = mod(phasesR, phaseHi);          % phase is periodic over the interval
nR = numel(phasesR);
costR = zeros(nR, 1); innerR = zeros(nR, nInner);
tic;
parfor k = 1:nR
    obj = makeObj(phasesR(k));
    [xo, fo] = patternsearch(obj, x0_inner_scaled, [],[],[],[], lb_inner_scaled, ub_inner_scaled, [], options_inner);
    costR(k) = fo; innerR(k,:) = xo ./ scaleVec_inner;
end
time_refine = toc;
[fR, kR] = min(costR);
if fR < fC
    bestPhase = phasesR(kR); bestInner = innerR(kR,:); fval_grid = fR;
else
    bestInner = innerC(kC,:); fval_grid = fC;
end
fprintf('Refine best: phase = %.4f s cost = %.6f (%.0fs, %d nodes)\n', bestPhase, fval_grid, time_refine, nR);

gDynPhase_fixed = bestPhase;
fval_phase1 = fval_grid;

%% ===== Phase 3: multi-start inner polish at the best phase (parallel) =====
fprintf('\n===== PHASE 3: %d-start inner polish at best phase (parallel) =====\n', nPolish);
options_phase2 = optimoptions('patternsearch', ...
    'Display', 'off', 'MaxFunctionEvaluations', 1000, 'MaxIterations', 300, ...
    'MeshTolerance', 1e-5, 'StepTolerance', 1e-9, 'UseParallel', false, ...
    'UseCompletePoll', true, 'Cache', 'off', 'AccelerateMesh', false, ...
    'PollMethod', 'GPSPositiveBasis2N');

x0_phase2_collection = zeros(nPolish, nInner);
x0_phase2_collection(1,:) = bestInner .* scaleVec_inner;     % start from grid best
for i = 2:nPolish
    x0_phase2_collection(i,:) = lb_inner_scaled + (ub_inner_scaled - lb_inner_scaled) .* rand(1, nInner);
end

X_opt_phase2 = zeros(nPolish, nInner); F_phase2 = zeros(1, nPolish);
EF_phase2 = zeros(1, nPolish); O_phase2 = cell(1, nPolish);
tic;
parfor i = 1:nPolish
    obj = makeObj(gDynPhase_fixed);
    [xo, fo, ef, out] = patternsearch(obj, x0_phase2_collection(i,:), [],[],[],[], ...
        lb_inner_scaled, ub_inner_scaled, [], options_phase2);
    X_opt_phase2(i,:) = xo ./ scaleVec_inner; F_phase2(i) = fo; EF_phase2(i) = ef; O_phase2{i} = out;
end
time_phase2 = toc;

[best_fval, best_idx] = min(F_phase2);
best_inner = X_opt_phase2(best_idx, :);

fprintf('\n===== FINAL OPTIMAL PARAMETERS (gDyn B-spline, receptor-potential cost) =====\n');
fprintf('  gDyn control points (pCa) = [%s]\n', sprintf('%.4f ', best_inner(1:nCP_gDyn)));
fprintf('  gDyn phase = %.4f s (%.1f%% of cycle)\n', gDynPhase_fixed, 100*gDynPhase_fixed/cycle_period);
fprintf('  gStat control points (pCa) = [%s]\n', sprintf('%.4f ', best_inner(nCP_gDyn+1:nCP_gDyn+5)));
fprintf('  sarcC.act_phaseShift_s = %.4f s\n', best_inner(nCP_gDyn+6));
fprintf('  Final cost = %.6f\n', best_fval);
fprintf('  Times: coarse %.0fs, refine %.0fs, polish %.0fs\n', time_coarse, time_refine, time_phase2);

%% Order polish solutions best-first and save
[F, order] = sort(F_phase2);
X_opt = X_opt_phase2(order, :);
EF = EF_phase2(order); O = O_phase2(order);
x0_collection = x0_phase2_collection(order, :) ./ scaleVec_inner;
numGuesses = nPolish;

config = rmfield(config, 'paths');   % do not save local folder paths
outFile = fullfile(paths.regenerated, ...
    sprintf('HybridOptResultsSim%d_Bspline_5cp_gDynBspline%d_grid_rPotential_%d.mat', simNo, nCP_gDyn, date));
save(outFile, ...
    'X_opt', 'F', 'EF', 'O', 'x0_collection', ...
    'best_fval', 'best_idx', 'best_inner', 'fval_phase1', ...
    'X_opt_phase2', 'F_phase2', 'EF_phase2', 'O_phase2', ...
    'gDynPhase_fixed', 'phaseHi', 'phasesC', 'costC', 'innerC', 'phasesR', 'costR', 'innerR', ...
    'x0_phase2_collection', 'options_inner', 'options_phase2', ...
    'lb_inner', 'ub_inner', 'scaleVec_inner', 'nCP_gDyn', 'nInner', ...
    'nCoarse', 'nRefine', 'nPolish', 'trimHorizon', ...
    'testDataSpindle', 'testDataMTU', 'sarcB_base', 'sarcC_base', ...
    'sarcC_pCaToActGridded', 'sarcC_ActToPcaGridded', ...
    'sarcB_pCaToActGridded', 'sarcB_ActToPcaGridded', ...
    't', 't_opt', 'time_step', 'pCatoAct', 'config', 'simNo', 'date', 'useTaylorData', ...
    'time_coarse', 'time_refine', 'time_phase2', 'smoothWin', 'git_hash');

fprintf('\nSaved: %s\n', outFile);
