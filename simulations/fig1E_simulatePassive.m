% FIG1E_SIMULATEPASSIVE  Passive trace for Figure 1E (dashed line, open circles).
%
% The same idealized muscle-tendon stretch as the Figure 1E fit (read from the
% optimization results) with every drive off: alpha, gamma static and gamma
% dynamic all zero.
%
% Input    data/simulations/HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat
% Output   data/regenerated/GammaDriveFwdSim_IdealSinePassive_<today>.mat
% Runtime  under 1 min (see README)
% Next     figures/plotFig1E.m

clear
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Muscle geometry is taken from the Figure 1E optimization run.
optName = 'HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat';
date = str2double(datestr(now, 'yyyymmdd'));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

optFile = fullfile(paths.simulations, optName);
O = load(optFile, 'extrafusal_config', 'pCatoAct', 'cycle_period');

ec = O.extrafusal_config;      % same MTU amplitude / frequency / hs_length as the fit
ec.initial_act = 0;            % alpha OFF
ec.activating_act = 0;
pCatoAct = O.pCatoAct;
cycle_period = O.cycle_period;

time_step = config.time_step;
t = 0:time_step:config.t_end;

fprintf('Passive ideal-sine sim: hs_length %g nm, MTU %.2f%% at %.2f Hz, all drives off\n', ...
    ec.hs_length, ec.mtu_amplitude_pct, ec.mtu_freq);

sarcC_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormC);
sarcC_ActToPcaGridded = createFineGrid(pCatoAct.fracBoundNormC, pCatoAct.pCaList);
sarcB_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormB);
sarcE_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormE);

[sineStart, MTUfreq, act_freq, hsE, mtData, sarcE] = getExtrafusalConfigurable(t, pCatoAct, ec);

sarcB = getDefaultSarcB(); sarcC = getDefaultSarcC();
sarcB.initial_pCa = 9; sarcB.activating_pCa = 9;     % gamma dynamic OFF
sarcC.initial_pCa = 9; sarcC.activating_pCa = 9;     % gamma static OFF
sarcC.act_phaseShift_s = 0;
[sarcC, sarcB] = getIntrafusal_pCa_IdealSine(t, sineStart, act_freq, sarcC, sarcB, ...
    0, 0, sarcC_pCaToActGridded, sarcC_ActToPcaGridded, cycle_period);

[r_t, hsL, mL, r, rs, rd, hsB, dataB, hsC, dataC] = runSpindleSimForGammaFwdSim(t, sarcC, sarcB, mtData);
[t_firing, r_IFR] = integrateAndFire_v2(r_t, r, 1);

sarcE.actToPlot = sarcE_pCaToActGridded(sarcE.pCa);
sarcC.actToPlot = sarcC_pCaToActGridded(sarcC.pCa);
sarcB.actToPlot = sarcB_pCaToActGridded(sarcB.pCa);

results = struct();
results.t = t; results.sineStart = sineStart; results.MTUfreq = MTUfreq;
results.act_freq = act_freq; results.cycle_period = cycle_period;
results.config.extrafusal = ec;
results.config.note = 'Fig 1 panel E passive: alpha, gamma static and gamma dynamic all zero';
results.fiberResults = struct('sarcE', sarcE, 'sarcB', sarcB, 'sarcC', sarcC, ...
    'hsE', hsE, 'hsB', hsB, 'hsC', hsC, 'mtData', mtData, 'dataB', dataB, 'dataC', dataC);
results.spindleResults = struct('r_t', r_t, 'hsL', hsL, 'mL', mL, 'r', r, ...
    'rs', rs, 'rd', rd, 't_firing', t_firing, 'r_IFR', r_IFR);
results.date = date; results.simNo = 1; results.git_hash = git_hash;
results.ActCurve = sprintf('ActCurveSim%d%d', config.ActCurveSimNo, config.ActCurveDate);

outDir = paths.regenerated;
outFile = fullfile(outDir, sprintf('GammaDriveFwdSim_IdealSinePassive_%d.mat', date));
save(outFile, 'results', '-v7.3');
fprintf('Saved: %s\n', outFile);
