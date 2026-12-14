% FIG2ABC_SIMULATE  Gamma static forward simulations for Figure 2 A-C.
%
% Four conditions, run in one execution. The model is fixed; only the drives
% differ:
%   muscle-tendon length  1% L0 sinusoid at 1.5 Hz about a 1280 nm half-sarcomere
%   alpha                 sinusoid, [initial activating] % activation, antiphase
%                         with the stretch
%   gamma static          sinusoid, [initial activating] %, phase 55% of the cycle
%   gamma dynamic         off
%
%   1  no alpha,     constant gamma static          panel A
%   2  active alpha, constant gamma static          panel B
%   3  active alpha, modulated gamma static         panel C
%   4  active alpha, smaller gamma static swing     panel C, light trace
%
% A sinusoid with [initial activating] = [a b] swings between 2a-b and b, so
% [25 55] is a 30% amplitude about 25%. The first 10 samples carry no drive and
% give the receptor-potential baseline.
%
% Input    data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/GammaDriveFwdSim{1..4}_<today>.mat
% Runtime  under 1 min (see README)
% Next     figures/plotFig2.m

clear

%% ===================== Conditions (manuscript values) =====================
newDate = str2double(datestr(now, 'yyyymmdd'));
sineStart = 1500;          % sample index where the MTU sinusoid begins (1.5 s)

common.hs_length         = 1280;
common.mtu_amplitude_pct = 1;
common.mtu_freq          = 1.5;
common.alpha_phase_pct   = 50;    % alpha peak at the MTU length trough
common.gStat_phase_pct   = 55;
common.gDyn_act          = [0 0]; % gamma dynamic off in all four
common.gDynOnPct         = 27;    % (irrelevant while gDyn_act = 0)
common.gDynOffPct        = 88;

k = 0;
k=k+1; C(k).name='no alpha, constant gamma static';       C(k).alpha_act=[0 0];   C(k).gStat_act=[25 25];
k=k+1; C(k).name='active alpha, constant gamma static';   C(k).alpha_act=[35 65]; C(k).gStat_act=[25 25];
k=k+1; C(k).name='active alpha, modulated gamma static';  C(k).alpha_act=[35 65]; C(k).gStat_act=[25 55];
k=k+1; C(k).name='active alpha, smaller gamma-static swing'; C(k).alpha_act=[35 65]; C(k).gStat_act=[25 38.5];
%% ==================================================================

addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();
t = 0:config.time_step:config.t_end;

outDir = paths.regenerated;

acName = sprintf('ActCurveSim%d%d.mat', config.ActCurveSimNo, config.ActCurveDate);
acFile = fullfile(paths.model, acName);
pCatoAct = load(acFile);
fprintf('Activation curve: %s\n', acFile);

gC_p2a = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormC);
gC_a2p = createFineGrid(pCatoAct.fracBoundNormC, pCatoAct.pCaList);
gB_p2a = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormB);
gB_a2p = createFineGrid(pCatoAct.fracBoundNormB, pCatoAct.pCaList);
gE_p2a = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormE);

cycle_period = 1 / common.mtu_freq;
fprintf('\n%-44s %10s %12s %10s\n','condition','alpha %','gStat %','Ia mean');
for i = 1:numel(C)
    c = C(i);

    ec = struct('mtu_amplitude_pct', common.mtu_amplitude_pct, 'mtu_freq', common.mtu_freq, ...
                'hs_length', common.hs_length, 'sineStart', sineStart, ...
                'initial_act', c.alpha_act(1), 'activating_act', c.alpha_act(2), ...
                'act_freq', common.mtu_freq, 'act_phaseShift_pct', common.alpha_phase_pct);
    [sineStartOut, MTUfreq, act_freq, hsE, mtData, sarcE] = getExtrafusalConfigurable(t, pCatoAct, ec);

    sarcB = getDefaultSarcB();  sarcC = getDefaultSarcC();
    sarcC.initial_pCa    = gC_a2p(c.gStat_act(1)/100);
    sarcC.activating_pCa = gC_a2p(c.gStat_act(2)/100);
    sarcC.act_phaseShift_s = (common.gStat_phase_pct/100) * cycle_period;
    sarcB.initial_pCa    = gB_a2p(common.gDyn_act(1)/100);
    sarcB.activating_pCa = gB_a2p(common.gDyn_act(2)/100);
    [sarcC, sarcB] = getIntrafusal_pCa_IdealSine(t, sineStartOut, act_freq, sarcC, sarcB, ...
        common.gDynOnPct, common.gDynOffPct, gC_p2a, gC_a2p, cycle_period);

    [r_t, hsL, mL, r, rs, rd, hsB, dataB, hsC, dataC] = runSpindleSimForGammaFwdSim(t, sarcC, sarcB, mtData);
    [t_firing, r_IFR] = integrateAndFire_v2(r_t, r, 1);

    sarcE.actToPlot = gE_p2a(sarcE.pCa);
    sarcC.actToPlot = gC_p2a(sarcC.pCa);
    sarcB.actToPlot = gB_p2a(sarcB.pCa);

    results = struct();
    results.t = t; results.sineStart = sineStartOut; results.MTUfreq = MTUfreq;
    results.act_freq = act_freq; results.cycle_period = cycle_period;
    results.config = struct('extrafusal', ec, ...
        'gDynOnPct', common.gDynOnPct, 'gDynOffPct', common.gDynOffPct, ...
        'sarcB_initial_act', common.gDyn_act(1), 'sarcB_activating_act', common.gDyn_act(2), ...
        'sarcC_initial_act', c.gStat_act(1), 'sarcC_activating_act', c.gStat_act(2), ...
        'sarcC_phaseShift_pct', common.gStat_phase_pct, 'caseName', c.name, 'ActCurve', acName);
    results.fiberResults = struct('sarcE', sarcE, 'sarcB', sarcB, 'sarcC', sarcC, ...
        'hsE', hsE, 'hsB', hsB, 'hsC', hsC, 'mtData', mtData, 'dataB', dataB, 'dataC', dataC);
    results.spindleResults = struct('r_t', r_t, 'hsL', hsL, 'mL', mL, 'r', r, ...
        'rs', rs, 'rd', rd, 't_firing', t_firing, 'r_IFR', r_IFR);
    results.pCatoAct = pCatoAct;
    results.date = newDate; results.simNo = i; results.git_hash = git_hash;

    save(fullfile(outDir, sprintf('GammaDriveFwdSim%d_%d.mat', i, newDate)), 'results', '-v7.3');
    fprintf('%-44s %4.0f-%-4.0f %5.1f-%-5.1f %10.1f\n', c.name, c.alpha_act, c.gStat_act, mean(r_IFR(isfinite(r_IFR))));  % r_IFR(1) is Inf by construction
end
fprintf('\nSaved %d conditions (date %d) to %s\n', numel(C), newDate, outDir);
