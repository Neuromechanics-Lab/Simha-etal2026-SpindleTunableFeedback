% FIGS1_SIMULATE  Forward simulations of published spindle recordings (Figure S1).
%
% Three open-loop simulations, one per published protocol. The model is fixed
% (default fibre properties and the activation curve in getSimulationConfig);
% only the drives differ:
%   muscle-tendon length  sinusoid, mtu_amplitude_pct (% of hs_length) at
%                         mtu_freq, from sample sineStart; length peaks at 25%
%                         of each cycle
%   alpha                 sinusoid, alpha_act = [initial activating] %
%   gamma static          sinusoid, gStat_act = [initial activating] %;
%                         equal values give tonic drive
%   gamma dynamic         gDyn_act = [baseline burst] %, a rectangular burst
%                         from gDynOnPct to gDynOffPct of the cycle; equal
%                         values give tonic drive
%
%   1  Baumann & Hulliger 1991   passive
%   2  Emonet-Denand et al. 1977 tonic gamma static, 50%
%   3  Emonet-Denand et al. 1977 tonic gamma dynamic, 6%
% The drive levels were chosen to match the shape of each recording. The
% first 10 samples carry no drive and give the receptor-potential baseline.
%
% Input    data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/figS1/ (one file per case; names below), each a `results`
%          struct: t, sineStart, MTUfreq, act_freq, cycle_period, config,
%          fiberResults, spindleResults, date, simNo, git_hash
% Runtime  under 1 min (see README)
% Next     figures/plotFigS1.m (set its date to plot a new run)

clear

%% ===================== Conditions (manuscript values) =====================
newDate = str2double(datestr(now, 'yyyymmdd'));   % date stamp for the output filenames (deposited run: 20260817)
sineStart = 1500;        % sample index at which the MTU sinusoid begins (1.5 s)

k = 0;

% --- 1. Baumann & Hulliger 1991: passive (no fusimotor, no alpha) ---------
k = k + 1;
C(k).name       = 'B&H 1991 passive';
C(k).outName    = 'GammaDriveFwdSim1_%d.mat';
C(k).hs_length  = 1280;   C(k).mtu_amplitude_pct = 1.2;  C(k).mtu_freq = 1;
C(k).alpha_act  = [0 0];  C(k).alpha_phase_pct   = 50;
C(k).gStat_act  = [0 0];  C(k).gStat_phase_pct   = 55;
C(k).gDyn_act   = [0 0];  C(k).gDynOnPct = 0;    C(k).gDynOffPct = 0;

% --- 2. Emonet-Denand et al. 1977: tonic gamma static --------------------
k = k + 1;
C(k).name       = 'E-D 1977 tonic gamma static';
C(k).outName    = 'GammaDriveFwdSim2_%d.mat';
C(k).hs_length  = 1280;   C(k).mtu_amplitude_pct = 4;    C(k).mtu_freq = 1.5;
C(k).alpha_act  = [0 0];  C(k).alpha_phase_pct   = 50;
C(k).gStat_act  = [50 50]; C(k).gStat_phase_pct  = 0;    % tonic 50% activation
C(k).gDyn_act   = [0 0];  C(k).gDynOnPct = 0;    C(k).gDynOffPct = 0;

% --- 3. Emonet-Denand et al. 1977: tonic gamma dynamic -------------------
% 6% bag activation: the level that best matches the shape of the recording
% (from a sweep over level).
k = k + 1;
C(k).name       = 'E-D 1977 tonic gamma dynamic';
C(k).outName    = 'GammaDriveFwdSim3_gDyn6pct_%d.mat';
C(k).hs_length  = 1280;   C(k).mtu_amplitude_pct = 4;    C(k).mtu_freq = 1.5;
C(k).alpha_act  = [0 0];  C(k).alpha_phase_pct   = 50;
C(k).gStat_act  = [0 0];  C(k).gStat_phase_pct   = 0;
C(k).gDyn_act   = [6 6];  C(k).gDynOnPct = 0;    C(k).gDynOffPct = 0;   % tonic 6%

%% ========================================================================

addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();
time_step = config.time_step;
t = 0:time_step:config.t_end;

% own subfolder: fig2ABC_simulate.m writes files of the same names on the same day
outDir = fullfile(paths.regenerated, 'figS1');
if ~isfolder(outDir), mkdir(outDir); end

acName = sprintf('ActCurveSim%d%d.mat', config.ActCurveSimNo, config.ActCurveDate);
acFile = fullfile(paths.model, acName);
pCatoAct = load(acFile);
fprintf('Activation curve: %s\n', acFile);

% pCa <-> activation interpolants (fibre-specific: the curves differ)
gC_p2a = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormC);
gC_a2p = createFineGrid(pCatoAct.fracBoundNormC, pCatoAct.pCaList);
gB_p2a = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormB);
gB_a2p = createFineGrid(pCatoAct.fracBoundNormB, pCatoAct.pCaList);
gE_p2a = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormE);

fprintf('\n%-42s %8s %6s %7s %8s %10s\n', 'case', 'hs_len', 'freq', 'ampl%', 'gDyn%', 'burst');
for i = 1:numel(C)
    c = C(i);
    cycle_period = 1 / c.mtu_freq;

    %% Extrafusal: MTU sinusoid + alpha activation
    ec = struct('mtu_amplitude_pct', c.mtu_amplitude_pct, 'mtu_freq', c.mtu_freq, ...
                'hs_length', c.hs_length, 'sineStart', sineStart, ...
                'initial_act', c.alpha_act(1), 'activating_act', c.alpha_act(2), ...
                'act_freq', c.mtu_freq, 'act_phaseShift_pct', c.alpha_phase_pct);
    [sineStartOut, MTUfreq, act_freq, hsE, mtData, sarcE] = getExtrafusalConfigurable(t, pCatoAct, ec);

    %% Intrafusal: gamma static sinusoid (chain) + gamma dynamic burst (bag)
    sarcB = getDefaultSarcB();
    sarcC = getDefaultSarcC();
    sarcC.initial_pCa    = gC_a2p(c.gStat_act(1)/100);
    sarcC.activating_pCa = gC_a2p(c.gStat_act(2)/100);
    sarcC.act_phaseShift_s = (c.gStat_phase_pct/100) * cycle_period;
    sarcB.initial_pCa    = gB_a2p(c.gDyn_act(1)/100);
    sarcB.activating_pCa = gB_a2p(c.gDyn_act(2)/100);
    [sarcC, sarcB] = getIntrafusal_pCa_IdealSine(t, sineStartOut, act_freq, sarcC, sarcB, ...
        c.gDynOnPct, c.gDynOffPct, gC_p2a, gC_a2p, cycle_period);

    %% Spindle
    [r_t, hsL, mL, r, rs, rd, hsB, dataB, hsC, dataC] = runSpindleSimForGammaFwdSim(t, sarcC, sarcB, mtData);
    [t_firing, r_IFR] = integrateAndFire_v2(r_t, r, 1);

    sarcE.actToPlot = gE_p2a(sarcE.pCa);
    sarcC.actToPlot = gC_p2a(sarcC.pCa);
    sarcB.actToPlot = gB_p2a(sarcB.pCa);

    fiberResults = struct('sarcE', sarcE, 'sarcB', sarcB, 'sarcC', sarcC, ...
        'hsE', hsE, 'hsB', hsB, 'hsC', hsC, 'mtData', mtData, ...
        'dataB', dataB, 'dataC', dataC, ...
        'sineStart', sineStartOut, 'MTUfreq', MTUfreq, 'extrafusal_config', ec);
    spindleResults = struct('r_t', r_t, 'hsL', hsL, 'mL', mL, 'r', r, ...
        'rs', rs, 'rd', rd, 't_firing', t_firing, 'r_IFR', r_IFR);

    outFile = fullfile(outDir, sprintf(c.outName, newDate));
    results = struct();
    results.t = t; results.sineStart = sineStartOut; results.MTUfreq = MTUfreq;
    results.act_freq = act_freq; results.cycle_period = cycle_period;
    results.config = struct('extrafusal', ec, ...
        'gDynOnPct', c.gDynOnPct, 'gDynOffPct', c.gDynOffPct, ...
        'sarcB_initial_act', c.gDyn_act(1), 'sarcB_activating_act', c.gDyn_act(2), ...
        'sarcC_initial_act', c.gStat_act(1), 'sarcC_activating_act', c.gStat_act(2), ...
        'sarcC_phaseShift_pct', c.gStat_phase_pct, 'caseName', c.name, ...
        'ActCurve', acName);
    results.fiberResults = fiberResults;
    results.spindleResults = spindleResults;
    results.pCatoAct = pCatoAct;
    results.date = newDate; results.simNo = i; results.git_hash = git_hash;
    save(outFile, 'results', '-v7.3');

    bagAct = 100*max(sarcB.actToPlot);
    if c.gDynOnPct == c.gDynOffPct, burstStr = 'tonic'; else, burstStr = sprintf('%g-%g%%', c.gDynOnPct, c.gDynOffPct); end
    fprintf('%-42s %8g %6.2f %7.2f %8.2f %10s\n', c.name, c.hs_length, c.mtu_freq, ...
        c.mtu_amplitude_pct, bagAct, burstStr);
end
fprintf('\nSaved %d simulations to %s\n', numel(C), outDir);
