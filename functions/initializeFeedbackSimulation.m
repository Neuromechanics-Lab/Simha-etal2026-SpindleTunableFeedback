function [refData, sineStart, cdl] = initializeFeedbackSimulation(t, simConfig)
% INITIALIZEFEEDBACKSIMULATION Initialize simulation for direct Ia feedback mode
%
% This function sets up initial conditions for feedbackDrivenAlphaSim when
% running in "direct Ia" mode (useReference=false). It uses the user-specified
% gamma static/dynamic parameters and sets reference Ia to zero, so all Ia
% firing directly drives alpha feedback.
%
% Uses the same user-configurable parameters as referenceAlphaSim.
%
% Inputs:
%   t         - Time vector
%   simConfig - Configuration structure (same as referenceAlphaSim)
%
% Outputs:
%   refData   - Structure with sarcomere parameters and initial states
%               (r, rs, rd will be zeros - no reference Ia)
%   sineStart - Index where sinusoidal motion begins
%   cdl       - Commanded length profile

tic

n_steps = length(t);
time_step = t(2) - t(1);
extrafusal = simConfig.extrafusal;

%% Set up extrafusal parameters (sarcE)
sarcE = struct();
sarcE.hs_length = extrafusal.hs_length;
sarcE.power_stroke = 2.5;
sarcE.compliance_factor = 0.5;
sarcE.isTendon = extrafusal.isTendon;
sarcE.tendon_stiffness = extrafusal.tendon_stiffness;
sarcE.passive_force_mode = extrafusal.passive_force_mode;
sarcE.hsl_slack = extrafusal.hsl_slack;
sarcE.k_passive = extrafusal.k_passive;
sarcE.passive_sigma = extrafusal.passive_sigma;
sarcE.passive_L = extrafusal.passive_L;
sarcE.initial_act = extrafusal.initial_act;
sarcE.activating_act = extrafusal.activating_act;
sarcE.act_amplitude = (extrafusal.activating_act - extrafusal.initial_act) / 100;
sarcE.act_freq = extrafusal.act_freq;
sarcE.act_phaseShift_s = (extrafusal.act_phaseShift_pct / 100) * simConfig.cycle_period;
sarcE.perturb = 0;

% MTU parameters
ampList = extrafusal.mtu_amplitude_pct;
MTUfreq = extrafusal.mtu_freq;

%% Define sineStart and generate cdl
sineStart = 1500;

cdl = zeros(1, n_steps);
cdl(1:sineStart) = sarcE.hs_length;

sine_indices = sineStart+1:n_steps;
if ~isempty(sine_indices)
    sine_times = t(sine_indices) - t(sineStart);
    cdl(sine_indices) = sarcE.hs_length + ((ampList/100) * sarcE.hs_length) * sin(2*pi*MTUfreq*sine_times);
end

if sarcE.isTendon == 0
    cdl = 0.8 * cdl;
end

delta_cdlE = [0, diff(cdl)];
sarcE.tendon_stiffness_vec = repmat(sarcE.tendon_stiffness, size(t));

%% Generate activation profile for alpha
sarcE.act = zeros(n_steps, 1);
sarcE.act(11:sineStart) = sarcE.initial_act / 100;

if sineStart < n_steps
    active_indices = sineStart+1:n_steps;
    sarcE_temp_t_act = (t(active_indices) - t(sineStart)) + sarcE.act_phaseShift_s;
    sarcE.act(active_indices) = (sarcE.initial_act/100) + (sarcE.act_amplitude * sin(2 * pi * sarcE.act_freq * sarcE_temp_t_act));
end

sarcE.act = max(0, min(1, sarcE.act));
sarcE.act(1:10) = 0;
sarcE.pCa = simConfig.sarcE_ActToPcaGridded(sarcE.act);

%% Set up intrafusal parameters from user config
sarcB = getDefaultSarcB();
sarcC = getDefaultSarcC();

% Start the intrafusal fibres at the extrafusal length. getDefaultSarcB/C
% inherit the DEFAULT extrafusal length (1250 nm) at construction time, not the
% length configured for this simulation, so without this the spindle would run
% shorter than the muscle it sits in for the whole simulation. Same correction
% as functions/syncIntrafusalStartLength.m, applied here because the closed-loop
% feedback functions build their own halfSarcWithCoop objects from these structs
% (sarcB = refData.sarcB) instead of going through the runSpindleSim* wrappers.
sarcB.hs_length = sarcE.hs_length;  sarcB.cmd_length = sarcE.hs_length;
sarcC.hs_length = sarcE.hs_length;  sarcC.cmd_length = sarcE.hs_length;

% Apply user configuration for gamma static
sarcC.initial_pCa = simConfig.sarcC_initial_pCa;
sarcC.activating_pCa = simConfig.sarcC_activating_pCa;
sarcC.act_phaseShift_s = (simConfig.sarcC_phaseShift_pct / 100) * simConfig.cycle_period;
sarcC.act_phaseShift_pct = simConfig.sarcC_phaseShift_pct;

% Apply user configuration for gamma dynamic
sarcB.initial_pCa = simConfig.sarcB_initial_pCa;
sarcB.activating_pCa = simConfig.sarcB_activating_pCa;

% Generate intrafusal activation waveforms using user config
[sarcC, sarcB] = getIntrafusal_pCa_IdealSine(t, sineStart, simConfig.act_freq, sarcC, sarcB, ...
    simConfig.gDynOnPct, simConfig.gDynOffPct, simConfig.sarcC_pCaToActGridded, ...
    simConfig.sarcC_ActToPcaGridded, simConfig.cycle_period);

%% Run minimal forward sim to get initial half-sarcomere states
% We need mtData, dataB, dataC for initial conditions in feedbackDrivenAlphaSim
[hsE, mtData] = musTenDriver20250627(t, delta_cdlE(1,:), sarcE);
[r_t, ~, ~, ~, ~, ~, hsB, dataB, hsC, dataC] = runSpindleSimForGammaFwdSim(t, sarcC, sarcB, mtData);

%% Package refData - but with ZERO reference Ia
% feedbackDrivenAlphaSim will use these for initial conditions
% but r_reference will be set to zeros since useReference=false
refData = struct();
refData.hsE = hsE;
refData.mtData = mtData;
refData.hsB = hsB;
refData.dataB = dataB;
refData.hsC = hsC;
refData.dataC = dataC;
refData.sarcE = sarcE;
refData.sarcB = sarcB;
refData.sarcC = sarcC;
refData.r_t = r_t;
refData.r = zeros(n_steps, 1);   % No reference Ia - will cause r_reference = 0
refData.rs = zeros(n_steps, 1);
refData.rd = zeros(n_steps, 1);

fprintf('Model parameters generated (no reference Ia) ')
toc
end
