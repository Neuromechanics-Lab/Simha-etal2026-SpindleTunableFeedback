function [refData, sineStart, cdl] = referenceAlphaSim(t, sarcE_ActToPcaGridded, sarcC_ActToPcaGridded, simConfig)
% REFERENCEALPHASIM Run reference simulation with user-configurable parameters
%
% This function runs the "reference" or "baseline" simulation where gamma
% static matches alpha (efference copy). The resulting Ia firing provides
% the reference that feedback will be compared against.
%
% Inputs:
%   t                    - Time vector
%   sarcE_ActToPcaGridded - Gridded interpolant for extrafusal activation to pCa
%   sarcC_ActToPcaGridded - Gridded interpolant for chain fiber activation to pCa
%   simConfig            - (Optional) Configuration structure containing:
%                          .extrafusal - Extrafusal configuration struct
%                          .cycle_period, .act_freq
%                          If not provided, uses default values for backward compatibility
%
% Outputs:
%   refData   - Structure containing all simulation results
%   sineStart - Index where sinusoidal motion begins
%   cdl       - Commanded length profile
% Updated February 2026 - accepts user configuration

tic

n_steps = length(t);
time_step = t(2) - t(1);

%% Get parameters from config or use defaults (backward compatibility)
if nargin >= 4 && ~isempty(simConfig) && isfield(simConfig, 'extrafusal')
    % Use user-provided configuration
    extrafusal = simConfig.extrafusal;

    sarcE_ref = struct();
    sarcE_ref.hs_length = extrafusal.hs_length;
    sarcE_ref.power_stroke = 2.5;
    sarcE_ref.compliance_factor = 0.5;
    sarcE_ref.isTendon = extrafusal.isTendon;
    sarcE_ref.tendon_stiffness = extrafusal.tendon_stiffness;
    sarcE_ref.passive_force_mode = extrafusal.passive_force_mode;
    sarcE_ref.hsl_slack = extrafusal.hsl_slack;
    sarcE_ref.k_passive = extrafusal.k_passive;
    sarcE_ref.passive_sigma = extrafusal.passive_sigma;
    sarcE_ref.passive_L = extrafusal.passive_L;
    sarcE_ref.initial_act = extrafusal.initial_act;
    sarcE_ref.activating_act = extrafusal.activating_act;
    sarcE_ref.act_amplitude = (extrafusal.activating_act - extrafusal.initial_act) / 100;
    sarcE_ref.act_freq = extrafusal.act_freq;
    sarcE_ref.act_phaseShift_s = (extrafusal.act_phaseShift_pct / 100) * simConfig.cycle_period;
    sarcE_ref.perturb = 0;

    % MTU parameters
    ampList = extrafusal.mtu_amplitude_pct;
    MTUfreq = extrafusal.mtu_freq;
else
    % Use defaults for backward compatibility
    sarcE_ref = getDefaultSarcE();
    ampList = 2;
    MTUfreq = 1.5;
end

sineStart = 1500;
act_freq = sarcE_ref.act_freq;

%% Generate commanded length profile (cdl)
cdl = zeros(1, n_steps);
cdl(1:sineStart) = sarcE_ref.hs_length;

% Sine portion - vectorized
sine_indices = sineStart+1:n_steps;
if ~isempty(sine_indices)
    sine_times = t(sine_indices) - t(sineStart);
    cdl(sine_indices) = sarcE_ref.hs_length + ((ampList/100) * sarcE_ref.hs_length) * sin(2*pi*MTUfreq*sine_times);
end

if sarcE_ref.isTendon == 0
    cdl = 0.8 * cdl;
end

% Delta calculation
delta_cdlE = [0, diff(cdl)];

% Preallocate tendon stiffness vector
sarcE_ref.tendon_stiffness_vec = repmat(sarcE_ref.tendon_stiffness, size(t));

%% Generate activation profile for alpha
sarcE_ref.act = zeros(n_steps, 1);
sarcE_ref.act(11:sineStart) = sarcE_ref.initial_act / 100;

% Active portion - sinusoidal
if sineStart < n_steps
    active_indices = sineStart+1:n_steps;
    sarcE_temp_t_act = (t(active_indices) - t(sineStart)) + sarcE_ref.act_phaseShift_s;
    sarcE_ref.act(active_indices) = (sarcE_ref.initial_act/100) + (sarcE_ref.act_amplitude * sin(2 * pi * sarcE_ref.act_freq * sarcE_temp_t_act));
end

% Clamp activation between 0 and 1
sarcE_ref.act = max(0, min(1, sarcE_ref.act));
sarcE_ref.act(1:10) = 0;

%% Set up intrafusal parameters using user configuration
sarcB_ref = getDefaultSarcB();
sarcC_ref = getDefaultSarcC();

% Start the intrafusal fibres at the extrafusal length -- see the note in
% initializeFeedbackSimulation.m (getDefaultSarcB/C inherit the DEFAULT
% extrafusal length, not the one configured for this simulation).
sarcB_ref.hs_length = sarcE_ref.hs_length;  sarcB_ref.cmd_length = sarcE_ref.hs_length;
sarcC_ref.hs_length = sarcE_ref.hs_length;  sarcC_ref.cmd_length = sarcE_ref.hs_length;

% Convert extrafusal activation to pCa
sarcE_ref.pCa = sarcE_ActToPcaGridded(sarcE_ref.act);

% Apply user configuration for gamma static (chain fiber)
sarcC_ref.initial_pCa = simConfig.sarcC_initial_pCa;
sarcC_ref.activating_pCa = simConfig.sarcC_activating_pCa;
sarcC_ref.act_phaseShift_s = (simConfig.sarcC_phaseShift_pct / 100) * simConfig.cycle_period;
sarcC_ref.act_phaseShift_pct = simConfig.sarcC_phaseShift_pct;

% Apply user configuration for gamma dynamic (bag fiber)
sarcB_ref.initial_pCa = simConfig.sarcB_initial_pCa;
sarcB_ref.activating_pCa = simConfig.sarcB_activating_pCa;

% Generate intrafusal activation waveforms using user config
[sarcC_ref, sarcB_ref] = getIntrafusal_pCa_IdealSine(t, sineStart, simConfig.act_freq, ...
    sarcC_ref, sarcB_ref, simConfig.gDynOnPct, simConfig.gDynOffPct, ...
    simConfig.sarcC_pCaToActGridded, simConfig.sarcC_ActToPcaGridded, simConfig.cycle_period);

%% Run extrafusal simulation
[hsE_ref, mtData_ref] = musTenDriver20250627(t, delta_cdlE(1,:), sarcE_ref);

%% Run intrafusal and spindle simulation
[r_t_ref, ~, ~, r_ref, rs_ref, rd_ref, hsB_ref, dataB_ref, hsC_ref, dataC_ref] = ...
    runSpindleSimForGammaFwdSim(t, sarcC_ref, sarcB_ref, mtData_ref);

%% Package reference data
refData = struct();
refData.hsE = hsE_ref;
refData.mtData = mtData_ref;
refData.hsB = hsB_ref;
refData.dataB = dataB_ref;
refData.hsC = hsC_ref;
refData.dataC = dataC_ref;
refData.sarcE = sarcE_ref;
refData.sarcB = sarcB_ref;
refData.sarcC = sarcC_ref;
refData.r_t = r_t_ref;
refData.r = r_ref;
refData.rs = rs_ref;
refData.rd = rd_ref;

fprintf('reference signal computation ')
toc
end
