function [sineStart, MTUfreq, act_freq, hsE, mtData, sarcE] = getExtrafusalConfigurable(t, pCatoAct, config)
% Generate extrafusal fiber with configurable MTU length and activation
%
% This function provides full control over MTU and sarcE parameters from
% the calling script, avoiding the need to edit default functions.
%
% Inputs:
%   t - time vector
%   pCatoAct - pCa to activation curve data
%   config - struct with the following fields:
%
%     MTU length parameters:
%       .mtu_amplitude_pct   - MTU length oscillation amplitude (% of hs_length, default 6)
%       .mtu_freq            - MTU length sinusoid frequency (Hz, default 1.5)
%       .sineStart           - index where sinusoidal perturbation starts (default 1500)
%
%     SarcE parameters:
%       .hs_length           - half-sarcomere length (nm, default 1250)
%       .initial_act         - baseline activation (%, default 35)
%       .activating_act      - peak activation (%, default 65)
%       .act_freq            - activation frequency (Hz, default 1)
%       .act_phaseShift_pct  - phase shift as % of gait cycle (default 50)
%                              50% means activation peak occurs at MTU length trough
%                              (typical for locomotion where muscle activates during shortening)
%
% Outputs:
%   sineStart - index where sinusoidal perturbation starts
%   MTUfreq   - MTU length sinusoid frequency (Hz)
%   act_freq  - activation sinusoid frequency (Hz)
%   hsE, mtData, sarcE - muscle model outputs
%
% Example:
%   config = struct();
%   config.mtu_amplitude_pct = 6;      % 6% of hs_length
%   config.mtu_freq = 1.5;             % Hz
%   config.hs_length = 1250;           % nm
%   config.act_phaseShift_pct = 50;    % 50% of gait cycle
%   [sineStart, MTUfreq, act_freq, hsE, mtData, sarcE] = getExtrafusalConfigurable(t, pCatoAct, config);

%% Get default sarcE and apply config overrides
sarcE = getDefaultSarcE();

% Set defaults for config if not provided
if nargin < 3 || isempty(config)
    config = struct();
end

% MTU length parameters (defaults match original getExtrafusal)
mtu_amplitude_pct = getFieldOrDefault(config, 'mtu_amplitude_pct', 6);
MTUfreq = getFieldOrDefault(config, 'mtu_freq', 1.5);
sineStart = getFieldOrDefault(config, 'sineStart', 1500);

% SarcE parameters
if isfield(config, 'hs_length')
    sarcE.hs_length = config.hs_length;
end
if isfield(config, 'initial_act')
    sarcE.initial_act = config.initial_act;
end
if isfield(config, 'activating_act')
    sarcE.activating_act = config.activating_act;
end
if isfield(config, 'act_freq')
    sarcE.act_freq = config.act_freq;
end

% Recompute amplitude based on (potentially) new values
sarcE.act_amplitude = (sarcE.activating_act - sarcE.initial_act) / 100;

% Handle phase shift - convert from % gait cycle to seconds
% Default is 50% (activation peak at MTU length trough)
act_phaseShift_pct = getFieldOrDefault(config, 'act_phaseShift_pct', 50);
cycle_period = 1 / sarcE.act_freq;  % seconds per cycle
sarcE.act_phaseShift_s = (act_phaseShift_pct / 100) * cycle_period;
sarcE.act_phaseShift_pct = act_phaseShift_pct;  % Store for reference

act_freq = sarcE.act_freq;
n_steps = length(t);

%% Generate MTU length waveform
% Preallocate cdl array
cdl = zeros(1, n_steps);
cdl(1:sineStart) = sarcE.hs_length;  % Pre-perturbation: constant length

% Sine portion - vectorized
sine_indices = sineStart+1:n_steps;
if ~isempty(sine_indices)
    sine_times = t(sine_indices) - t(sineStart);
    cdl(sine_indices) = sarcE.hs_length + ((mtu_amplitude_pct/100) * sarcE.hs_length) * sin(2*pi*MTUfreq*sine_times);
end

if sarcE.isTendon == 0
    cdl = 0.8 * cdl;
end

% Delta calculation
delta_cdlE = [0, diff(cdl)];

%% Generate activation waveform
sarcE.act = zeros(n_steps, 1);

% Set initial activation for pre-sine period
sarcE.act(11:sineStart) = sarcE.initial_act/100;

% Active portion - vectorized
if sineStart < n_steps
    active_indices = sineStart+1:n_steps;
    sarcE_temp_t_act = (t(active_indices) - t(sineStart)) + sarcE.act_phaseShift_s;
    sarcE.act(active_indices) = (sarcE.initial_act/100) + (sarcE.act_amplitude * sin(2 * pi * sarcE.act_freq * sarcE_temp_t_act));
end

% Vectorized clamping
sarcE.act = max(0, min(1, sarcE.act));
sarcE.act(1:10) = 0;

%% Compute remaining sarcE fields
sarcE.tendon_stiffness_vec = repmat(sarcE.tendon_stiffness, size(t));
sarcE.pCa = interp1(pCatoAct.fracBoundNormE, pCatoAct.pCaList, sarcE.act);

%% Run muscle-tendon model
[hsE, mtData] = musTenDriver20250627(t, delta_cdlE(1,:), sarcE);
mtData.tendonLen = mtData.hs_force ./ sarcE.tendon_stiffness;
mtData.mtuLen = mtData.hs_length + mtData.tendonLen;

end

%% Helper function
function val = getFieldOrDefault(s, fieldName, defaultVal)
    if isfield(s, fieldName)
        val = s.(fieldName);
    else
        val = defaultVal;
    end
end
