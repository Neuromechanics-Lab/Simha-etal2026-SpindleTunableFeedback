function [sineStart, MTUfreq, act_freq, hsE, mtData, sarcE] = getExtrafusalFromAngleAndEMG(t, pCatoAct, angle_data, emg_data, cycle_duration)
% Convert empirical ankle angle data to muscle length and EMG data to activation
% Inputs:
%   t - time vector (seconds)
%   pCatoAct - activation curve data
%   angle_data - [time_percent_gait, angle_degrees] from Taylor data
%   emg_data - [time_percent_gait, emg_value] from Taylor EMG data
%
% Outputs:
%   sineStart - index where perturbation starts (1500)
%   MTUfreq - frequency based on cycle duration (1/0.64 = 1.5625 Hz)
%   act_freq - activation frequency from sarcE
%   hsE - half sarcomere data
%   mtData - muscle-tendon data
%   sarcE - sarcomere properties
%
% Assumptions:
%   One gait cycle = 640 ms = 0.64 seconds
%   100% gait cycle = one complete cycle
%   80 deg to 130 deg = 19mm length change
%   Resting length = 90mm at some reference angle
%   EMG values normalized from [min, max] to [0.35, 0.65] activation range

sarcE = getDefaultSarcE();
sineStart = 1500;  % Index where perturbation starts
sineStart_seconds = t(sineStart);  % Convert to seconds (should be 1.5s with dt=0.001)

% Cycle duration based on empirical data
MTUfreq = 1 / cycle_duration;  % 1.5625 Hz

% Set act_freq to match empirical movement frequency
% This synchronizes gamma dynamic timing with the actual movement
act_freq = MTUfreq;  % 1.5625 Hz

n_steps = length(t);

%% Convert ankle angle data from % gait cycle to time in seconds, then to MTU length
% Linear relationship: 50 deg range = 19mm change
% So: 1 deg = 19mm / 50deg = 0.38 mm/deg

angle_x = angle_data(:, 1);  % % gait cycle
angle_y = angle_data(:, 2);  % degrees

% Sort and remove duplicates in angle data
[angle_x_sorted, sort_idx] = sort(angle_x);
angle_y_sorted = angle_y(sort_idx);
[angle_x_unique, unique_idx] = unique(angle_x_sorted, 'stable');
angle_y_unique = angle_y_sorted(unique_idx);

% Convert % gait cycle to time in seconds
% Assumption: 100% gait cycle = one complete cycle = 0.64 seconds
angle_time_seconds = (angle_x_unique / 100) * cycle_duration;

% For simulation timepoints, map to time within the repeating gait cycle
% Start the gait cycle at sineStart
sim_time_relative = t - sineStart_seconds;  % Time relative to start of perturbation
max_cycle_time = max(angle_time_seconds);  % Maximum time in the data
time_in_cycle = mod(sim_time_relative, max_cycle_time);  % Wrap to repeat the cycle

% Interpolate angle at simulation time points
angle_interp = interp1(angle_time_seconds, angle_y_unique, time_in_cycle, 'linear','extrap');

% Convert empirical angle changes to MTU length changes
length_per_degree = 19 / (130 - 80);  % mm per degree (from 80°→130° = 19mm change)

% Use the mid-point of the empirical angle range as reference
reference_angle = (min(angle_y_unique) + max(angle_y_unique)) / 2;

% Calculate length changes relative to this reference angle
angle_changes = angle_interp - reference_angle;
length_changes_mm = angle_changes * length_per_degree;

% Convert length changes to simulation units
L0_sim = sarcE.hs_length;  % This is L0 in simulation units (resting length)
L0_real_mm = 90;  % Real L0 in mm (for unit conversion)
length_changes_sim = (length_changes_mm / L0_real_mm) * L0_sim;

% Calculate absolute lengths: start from sarcE.hs_length + apply changes
cdl = L0_sim + length_changes_sim;

% Preallocate and set pre-perturbation length
cdl_full = zeros(1, n_steps);
cdl_full(1:sineStart) = L0_sim;  % Pre-perturbation: constant at L0
cdl_full(sineStart+1:end) = cdl(sineStart+1:end);  % Apply angle-based changes after sineStart

if sarcE.isTendon == 0
    cdl_full = 0.8 * cdl_full;
end

% Calculate delta for simulation
delta_cdlE = [0, diff(cdl_full)];

%% Convert EMG data from % gait cycle to time in seconds, then to activation
emg_x = emg_data(:, 1);  % % gait cycle
emg_y = emg_data(:, 2);  % EMG values

% Sort and remove duplicates in EMG data
[emg_x_sorted, sort_idx] = sort(emg_x);
emg_y_sorted = emg_y(sort_idx);
[emg_x_unique, unique_idx] = unique(emg_x_sorted, 'stable');
emg_y_unique = emg_y_sorted(unique_idx);

% Convert % gait cycle to time in seconds
% Assumption: 100% gait cycle = one complete cycle = 0.64 seconds
emg_time_seconds = (emg_x_unique / 100) * cycle_duration;

% Interpolate EMG data to simulation timepoints (using same time_in_cycle as angle)
emg_interp = interp1(emg_time_seconds, emg_y_unique, time_in_cycle, 'linear', 'extrap');

% Normalize EMG to [0.35, 0.65] activation range
% Linear mapping: min(emg) → 0.35, max(emg) → 0.65
emg_min = min(emg_y_unique);
emg_max = max(emg_y_unique);
act_min = 0.35;
act_max = 0.65;

% Linear transformation: normalized = act_min + (emg - emg_min) / (emg_max - emg_min) * (act_max - act_min)
emg_normalized = act_min + (emg_interp - emg_min) / (emg_max - emg_min) * (act_max - act_min);

% Set up activation vector
sarcE.act = zeros(n_steps, 1);
sarcE.act(11:sineStart) = 0.10;  % 10% during pre-perturbation
sarcE.act(sineStart+1:end) = emg_normalized(sineStart+1:end);  % EMG-based activation after sineStart

% Clamp activation to [0, 1]
sarcE.act = max(0, min(1, sarcE.act));
sarcE.act(1:10) = 0;  % First 10 steps are zero

% Set up tendon stiffness
sarcE.tendon_stiffness_vec = repmat(sarcE.tendon_stiffness, size(t));

% Convert activation to pCa
sarcE.pCa = interp1(pCatoAct.fracBoundNormE, pCatoAct.pCaList, sarcE.act);

% Run muscle-tendon model
[hsE, mtData] = musTenDriver20250627(t, delta_cdlE, sarcE);
mtData.tendonLen = mtData.hs_force ./ sarcE.tendon_stiffness;
mtData.mtuLen = mtData.hs_length + mtData.tendonLen;

end
