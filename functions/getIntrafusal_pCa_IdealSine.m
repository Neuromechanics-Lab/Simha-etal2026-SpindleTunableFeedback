function [sarcC, sarcB] = getIntrafusal_pCa_IdealSine(t, sineStart, act_freq, sarcC, sarcB, gDynOnPct, gDynOffPct, sarcC_pCaToActGridded, sarcC_ActToPcaGridded, cycle_period)
% Generate intrafusal fiber activation for ideal sinusoid simulations
%
% Gamma static (chain fiber): Sinusoidal activation
% Gamma dynamic (bag fiber): Rectangular burst defined by % gait cycle
%
% Inputs:
%   t - time vector
%   sineStart - index where perturbation starts
%   act_freq - activation frequency (Hz, typically 1/cycle_period)
%   sarcC - chain fiber properties (must include: initial_pCa, activating_pCa, act_phaseShift_s)
%   sarcB - bag fiber properties (must include: initial_pCa, activating_pCa)
%   gDynOnPct - gamma dynamic burst ON point (% of gait cycle, 0-100)
%   gDynOffPct - gamma dynamic burst OFF point (% of gait cycle, 0-100)
%   sarcC_pCaToActGridded - gridded interpolant for pCa to activation conversion
%   sarcC_ActToPcaGridded - gridded interpolant for activation to pCa conversion
%   cycle_period - gait cycle period (seconds)
%
% Outputs:
%   sarcC - chain fiber with updated pCa and act
%   sarcB - bag fiber with updated pCa

time_step = t(2) - t(1);
n_steps = length(t);

%% Chain activation (Gamma Static) - Sinusoidal

% Preallocate sarcC arrays
sarcC.pCa = zeros(n_steps, 1);
sarcC.act = zeros(n_steps, 1);

% Set initial values
sarcC.pCa(:) = sarcC.initial_pCa;
sarcC.pCa(1:10) = 9;

% Precompute activation parameters
sarcC.initial_act = sarcC_pCaToActGridded(sarcC.initial_pCa);
sarcC.activating_act = sarcC_pCaToActGridded(sarcC.activating_pCa);
sarcC.act_amplitude = sarcC.activating_act - sarcC.initial_act;

% Set baseline activation for pre-perturbation period
sarcC.act(11:sineStart) = sarcC.initial_act;

% Vectorized sine activation for active portion
if sineStart < n_steps
    active_indices = sineStart + 1:n_steps;
    sarcC_temp_t_act = (t(active_indices) - t(sineStart)) + sarcC.act_phaseShift_s;
    sarcC.act(active_indices) = sarcC.initial_act + sarcC.act_amplitude * sin(2 * pi * act_freq * sarcC_temp_t_act);
end

% Vectorized clamping
sarcC.act = max(0, min(1, sarcC.act));
sarcC.act(1:10) = 0;

% Convert activation to pCa
sarcC.pCa = sarcC_ActToPcaGridded(sarcC.act);

%% Bag activation (Gamma Dynamic) - Percentage of gait cycle

% Compute cycle timing
sineStart_time = sineStart * time_step;
cycle_starts = sineStart_time:cycle_period:t(end);

% Preallocate and set baseline sarcB.pCa
sarcB.pCa = repmat(sarcB.initial_pCa, n_steps, 1);

% Create logical mask for all activation periods
activation_mask = false(n_steps, 1);

% Wrap percentages to [0, 100) to handle edge cases
onPct = mod(gDynOnPct, 100);
offPct = mod(gDynOffPct, 100);

if onPct <= offPct
    % Normal case: burst is within a single cycle (e.g., ON=40%, OFF=80%)
    for i = 1:length(cycle_starts)
        start_idx = max(1, round((cycle_starts(i) + (onPct / 100) * cycle_period) / time_step));
        end_idx = min(n_steps, round((cycle_starts(i) + (offPct / 100) * cycle_period) / time_step));
        if start_idx <= end_idx
            activation_mask(start_idx:end_idx) = true;
        end
    end
else
    % Wrap-around case: burst crosses cycle boundary (e.g., ON=80%, OFF=20%)
    for i = 1:length(cycle_starts)
        % Segment A: ON% to end of this cycle
        start_idx = max(1, round((cycle_starts(i) + (onPct / 100) * cycle_period) / time_step));
        end_idx = min(n_steps, round((cycle_starts(i) + cycle_period) / time_step));
        if start_idx <= end_idx
            activation_mask(start_idx:end_idx) = true;
        end

        % Segment B: start of next cycle to OFF%
        start_idx_b = max(1, round((cycle_starts(i) + cycle_period) / time_step));
        end_idx_b = min(n_steps, round((cycle_starts(i) + cycle_period + (offPct / 100) * cycle_period) / time_step));
        if start_idx_b <= end_idx_b
            activation_mask(start_idx_b:end_idx_b) = true;
        end
    end
end

% Apply activation in one vectorized operation
sarcB.pCa(activation_mask) = sarcB.activating_pCa;

% Vectorized clamping
sarcB.pCa = max(4.5, min(9, sarcB.pCa));
sarcB.pCa(1:10) = 9;

end
