function [cdl_out, perturbConfig] = getRampPulsePerturbation(cdl, perturbConfig, sineStart, cycle_period, time_step, hs_length)
% Build the ramp / pulse perturbation used by the Ia-feedback simulations:
% compute the timing landmarks from the MTU sinusoid, then apply the
% displacement to the commanded length.
%
% Every closed-loop script builds its perturbation here, so the conditions
% being compared always receive an identical perturbation.
%
%   [cdl_out, perturbConfig] = getRampPulsePerturbation(cdl, perturbConfig, ...
%                                  sineStart, cycle_period, time_step, hs_length)
%
%   perturbConfig  needs .type ('ramp'|'pulse'|'both'|'phase_shift'|'none') and
%                  .magnitude (peak displacement in L0). Returned with the
%                  timing fields filled in.
%
%   'both' applies the ramp AND the pulse in one trial. With the default
%   rampOffsetSteps and pulseCycleShift = -1 they do not overlap -- the pulse
%   runs 35-50% of the cycle and the ramp 83-140% -- so a single trial shows the
%   response to a quick stretch and a prolonged one without them interacting.
%   The function errors if a timing choice makes them overlap.
%
% TIMING (for an MTU sinusoid that starts at zero and rises)
%   first peak    (shortening starts)  T/4  after sineStart
%   first trough  (lengthening starts) 3T/4 after sineStart
%   second peak   (shortening starts)  5T/4 after sineStart
%   1.5 cycles                         6T/4 after sineStart
% Ramp spans the LENGTHENING phase (first trough -> second peak), offset by
% rampOffsetSteps. Pulse is a symmetric triangle in a SHORTENING phase, ending
% by default at 1.5 cycles.
%
%   perturbConfig.pulseCycleShift  whole cycles to move the pulse, default 0.
%     -1 puts it in the FIRST shortening phase (ends at 0.5 cycles) instead of
%     the second. Shortening phases run T/4 -> 3T/4 and 5T/4 -> 7T/4, so a shift
%     of a whole cycle keeps the pulse at the same point within shortening. The
%     default ends the pulse exactly at 1.5 cycles, i.e. at the right edge of a
%     0-150% plot, which cuts off the recovery; -1 leaves a full cycle of
%     recovery visible.

n_steps = numel(cdl);
cycle_steps = round(cycle_period / time_step);
quarter_cycle = round(cycle_steps / 4);

first_peak_idx            = sineStart + quarter_cycle;
first_trough_idx          = sineStart + 3 * quarter_cycle;
second_peak_idx           = sineStart + 5 * quarter_cycle;
one_point_five_cycles_idx = sineStart + 6 * quarter_cycle;

rampOffsetSteps = getFieldOr(perturbConfig, 'rampOffsetSteps', 50);

perturbConfig.ramp_start         = first_trough_idx + rampOffsetSteps;
perturbConfig.ramp_peak          = second_peak_idx  + rampOffsetSteps;
perturbConfig.ramp_up_duration   = perturbConfig.ramp_peak - perturbConfig.ramp_start;
perturbConfig.ramp_down_duration = 50;              % match the pulse descent
perturbConfig.ramp_end           = perturbConfig.ramp_peak + perturbConfig.ramp_down_duration;

pulseCycleShift = getFieldOr(perturbConfig, 'pulseCycleShift', 0);
perturbConfig.pulseCycleShift = pulseCycleShift;
perturbConfig.pulse_up_duration   = 50;
perturbConfig.pulse_down_duration = 50;
perturbConfig.pulse_end   = one_point_five_cycles_idx + pulseCycleShift*cycle_steps;
perturbConfig.pulse_peak  = perturbConfig.pulse_end  - perturbConfig.pulse_down_duration;
perturbConfig.pulse_start = perturbConfig.pulse_peak - perturbConfig.pulse_up_duration;
if perturbConfig.pulse_start <= sineStart
    error(['pulseCycleShift = %d puts the pulse at index %d, at or before ' ...
           'sineStart (%d) -- it would land in the pre-sine hold.'], ...
           pulseCycleShift, perturbConfig.pulse_start, sineStart);
end

perturbConfig.first_peak_idx            = first_peak_idx;
perturbConfig.first_trough_idx          = first_trough_idx;
perturbConfig.second_peak_idx           = second_peak_idx;
perturbConfig.one_point_five_cycles_idx = one_point_five_cycles_idx;
perturbConfig.cycle_steps               = cycle_steps;

perturbConfig.ramp_velocity  = perturbConfig.magnitude / (perturbConfig.ramp_up_duration  * time_step);
perturbConfig.pulse_velocity = perturbConfig.magnitude / (perturbConfig.pulse_up_duration * time_step);

if ~getFieldOr(perturbConfig, 'enable', true)
    cdl_out = cdl; return
end

if strcmp(perturbConfig.type, 'both')
    % non-overlap is a correctness condition, not a preference: overlapping
    % displacements would sum and neither response would be interpretable
    if ~(perturbConfig.pulse_end < perturbConfig.ramp_start || ...
         perturbConfig.ramp_end  < perturbConfig.pulse_start)
        error(['type ''both'': the pulse (%d-%d) and ramp (%d-%d) overlap. ' ...
               'Adjust rampOffsetSteps or pulseCycleShift.'], ...
               perturbConfig.pulse_start, perturbConfig.pulse_end, ...
               perturbConfig.ramp_start,  perturbConfig.ramp_end);
    end
    pcR = perturbConfig; pcR.type = 'ramp';
    pcP = perturbConfig; pcP.type = 'pulse';
    cdl_out = applyPerturbation(cdl,     pcR, hs_length, n_steps);
    cdl_out = applyPerturbation(cdl_out, pcP, hs_length, n_steps);
else
    cdl_out = applyPerturbation(cdl, perturbConfig, hs_length, n_steps);
end
end

% ------------------------------------------------------------------------
function cdl_out = applyPerturbation(cdl, perturbConfig, hs_length, n_steps)
    % APPLYPERTURBATION Apply perturbation to commanded length profile
    %
    % Supported perturbation types:
    %   'ramp'        - Asymmetric triangle: slow ramp up, fast ramp down
    %   'pulse'       - Symmetric triangle: 50ms up, 50ms down
    %   'phase_shift' - Circular shift of the cdl
    %   'none'        - No perturbation (return input unchanged)

    cdl_out = cdl;
    magnitude_nm = perturbConfig.magnitude * hs_length;  % Convert L0 to nm

    switch perturbConfig.type
        case 'ramp'
            % Asymmetric triangle: ramps up slowly, ramps down at pulse rate
            ramp_start = perturbConfig.ramp_start;
            ramp_peak = min(perturbConfig.ramp_peak, n_steps);
            ramp_end = min(perturbConfig.ramp_end, n_steps);
            ramp_up_duration = ramp_peak - ramp_start;
            ramp_down_duration = ramp_end - ramp_peak;

            if ramp_start < n_steps && ramp_peak > ramp_start
                % Ramp up phase
                for j = 0:(ramp_up_duration - 1)
                    idx = ramp_start + j;
                    if idx >= 1 && idx <= n_steps
                        scale = (j + 1) / ramp_up_duration;
                        cdl_out(idx) = cdl_out(idx) + magnitude_nm * scale;
                    end
                end

                % Hold at peak (single point)
                if ramp_peak >= 1 && ramp_peak <= n_steps
                    cdl_out(ramp_peak) = cdl_out(ramp_peak) + magnitude_nm;
                end

                % Ramp down phase
                for j = 1:ramp_down_duration
                    idx = ramp_peak + j;
                    if idx >= 1 && idx <= n_steps
                        scale = 1 - (j / ramp_down_duration);
                        cdl_out(idx) = cdl_out(idx) + magnitude_nm * scale;
                    end
                end
            end

        case 'pulse'
            % Symmetric triangle pulse: 50ms up, 50ms down
            pulse_start = perturbConfig.pulse_start;
            pulse_peak = perturbConfig.pulse_peak;
            pulse_end = min(perturbConfig.pulse_end, n_steps);
            pulse_up_duration = pulse_peak - pulse_start;
            pulse_down_duration = pulse_end - pulse_peak;

            if pulse_start >= 1 && pulse_start < n_steps
                % Ramp up phase
                for j = 0:(pulse_up_duration - 1)
                    idx = pulse_start + j;
                    if idx >= 1 && idx <= n_steps
                        scale = (j + 1) / pulse_up_duration;
                        cdl_out(idx) = cdl_out(idx) + magnitude_nm * scale;
                    end
                end

                % Hold at peak (single point)
                if pulse_peak >= 1 && pulse_peak <= n_steps
                    cdl_out(pulse_peak) = cdl_out(pulse_peak) + magnitude_nm;
                end

                % Ramp down phase
                for j = 1:pulse_down_duration
                    idx = pulse_peak + j;
                    if idx >= 1 && idx <= n_steps
                        scale = 1 - (j / pulse_down_duration);
                        cdl_out(idx) = cdl_out(idx) + magnitude_nm * scale;
                    end
                end
            end

        case 'phase_shift'
            if isfield(perturbConfig, 'shift_samples')
                cdl_out = circshift(cdl_out, perturbConfig.shift_samples);
            end

        case 'none'
            cdl_out = cdl;

        otherwise
            warning('Unknown perturbation type: %s. No perturbation applied.', perturbConfig.type);
    end
end

function v = getFieldOr(S, fn, dflt)
    if isfield(S, fn), v = S.(fn); else, v = dflt; end
end
