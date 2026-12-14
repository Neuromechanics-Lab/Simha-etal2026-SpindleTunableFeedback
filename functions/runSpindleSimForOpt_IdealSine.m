function [r_t, hsL, mL, r, rs, rd, hsB, dataB, hsC, dataC] = runSpindleSimForOpt_IdealSine(t, sineStart, MTUfreq, act_freq, sarcC, sarcB, gDynOnPct, gDynOffPct, mtData, sarcC_pCaToActGridded, sarcC_ActToPcaGridded, cycle_period)
% Wrapper for running spindle simulation with IDEAL SINUSOID gamma static
%
% This is a modified version of runSpindleSimForOpt that uses sinusoidal
% gamma static (3 params: initial_pCa, activating_pCa, phaseShift) instead
% of B-spline control points.
%
% Inputs:
%   t - time vector
%   sineStart - index where perturbation starts
%   MTUfreq - MTU length sinusoid frequency (Hz)
%   act_freq - activation frequency (Hz, typically = MTUfreq)
%   sarcC - chain fiber struct with fields:
%           .initial_pCa - gamma static baseline (pCa)
%           .activating_pCa - gamma static peak (pCa)
%           .act_phaseShift_s - phase shift (seconds)
%   sarcB - bag fiber struct with fields:
%           .initial_pCa - fixed at 9 (0% activation when OFF)
%           .activating_pCa - gamma dynamic activation level (pCa)
%   gDynOnPct - gamma dynamic burst ON point (% of gait cycle, 0-100)
%   gDynOffPct - gamma dynamic burst OFF point (% of gait cycle, 0-100)
%   mtData - muscle-tendon data with hs_length field
%   sarcC_pCaToActGridded - gridded interpolant for pCa to activation
%   sarcC_ActToPcaGridded - gridded interpolant for activation to pCa
%   cycle_period - gait cycle period (seconds)
%
% Outputs:
%   r_t, hsL, mL, r, rs, rd - spindle output signals
%   hsB, dataB - bag fiber outputs
%   hsC, dataC - chain fiber outputs

% Generate intrafusal activation profiles using ideal sinusoid version
[sarcC, sarcB] = getIntrafusal_pCa_IdealSine(t, sineStart, act_freq, sarcC, sarcB, ...
    gDynOnPct, gDynOffPct, sarcC_pCaToActGridded, sarcC_ActToPcaGridded, cycle_period);

% Run intrafusal fiber simulation
% Start the intrafusal fibres at the extrafusal length (see function header)
[sarcB, sarcC] = syncIntrafusalStartLength(sarcB, sarcC, mtData);

delta_cdlI = [0 diff(mtData.hs_length)];
[hsB, dataB, hsC, dataC] = sarcSimDriverIntrafusal20250627(t, delta_cdlI(1, :), sarcB, sarcC);

% Generate spindle output
[r_t, hsL, mL, r, rs, rd] = sarc2spindle_20240310(dataB, dataC, 0.6, 1.1, 0.1, 0, 0);

end
