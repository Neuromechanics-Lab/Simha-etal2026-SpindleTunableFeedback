function [cost, trace] = objFuncWithFixedTiming_IdealSine_rPotential(x_inner_scaled, scaleVec_inner, ...
    gDynOnPct, gDynOffPct, sarcC, sarcB, testDataSpindle, testDataMTU, t, ...
    sarcC_pCaToActGridded, sarcC_ActToPcaGridded, cycle_period, smoothWin)
% Cost for the Figure 1E optimization (fig1E_optimizeGammaDrive.m), with the
% gamma dynamic burst timing held fixed.
%
% Cost = RMSE between the mean-normalized model receptor potential and the
% mean-normalized recorded Ia firing (Taylor et al. 2006), over 0-150% of the
% cycle, divided by 100. The receptor potential r is scored rather than model
% Ia firing because firing saturates at the integrate-and-fire ceiling
% (250 spikes/s) and exists only at spike times; r is continuous and uniformly
% sampled. r is taken above its resting value -- the mean of samples 1:10,
% where every simulation has all drives off by design -- and floored at zero,
% since below-rest potential drives no firing.
%
% Inner parameters (4, scaled), gamma static is a SINUSOID:
%   x(1) = sarcB.activating_pCa     (gamma dynamic magnitude)
%   x(2) = sarcC.initial_pCa        (gamma static baseline)
%   x(3) = sarcC.activating_pCa     (gamma static peak)
%   x(4) = sarcC.act_phaseShift_s   (scaled by 10)
%   scaleVec_inner = [1 1 1 10]
%   smoothWin: Gaussian window (samples on 300-pt [0,1.5] phase grid); []/0 = off
%              (default 0 -- r is already smooth and uniformly sampled).

if nargin < 13 || isempty(smoothWin), smoothWin = 0; end

xRescaled = x_inner_scaled ./ scaleVec_inner;
sarcB.initial_pCa = 9;
sarcB.activating_pCa = xRescaled(1);
sarcC.initial_pCa    = xRescaled(2);
sarcC.activating_pCa = xRescaled(3);
sarcC.act_phaseShift_s = xRescaled(4);

[r_t, ~, ~, r] = runSpindleSimForOpt_IdealSine(t, testDataMTU.sineStart, testDataMTU.MTUfreq, ...
    testDataMTU.act_freq, sarcC, sarcB, gDynOnPct, gDynOffPct, ...
    testDataMTU.mtData, sarcC_pCaToActGridded, sarcC_ActToPcaGridded, cycle_period);

% ---- score the receptor potential above baseline on its native uniform grid ----
nBaselineSamples = 10;    % zero-activation window at the start of every sim (by design)
rSig = r - mean(r(1:nBaselineSamples));
rSig(rSig < 0) = 0;       % below-rest receptor potential drives no firing

sineStart_time = testDataMTU.sineStart * 0.001;
time_offset = sineStart_time + cycle_period;
phi = (r_t - time_offset) / cycle_period;

trace = struct('phase',[],'model',[],'taylor',[]);

m = phi > 0 & phi < 1.5;
phi = phi(m); sig = rSig(m);
if numel(phi) < 5, cost = 1e6; return; end

if isempty(smoothWin) || smoothWin <= 1
    model_times = phi(:); model_data = sig(:);
    taylor_sampled = testDataSpindle.activeIaTA_fineGridded(model_times * 100);
    valid = ~isnan(model_data) & ~isnan(taylor_sampled);
    if sum(valid) <= 1, cost = 1e6; return; end
    mvec = model_data(valid); tvec = taylor_sampled(valid); phase_out = model_times(valid);
else
    lo = max(0, min(phi)); hi = min(1.5, max(phi));
    if hi - lo < 0.5, cost = 1e6; return; end
    phiU = linspace(lo, hi, 300);
    modelU = interp1(phi, sig, phiU, 'linear');
    modelU = smoothdata(modelU, 'gaussian', smoothWin);
    taylorU = testDataSpindle.activeIaTA_fineGridded(phiU * 100);
    valid = ~isnan(modelU) & ~isnan(taylorU);
    if sum(valid) <= 1, cost = 1e6; return; end
    mvec = modelU(valid)'; tvec = taylorU(valid)'; phase_out = phiU(valid)';
end

% Mean-normalize both (shape comparison). Baseline subtraction lets the signal
% go negative before flooring; a non-positive mean would flip the normalized
% shape, so such solutions are rejected outright.
model_mean = mean(mvec); taylor_mean = mean(tvec);
if model_mean <= 0 || ~isfinite(model_mean), cost = 1e6; return; end
mN = mvec / model_mean; tN = tvec / taylor_mean;
cost = sqrt(mean((mN - tN).^2)) / 1e2;

if nargout > 1
    trace.phase = phase_out; trace.model = mN; trace.taylor = tN;
end
end
