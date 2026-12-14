function [cost, trace] = objFuncWithFixedPhase_Bspline_5cp_gDynBspline_rPotential(x_inner_scaled, scaleVec_inner, ...
    gDyn_phaseShift_s, sarcC, sarcB, testDataSpindle, testDataMTU, t, ...
    sarcC_pCaToActGridded, sarcC_ActToPcaGridded, sarcB_pCaToActGridded, sarcB_ActToPcaGridded, ...
    nCP_gDyn, smoothWin)
% Cost for the Figure 1D optimization (fig1D_optimizeGammaDrive.m), with the
% gamma dynamic phase held fixed. Both gamma drives are periodic B-splines.
%
% Cost = RMSE between the mean-normalized model receptor potential and the
% mean-normalized recorded Ia firing (Taylor et al. 2006), over 0-150% of the
% cycle, divided by 100 -- the same cost as
% objFuncWithFixedTiming_IdealSine_rPotential.m, which explains why the
% receptor potential is scored rather than model Ia firing. r is taken above
% its resting value (mean of samples 1:10, all drives off by design) and
% floored at zero.
%
% Inner parameters (nCP_gDyn + 6, scaled):
%   x(1:nB)        = gamma dynamic control points (pCa), nB = nCP_gDyn
%   x(nB+1:nB+5)   = gamma static control points (pCa)
%   x(nB+6)        = sarcC.act_phaseShift_s (scaled by 10)
%   scaleVec_inner = [ones(1, nB+5), 10]

if nargin < 14 || isempty(smoothWin), smoothWin = 0; end

xRescaled = x_inner_scaled ./ scaleVec_inner;
nB = nCP_gDyn;
gDyn_control_points  = xRescaled(1:nB);
sarcC_control_points = xRescaled(nB+1:nB+5);
sarcC_phaseShift_s   = xRescaled(nB+6);

[r_t, ~, ~, r] = runSpindleSimForOpt_Bspline_5cp_gDynBspline(t, testDataMTU.sineStart, testDataMTU.MTUfreq, ...
    testDataMTU.act_freq, sarcC, sarcB, gDyn_control_points(:), gDyn_phaseShift_s, ...
    sarcC_control_points(:), sarcC_phaseShift_s, testDataMTU.mtData, ...
    sarcC_pCaToActGridded, sarcC_ActToPcaGridded, sarcB_pCaToActGridded, sarcB_ActToPcaGridded);

% ---- receptor potential above baseline, native uniform grid ----
nBaselineSamples = 10;    % zero-activation window at the start of every sim (by design)
rSig = r - mean(r(1:nBaselineSamples));
rSig(rSig < 0) = 0;

sineStart_time = testDataMTU.sineStart * 0.001;
cycle_period = 1 / testDataMTU.MTUfreq;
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

model_mean = mean(mvec); taylor_mean = mean(tvec);
if model_mean <= 0 || ~isfinite(model_mean), cost = 1e6; return; end
mN = mvec / model_mean; tN = tvec / taylor_mean;
cost = sqrt(mean((mN - tN).^2)) / 1e2;

if nargout > 1
    trace.phase = phase_out; trace.model = mN; trace.taylor = tN;
end
end
