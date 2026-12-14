function [fbData] = differenceFeedbackAlphaSim_r_lpf(t, refData, r_reference, rDifferenceGain, sarcE_ActToPcaGridded, sineStart, cdl, fb_flag, perturbFbConfig)
% DIFFERENCEFEEDBACKALPHASIM_R_LPF  Closed-loop simulation with Ia feedback to alpha.
%
% Alpha = feedforward drive + gain x (r - r_reference), where r is the
% receptor potential. The r-difference that drives the feedback is passed
% through a causal first-order low-pass filter before being scaled by the
% gain. The raw receptor potential r (and the plotted Ia firing) are not
% filtered -- only the signal used for feedback. This lowers the loop gain at high frequencies
% (where the active bag fiber's velocity/yank sensitivity destabilizes the loop)
% without altering the displayed spindle output.
%
% Low-pass control (optional field of perturbFbConfig):
%   perturbFbConfig.feedbackLowpassHz - cutoff (Hz) for the 1st-order low-pass on
%       the feedback r-difference. [] / absent / <=0  ==> no filtering.
%
% Causal 1st-order IIR:  rdf <- rdf + a*(rdiff - rdf),  a = dt/(RC+dt), RC=1/(2*pi*fc)
%
% The yank median filter is a clean 3-sample causal median (window 3).
%
% Output includes fbData.r_difference_filtered, the low-passed r-difference
% used for feedback.

tic

%% Get parameters from refData (waveforms and configuration, not state)
sarcE = refData.sarcE;
sarcC = refData.sarcC;  % Already has pCa profile from initialization
sarcB = refData.sarcB;  % Already has pCa profile from initialization

time_step = t(2) - t(1);
n_steps = length(t);

%% Feedback low-pass setup (only affects the FEEDBACK signal, not raw r)
if isfield(perturbFbConfig, 'feedbackLowpassHz') && ~isempty(perturbFbConfig.feedbackLowpassHz) ...
        && perturbFbConfig.feedbackLowpassHz > 0
    fc = perturbFbConfig.feedbackLowpassHz;
    RC = 1 / (2 * pi * fc);
    lpf_alpha = time_step / (RC + time_step);   % in (0,1]
else
    lpf_alpha = 1;   % passthrough = no filtering
end
r_diff_filtered_state = 0;  % filter state

%% Pre-allocate storage arrays (fresh, not copied from refData)
mtData = struct();
mtData.t = t;
mtData.f_bound = zeros(1, n_steps);
mtData.f_overlap = zeros(1, n_steps);
mtData.cb_force = zeros(1, n_steps);
mtData.passive_force = zeros(1, n_steps);
mtData.hs_force = zeros(1, n_steps);
mtData.hs_length = zeros(1, n_steps);
mtData.cmd_length = zeros(1, n_steps);
mtData.bin_pops = zeros(81, n_steps);
mtData.no_detached = zeros(1, n_steps);

dataB = struct();
dataB.f_bound = zeros(1, n_steps);
dataB.f_overlap = zeros(1, n_steps);
dataB.cb_force = zeros(1, n_steps);
dataB.passive_force = zeros(1, n_steps);
dataB.hs_force = zeros(1, n_steps);
dataB.hs_length = zeros(1, n_steps);
dataB.cmd_length = zeros(1, n_steps);
dataB.bin_pops = zeros(81, n_steps);
dataB.no_detached = zeros(1, n_steps);

dataC = struct();
dataC.f_bound = zeros(1, n_steps);
dataC.f_overlap = zeros(1, n_steps);
dataC.cb_force = zeros(1, n_steps);
dataC.passive_force = zeros(1, n_steps);
dataC.hs_force = zeros(1, n_steps);
dataC.hs_length = zeros(1, n_steps);
dataC.cmd_length = zeros(1, n_steps);
dataC.bin_pops = zeros(81, n_steps);
dataC.no_detached = zeros(1, n_steps);

r_t = t;

r = zeros(n_steps, 1);
rs = zeros(n_steps, 1);
rd = zeros(n_steps, 1);
r1_baseline = 0;

%% Integrate-and-fire variables for CURRENT signal (for plotting only)
r_firing = zeros(n_steps, 1);
r_IFR_online = zeros(n_steps, 1);
last_spike_time = 0;
IFR_threshold = 0.005;
refracPeriod_threshold = (2/1000) / time_step;
resetInd = 1;
refracPeriod = 0;
cumulative_integral = zeros(n_steps, 1);

sarcE_feedforward_act = sarcE.act;
feedback_start = sineStart;

%% Create FRESH half-sarcomere objects
hsE = halfSarcWithCoopExtrafusal_3state();
hsE.hs_length = sarcE.hs_length;
hsE.cmd_length = sarcE.hs_length;
hsE.power_stroke = sarcE.power_stroke;
hsE.hsl_slack = sarcE.hsl_slack;
hsE.k_passive = sarcE.k_passive;
hsE.compliance_factor = sarcE.compliance_factor;
hsE.passive_force_mode = sarcE.passive_force_mode;
hsE.passive_L = sarcE.passive_L;
hsE.passive_sigma = sarcE.passive_sigma;

hsB = halfSarcWithCoopBag(sarcB.f, sarcB.g);
hsB.hs_length = sarcB.hs_length;
hsB.cmd_length = sarcB.hs_length;
hsB.power_stroke = sarcB.power_stroke;
hsB.hsl_slack = sarcB.hsl_slack;
hsB.k_passive = sarcB.k_passive;
hsB.compliance_factor = sarcB.compliance_factor;

hsC = halfSarcWithCoopChain(sarcC.f, sarcC.g);
hsC.hs_length = sarcC.hs_length;
hsC.cmd_length = sarcC.hs_length;
hsC.power_stroke = sarcC.power_stroke;
hsC.hsl_slack = sarcC.hsl_slack;
hsC.k_passive = sarcC.k_passive;
hsC.compliance_factor = sarcC.compliance_factor;

delta_cdlE = [0, diff(cdl)];

sarcE_feedforward_component = zeros(n_steps, 1);
sarcE_feedback_component = zeros(n_steps, 1);
r_difference = zeros(n_steps, 1);            % raw r difference (current - reference)
r_difference_filtered = zeros(n_steps, 1);   % low-passed r difference used for feedback
Y_history = zeros(n_steps, 1);

%% Main simulation loop
for i = 1:n_steps

    if i == 1
        sarcE.pCa(i) = sarcE_ActToPcaGridded(sarcE.act(i));
        hsE.pCa_perStep = sarcE.pCa(i);
        hsE.tendon_stiffness = sarcE.tendon_stiffness_vec(i);

        x_new = mtu_balance_forces_for_spindle20250627(hsE);
        x_adj = x_new - hsE.hs_length;
        hsE.forwardStep(0, x_adj, 0, 0, 1);
        hsE.forwardStep(time_step, 0, 0, 1, 0);
        x_new = mtu_balance_forces_for_spindle20250627(hsE);
        x_adj = x_new - hsE.hs_length;
        hsE.forwardStep(0, x_adj, delta_cdlE(1,i), 0, 1);

        mtData.f_bound(i) = sum(hsE.bin_pops);
        mtData.f_overlap(i) = hsE.f_overlap;
        mtData.cb_force(i) = hsE.cb_force;
        mtData.passive_force(i) = hsE.passive_force;
        mtData.hs_force(i) = hsE.hs_force;
        mtData.hs_length(i) = hsE.hs_length;
        mtData.cmd_length(i) = hsE.cmd_length;
        mtData.bin_pops(:,i) = hsE.bin_pops;
        mtData.no_detached(i) = hsE.no_detached;

        hsB.pCa_perStep = sarcB.pCa(i);
        hsC.pCa_perStep = sarcC.pCa(i);
        hsB.forwardStep(time_step, 0, 0, 1, 0);
        hsC.forwardStep(time_step, 0, 0, 1, 0);

        dataB.f_bound(i) = sum(hsB.bin_pops);
        dataB.f_overlap(i) = hsB.f_overlap;
        dataB.cb_force(i) = hsB.cb_force;
        dataB.passive_force(i) = hsB.passive_force;
        dataB.hs_force(i) = hsB.hs_force;
        dataB.hs_length(i) = hsB.hs_length;
        dataB.cmd_length(i) = hsB.cmd_length;
        dataB.bin_pops(:,i) = hsB.bin_pops;
        dataB.no_detached(i) = hsB.no_detached;

        dataC.f_bound(i) = sum(hsC.bin_pops);
        dataC.f_overlap(i) = hsC.f_overlap;
        dataC.cb_force(i) = hsC.cb_force;
        dataC.passive_force(i) = hsC.passive_force;
        dataC.hs_force(i) = hsC.hs_force;
        dataC.hs_length(i) = hsC.hs_length;
        dataC.cmd_length(i) = hsC.cmd_length;
        dataC.bin_pops(:,i) = hsC.bin_pops;
        dataC.no_detached(i) = hsC.no_detached;

        Fs = dataC.hs_force(i);
        Fd = dataB.hs_force(i);
        rs(i) = max(0, Fs * 0.6);
        rd(i) = Fd * 1.1;
        rs(i) = 2 * rs(i) / (10^5);
        rd(i) = 2 * rd(i) / (10^5);
        r(i) = max(0, rs(i) + rd(i));
        r1_baseline = r(i);

        cumulative_integral(i) = 0;
        r_firing(i) = 0;

        sarcE_feedforward_component(i) = sarcE.act(i);
        sarcE_feedback_component(i) = 0;
        r_difference(i) = 0;
        r_difference_filtered(i) = 0;

    else
        current_length = mtData.hs_length(i-1);
        feedforward_contribution = sarcE_feedforward_act(i);

        if fb_flag == 1 && i > feedback_start
            prev_r = r(i-1);
            prev_r_ref = r_reference(i-1);
            r_diff = prev_r - prev_r_ref;
            r_difference(i) = r_diff;

            % ---- causal low-pass on the feedback r-difference (raw r untouched) ----
            r_diff_filtered_state = r_diff_filtered_state + lpf_alpha * (r_diff - r_diff_filtered_state);
            r_difference_filtered(i) = r_diff_filtered_state;

            if perturbFbConfig.usePerturbFeedbackGain && perturbFbConfig.perturbEnabled && ...
               any(i >= perturbFbConfig.perturbStart & i <= perturbFbConfig.perturbEnd)
                currentRDifferenceGain = perturbFbConfig.perturbRDifferenceGain;
            else
                currentRDifferenceGain = rDifferenceGain;
            end

            % Feedback uses the FILTERED r-difference
            feedback_contribution = max(0, currentRDifferenceGain * r_diff_filtered_state);

            sarcE.act(i) = max(0, min(1, feedforward_contribution + feedback_contribution));
            sarcE.pCa(i) = sarcE_ActToPcaGridded(sarcE.act(i));

            sarcE_feedforward_component(i) = feedforward_contribution;
            sarcE_feedback_component(i) = feedback_contribution;
        else
            sarcE.act(i) = feedforward_contribution;
            sarcE.pCa(i) = sarcE_ActToPcaGridded(sarcE.act(i));

            sarcE_feedforward_component(i) = feedforward_contribution;
            sarcE_feedback_component(i) = 0;
            r_difference(i) = 0;
            r_difference_filtered(i) = 0;
        end

        current_cmd_length = cdl(i-1);
        [hsE] = singleTimeStepMusTenDriver20250627(...
            time_step, delta_cdlE(1,i), ...
            sarcE.pCa(i), ...
            sarcE.tendon_stiffness_vec(i), ...
            current_length, ...
            sarcE.isTendon, ...
            hsE, ...
            current_cmd_length);

        mtData.f_bound(i) = sum(hsE.bin_pops);
        mtData.f_overlap(i) = hsE.f_overlap;
        mtData.cb_force(i) = hsE.cb_force;
        mtData.passive_force(i) = hsE.passive_force;
        mtData.hs_force(i) = hsE.hs_force;
        mtData.hs_length(i) = hsE.hs_length;
        mtData.cmd_length(i) = hsE.cmd_length;
        mtData.bin_pops(:,i) = hsE.bin_pops;
        mtData.no_detached(i) = hsE.no_detached;

        current_length_B = dataB.hs_length(i-1);
        current_length_C = dataC.hs_length(i-1);
        current_cmd_length_B = dataB.cmd_length(i-1);
        current_cmd_length_C = dataC.cmd_length(i-1);
        delta_cdlI = mtData.hs_length(i) - mtData.hs_length(i-1);

        [hsB, hsC] = singleTimeStepSarcSimDriverIntrafusal20250627(...
            time_step, delta_cdlI, ...
            sarcB.pCa(i), sarcC.pCa(i), ...
            current_length_B, current_length_C, ...
            current_cmd_length_B, current_cmd_length_C, ...
            hsB, hsC);

        if sarcB.isActin == 1
            dataB.f_bound(i) = sum(hsB.bin_pops);
        else
            dataB.f_bound(i) = hsB.f_bound;
        end
        dataB.f_overlap(i) = hsB.f_overlap;
        dataB.cb_force(i) = hsB.cb_force;
        dataB.passive_force(i) = hsB.passive_force;
        dataB.hs_force(i) = hsB.hs_force;
        dataB.hs_length(i) = hsB.hs_length;
        dataB.cmd_length(i) = hsB.cmd_length;
        dataB.bin_pops(:,i) = hsB.bin_pops;
        dataB.no_detached(i) = hsB.no_detached;

        if sarcC.isActin == 1
            dataC.f_bound(i) = sum(hsC.bin_pops);
        else
            dataC.f_bound(i) = hsC.f_bound;
        end
        dataC.f_overlap(i) = hsC.f_overlap;
        dataC.cb_force(i) = hsC.cb_force;
        dataC.passive_force(i) = hsC.passive_force;
        dataC.hs_force(i) = hsC.hs_force;
        dataC.hs_length(i) = hsC.hs_length;
        dataC.cmd_length(i) = hsC.cmd_length;
        dataC.bin_pops(:,i) = hsC.bin_pops;
        dataC.no_detached(i) = hsC.no_detached;

        % Compute receptor potential (RAW r -- unchanged; used for plotting & as feedback source)
        Fs = dataC.hs_force(i);
        Fd = dataB.hs_force(i);
        Fd_minus1 = dataB.hs_force(i-1);
        Y = (Fd - Fd_minus1) / time_step;
        if Y < 0, Y = 0; end
        Y_history(i) = Y;
        % causal 3-sample median on yank
        if i >= 3
            Y = median(Y_history(i-2:i));
        end

        rs(i) = Fs * 0.6;
        rd(i) = Fd * 1.1 + Y * 0.1;
        rs(i) = max(rs(i), 0);
        rs(i) = 2 * rs(i) / (10^5);
        rd(i) = 2 * rd(i) / (10^5);
        r(i) = rs(i) + rd(i);
        r(i) = r(i) - r1_baseline;
        r(i) = max(r(i), 0.0);

        %% Integrate-and-fire (plotting only)
        cumulative_integral(i) = cumulative_integral(i-1) + 0.5 * (r(i-1) + r(i)) * time_step;
        r_firing_temp = cumulative_integral(i) - cumulative_integral(resetInd);
        refracPeriod = refracPeriod + 1;
        if r_firing_temp > IFR_threshold && refracPeriod > refracPeriod_threshold
            r_firing(i) = r_firing_temp;
            current_time = t(i);
            if last_spike_time > 0
                r_IFR_online(i) = 1 / (current_time - last_spike_time);
            else
                r_IFR_online(i) = 0;
            end
            last_spike_time = current_time;
            resetInd = i;
            refracPeriod = 0;
        else
            r_firing(i) = 0;
            r_IFR_online(i) = 0;
        end
    end
end

%% Package output data
fbData = struct();
fbData.mtData = mtData;
fbData.dataB = dataB;
fbData.dataC = dataC;
fbData.sarcE = sarcE;
fbData.sarcB = sarcB;
fbData.sarcC = sarcC;
fbData.r_t = r_t;
fbData.r = r;
fbData.rs = rs;
fbData.rd = rd;

fbData.r_firing = r_firing;
fbData.r_IFR_online = r_IFR_online;
fbData.cumulative_integral = cumulative_integral;

fbData.t_firing = r_t(r_firing > 0);
ISI = [0 diff(fbData.t_firing)];
fbData.r_IFR = 1 ./ ISI;

fbData.sarcE_feedforward_component = sarcE_feedforward_component;
fbData.sarcE_feedback_component = sarcE_feedback_component;
fbData.r_difference = r_difference;                     % raw
fbData.r_difference_filtered = r_difference_filtered;   % low-passed (used for feedback)

fprintf('r difference-based feedback (low-pass feedback) ')
toc
end
