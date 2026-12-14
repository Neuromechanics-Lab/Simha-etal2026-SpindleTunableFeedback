function [fbData] = pdFeedbackAlphaSim(t, refData, ref_hs_length, pdGains, normStd, sarcE_ActToPcaGridded, sineStart, cdl, fb_flag, perturbFbConfig, feedbackDelay)
% PDFEEDBACKALPHASIM Simulate PD (proportional-derivative) feedback control of alpha motor neuron
%
% This function implements feedback based on fascicle length error using a
% proportional-derivative (PD) controller. The feedback signal is:
%   pd_signal = Kp * (error_normalized) + Kd * (error_velocity_normalized)
%
% where:
%   error = (reference_fascicle_length - current_fascicle_length) / 1300
%   error_normalized = error / std_position
%   error_velocity = d(error)/dt
%   error_velocity_normalized = error_velocity / std_velocity
%
% The PD signal is computed and then applied after a configurable delay.
%
% Inputs:
%   t                     - Time vector
%   refData               - Reference/baseline simulation data containing:
%                           .sarcE, .sarcC, .sarcB - sarcomere parameters and pCa profiles
%   ref_hs_length         - Reference fascicle length trajectory (from reference simulation)
%   pdGains               - struct with PD gains:
%                           .Kp - proportional gain (default 0.012248)
%                           .Kd - derivative gain (default 0.0045648)
%   normStd               - struct with normalization std values:
%                           .position - std for position error normalization
%                           .velocity - std for velocity error normalization
%   sarcE_ActToPcaGridded - Gridded interpolant for activation to pCa
%   sineStart             - Index where sinusoidal motion begins
%   cdl                   - Commanded length profile (perturbations already applied)
%   fb_flag               - 0 = no feedback (feedforward only), 1 = PD feedback enabled
%   perturbFbConfig       - struct with perturbation feedback settings:
%                           .usePerturbFeedbackGain - use different gains during perturbation
%                           .perturbPdGains - PD gains during perturbation (.Kp, .Kd)
%                           .perturbStart - index(es) where perturbation starts
%                           .perturbEnd - index(es) where perturbation ends
%                           .perturbEnabled - whether perturbation is enabled
%                           .pdFeedbackLowpassHz - (optional) cutoff (Hz) for a
%                             causal 1st-order low-pass on the fascicle-length
%                             ERROR that the P and D terms act on. [] / absent /
%                             <=0 = no filtering. Same filter as the Ia arm's
%                             feedbackLowpassHz in differenceFeedbackAlphaSim_r_lpf
%                             (control path only; the stored fas_err is the raw
%                             error, fas_err_filtered is what the controller saw).
%                             The D term is the finite difference of the FILTERED
%                             error, so it is smoothed too -- filtering the input
%                             and filtering the P+D output are the same thing for
%                             a linear PD, and this way the derivative never sees
%                             a step it was not meant to.
%                             A separate name from the Ia arm's
%                             feedbackLowpassHz, because callers build the PD
%                             config by copying the Ia arm's struct.
%   feedbackDelay         - (optional) Delay in seconds before feedback is applied (default: 0)
%                           e.g., 0.001 = 1ms delay (1 time step)
%
% Outputs:
%   fbData - Structure containing all simulation results including:
%            .pd_signal - PD control signal computed (before delay)
%            .fas_err - Fascicle length error (raw, unfiltered)
%            .fas_err_filtered - the error the controller acted on (== fas_err
%                                when unfiltered)
%            .fas_err_vel - Fascicle length error velocity (of the filtered error)
%            .feedbackDelay - The delay that was used
%            .pdFeedbackLowpassHz - the cutoff used ([] when unfiltered)
% Same structure as differenceFeedbackAlphaSim_r_lpf.m, with PD feedback on
% fascicle length in place of Ia feedback.

tic

%% Get parameters from refData (waveforms and configuration, not state)
sarcE = refData.sarcE;
sarcC = refData.sarcC;  % Already has pCa profile from initialization
sarcB = refData.sarcB;  % Already has pCa profile from initialization

time_step = t(2) - t(1);
n_steps = length(t);

%% Extract PD gains
Kp = pdGains.Kp;
Kd = pdGains.Kd;

%% Extract normalization std values
std_position = normStd.position;
std_velocity = normStd.velocity;

%% Handle optional feedback delay parameter
if nargin < 11 || isempty(feedbackDelay)
    feedbackDelay = 0;  % Default: no delay
end
delay_steps = round(feedbackDelay / time_step);  % Convert delay to time steps

%% Optional low-pass on the fascicle-length error (control path only)
% Same first-order form and coefficient as differenceFeedbackAlphaSim_r_lpf.
% The state starts at zero, as there: the error is zero until the perturbation
% arrives, so there is no DC level to seed (unlike feedbackDrivenAlphaSim, which
% filters absolute r and has to seed with its first sample).
if isfield(perturbFbConfig,'pdFeedbackLowpassHz') && ~isempty(perturbFbConfig.pdFeedbackLowpassHz) ...
        && perturbFbConfig.pdFeedbackLowpassHz > 0
    pdFeedbackLowpassHz = perturbFbConfig.pdFeedbackLowpassHz;
    lpf_alpha = time_step / (1/(2*pi*pdFeedbackLowpassHz) + time_step);   % in (0,1]
else
    pdFeedbackLowpassHz = [];
    lpf_alpha = 1;      % passthrough: filtered == raw, bit for bit
end
err_lpf_state = 0;

%% Pre-allocate storage arrays (fresh, not copied from refData)
% Extrafusal (mtData)
mtData = struct();
mtData.t = t;
mtData.f_bound = zeros(1, n_steps);
mtData.f_overlap = zeros(1, n_steps);
mtData.cb_force = zeros(1, n_steps);
mtData.passive_force = zeros(1, n_steps);
mtData.hs_force = zeros(1, n_steps);
mtData.hs_length = zeros(1, n_steps);
mtData.cmd_length = zeros(1, n_steps);
mtData.bin_pops = zeros(81, n_steps);  % 81 bins for x_bins from -20:0.5:20
mtData.no_detached = zeros(1, n_steps);

% Bag fiber (dataB)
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

% Chain fiber (dataC)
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

% Time vector for firing rate (same as t)
r_t = t;

% Initialize r, rs, rd to zeros
r = zeros(n_steps, 1);
rs = zeros(n_steps, 1);
rd = zeros(n_steps, 1);
r1_baseline = 0;

% Store original feedforward activation (always used with weight = 1)
sarcE_feedforward_act = sarcE.act;

%% Set feedback start point
feedback_start = sineStart;

%% Create FRESH half-sarcomere objects (not persistent, not synced from refData)
% EXTRAFUSAL - create fresh with proper initialization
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

% BAG FIBER - create fresh
hsB = halfSarcWithCoopBag(sarcB.f, sarcB.g);
hsB.hs_length = sarcB.hs_length;
hsB.cmd_length = sarcB.hs_length;
hsB.power_stroke = sarcB.power_stroke;
hsB.hsl_slack = sarcB.hsl_slack;
hsB.k_passive = sarcB.k_passive;
hsB.compliance_factor = sarcB.compliance_factor;

% CHAIN FIBER - create fresh
hsC = halfSarcWithCoopChain(sarcC.f, sarcC.g);
hsC.hs_length = sarcC.hs_length;
hsC.cmd_length = sarcC.hs_length;
hsC.power_stroke = sarcC.power_stroke;
hsC.hsl_slack = sarcC.hsl_slack;
hsC.k_passive = sarcC.k_passive;
hsC.compliance_factor = sarcC.compliance_factor;

%% Delta calculation for commanded length
delta_cdlE = [0, diff(cdl)];

%% Preallocate arrays to store feedforward, feedback, and PD components
sarcE_feedforward_component = zeros(n_steps, 1);
sarcE_feedback_component = zeros(n_steps, 1);
pd_signal = zeros(n_steps, 1);
fas_err = zeros(n_steps, 1);
fas_err_filtered = zeros(n_steps, 1);
fas_err_vel = zeros(n_steps, 1);
fas_err_norm = zeros(n_steps, 1);
fas_err_vel_norm = zeros(n_steps, 1);

%% Main simulation loop - run single-step driver from i=1
for i = 1:n_steps

    if i == 1
        %% INITIALIZATION STEP (matches musTenDriver20250627 at i=1)
        % Set initial activation (feedforward only at start)
        sarcE.pCa(i) = sarcE_ActToPcaGridded(sarcE.act(i));
        hsE.pCa_perStep = sarcE.pCa(i);
        hsE.tendon_stiffness = sarcE.tendon_stiffness_vec(i);

        % Step 1: Initial force balance
        x_new = mtu_balance_forces_for_spindle20250627(hsE);
        x_adj = x_new - hsE.hs_length;
        hsE.forwardStep(0, x_adj, 0, 0, 1);

        % Step 2: Evolve kinetics (this computes f_overlap via update_filamentOverlap)
        hsE.forwardStep(time_step, 0, 0, 1, 0);

        % Step 3: Force balance again after evolution
        x_new = mtu_balance_forces_for_spindle20250627(hsE);
        x_adj = x_new - hsE.hs_length;
        hsE.forwardStep(0, x_adj, delta_cdlE(1,i), 0, 1);

        % Store extrafusal data
        mtData.f_bound(i) = sum(hsE.bin_pops);
        mtData.f_overlap(i) = hsE.f_overlap;
        mtData.cb_force(i) = hsE.cb_force;
        mtData.passive_force(i) = hsE.passive_force;
        mtData.hs_force(i) = hsE.hs_force;
        mtData.hs_length(i) = hsE.hs_length;
        mtData.cmd_length(i) = hsE.cmd_length;
        mtData.bin_pops(:,i) = hsE.bin_pops;
        mtData.no_detached(i) = hsE.no_detached;

        % Initialize intrafusal - set pCa
        hsB.pCa_perStep = sarcB.pCa(i);
        hsC.pCa_perStep = sarcC.pCa(i);

        % Intrafusal: evolve kinetics (sets f_overlap)
        hsB.forwardStep(time_step, 0, 0, 1, 0);
        hsC.forwardStep(time_step, 0, 0, 1, 0);

        % Store intrafusal data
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

        % Compute initial Ia firing rate
        Fs = dataC.hs_force(i);
        Fd = dataB.hs_force(i);
        rs(i) = max(0, Fs * 0.6);
        rd(i) = Fd * 1.1;
        rs(i) = 2 * rs(i) / (10^5);
        rd(i) = 2 * rd(i) / (10^5);
        r(i) = max(0, rs(i) + rd(i));
        r1_baseline = r(i);

        % Store feedforward component (feedback is 0 at start)
        sarcE_feedforward_component(i) = sarcE.act(i);
        sarcE_feedback_component(i) = 0;
        pd_signal(i) = 0;
        fas_err(i) = 0;
        fas_err_vel(i) = 0;

    else
        %% SUBSEQUENT STEPS (i > 1) - run single-step driver
        current_length = mtData.hs_length(i-1);

        % Feedforward contribution (always weight = 1)
        feedforward_contribution = sarcE_feedforward_act(i);

        % Apply PD feedback (if enabled and past feedback start)
        if fb_flag == 1 && i > feedback_start
            % PD FEEDBACK ENABLED

            % Compute fascicle length error (reference - current) at previous step
            % Negative sign so that positive error = current shorter than reference
            current_fas_length = mtData.hs_length(i-1);
            ref_fas_length = ref_hs_length(i-1);
            err = -(ref_fas_length - current_fas_length) / 1300;
            fas_err(i) = err;

            % Low-pass (passthrough when unfiltered). Everything downstream --
            % P term, D term, the stored normalised traces -- sees this signal.
            % (the passthrough is an assignment, not s + 1*(e - s): the latter
            % is not bit-exact in floating point and would break reproduction)
            if lpf_alpha == 1
                err_lpf_state = err;
            else
                err_lpf_state = err_lpf_state + lpf_alpha * (err - err_lpf_state);
            end
            fas_err_filtered(i) = err_lpf_state;
            err = err_lpf_state;

            % Normalize position error
            err_norm = err / std_position;
            fas_err_norm(i) = err_norm;

            % Compute velocity of error (of the filtered error)
            if i > 2
                err_vel = (fas_err_filtered(i) - fas_err_filtered(i-1)) / time_step;
            else
                err_vel = 0;
            end
            fas_err_vel(i) = err_vel;

            % Normalize velocity error
            err_vel_norm = err_vel / std_velocity;
            fas_err_vel_norm(i) = err_vel_norm;

            % Determine which PD gains to use
            if perturbFbConfig.usePerturbFeedbackGain && perturbFbConfig.perturbEnabled && ...
               any(i >= perturbFbConfig.perturbStart & i <= perturbFbConfig.perturbEnd)
                currentKp = perturbFbConfig.perturbPdGains.Kp;
                currentKd = perturbFbConfig.perturbPdGains.Kd;
            else
                currentKp = Kp;
                currentKd = Kd;
            end

            % Compute PD signal (stored for current time step)
            pd_val = currentKp * err_norm + currentKd * err_vel_norm;
            pd_signal(i) = pd_val;

            % Apply delayed feedback: use PD signal from delay_steps ago
            delayed_idx = i - delay_steps;
            if delayed_idx > 0 && delayed_idx > feedback_start
                delayed_pd_val = pd_signal(delayed_idx);
            else
                delayed_pd_val = 0;  % No feedback available yet (within delay window)
            end

            % Feedback contribution (threshold to ensure non-negative)
            feedback_contribution = max(0, delayed_pd_val);

            % Total activation = feedforward + feedback
            sarcE.act(i) = max(0, min(1, feedforward_contribution + feedback_contribution));
            sarcE.pCa(i) = sarcE_ActToPcaGridded(sarcE.act(i));

            % Store components for plotting
            sarcE_feedforward_component(i) = feedforward_contribution;
            sarcE_feedback_component(i) = feedback_contribution;
        else
            % BURN-IN / NO FEEDBACK - use feedforward only
            sarcE.act(i) = feedforward_contribution;
            sarcE.pCa(i) = sarcE_ActToPcaGridded(sarcE.act(i));

            % Store components for plotting
            sarcE_feedforward_component(i) = feedforward_contribution;
            sarcE_feedback_component(i) = 0;
            pd_signal(i) = 0;
            fas_err(i) = 0;
            fas_err_filtered(i) = 0;
            fas_err_vel(i) = 0;
        end

        % Run extrafusal simulation step using fresh hsE object
        current_cmd_length = cdl(i-1);
        [hsE] = singleTimeStepMusTenDriver20250627(...
            time_step, delta_cdlE(1,i), ...
            sarcE.pCa(i), ...
            sarcE.tendon_stiffness_vec(i), ...
            current_length, ...
            sarcE.isTendon, ...
            hsE, ...
            current_cmd_length);

        % Store extrafusal data
        mtData.f_bound(i) = sum(hsE.bin_pops);
        mtData.f_overlap(i) = hsE.f_overlap;
        mtData.cb_force(i) = hsE.cb_force;
        mtData.passive_force(i) = hsE.passive_force;
        mtData.hs_force(i) = hsE.hs_force;
        mtData.hs_length(i) = hsE.hs_length;
        mtData.cmd_length(i) = hsE.cmd_length;
        mtData.bin_pops(:,i) = hsE.bin_pops;
        mtData.no_detached(i) = hsE.no_detached;

        % Run intrafusal simulation step
        current_length_B = dataB.hs_length(i-1);
        current_length_C = dataC.hs_length(i-1);
        current_cmd_length_B = dataB.cmd_length(i-1);
        current_cmd_length_C = dataC.cmd_length(i-1);

        % Use extrafusal length change to drive intrafusal fibers
        delta_cdlI = mtData.hs_length(i) - mtData.hs_length(i-1);

        [hsB, hsC] = singleTimeStepSarcSimDriverIntrafusal20250627(...
            time_step, delta_cdlI, ...
            sarcB.pCa(i), sarcC.pCa(i), ...
            current_length_B, current_length_C, ...
            current_cmd_length_B, current_cmd_length_C, ...
            hsB, hsC);

        % Store bag fiber data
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

        % Store chain fiber data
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

        % Compute Ia firing rate
        Fs = dataC.hs_force(i);
        Fd = dataB.hs_force(i);
        Fd_minus1 = dataB.hs_force(i-1);
        Y = (Fd - Fd_minus1) / time_step;
        if Y < 0, Y = 0; end

        rs(i) = Fs * 0.6;  % Static component
        rd(i) = Fd * 1.1 + Y * 0.1;  % Dynamic component

        rs(i) = max(rs(i), 0);
        rs(i) = 2 * rs(i) / (10^5);
        rd(i) = 2 * rd(i) / (10^5);

        r(i) = rs(i) + rd(i);  % Linear sum
        r(i) = r(i) - r1_baseline;
        r(i) = max(r(i), 0.0);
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

% Store feedforward and feedback components for plotting
fbData.sarcE_feedforward_component = sarcE_feedforward_component;
fbData.sarcE_feedback_component = sarcE_feedback_component;

% Store PD-specific outputs
fbData.pd_signal = pd_signal;
fbData.fas_err = fas_err;
fbData.fas_err_filtered = fas_err_filtered;
fbData.fas_err_vel = fas_err_vel;
fbData.fas_err_norm = fas_err_norm;
fbData.fas_err_vel_norm = fas_err_vel_norm;
fbData.feedbackDelay = feedbackDelay;
fbData.delay_steps = delay_steps;
fbData.pdFeedbackLowpassHz = pdFeedbackLowpassHz;   % [] = unfiltered, so a saved run is self-describing

if isempty(pdFeedbackLowpassHz), lpTxt = 'unfiltered'; else, lpTxt = sprintf('%g Hz low-pass', pdFeedbackLowpassHz); end
fprintf('PD feedback signal computation (delay=%.1fms, %s) ', feedbackDelay*1000, lpTxt)
toc
end
