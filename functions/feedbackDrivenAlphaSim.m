function [fbData] = feedbackDrivenAlphaSim(t, refData, feedbackWeight, feedforwardWeight, sarcE_ActToPcaGridded, sineStart, cdl, fb_flag, useReference, perturbFbConfig)
% FEEDBACKDRIVENALPHASIM Simulate feedback-driven alpha motor neuron activation
%
% This function simulates the Ia afferent feedback control of alpha motor
% neuron activation. It can operate in two modes:
%   1. Reference mode (useReference=true): Compare Ia to reference (efference copy)
%   2. Direct mode (useReference=false): All Ia firing drives alpha directly
%
% IMPORTANT: This function expects:
%   - refData.sarcC.pCa and refData.sarcB.pCa to already contain the gamma
%     static and gamma dynamic activation profiles (set up by referenceAlphaSim
%     or initializeFeedbackSimulation)
%   - cdl to already have any perturbations applied (handled in main script)
%
% This function runs its own simulation from t=0 using the single-step driver,
% ensuring consistent results whether or not a reference simulation was run.
% Feedback is disabled during the initial burn-in period to allow force
% balance to stabilize.
%
% Inputs:
%   t                     - Time vector
%   refData               - Reference/baseline simulation data containing:
%                           .sarcE, .sarcC, .sarcB - sarcomere parameters and pCa profiles
%                           .r - reference Ia for comparison (if useReference=true)
%   feedbackWeight        - Feedback gain (scales Ia feedback contribution)
%   feedforwardWeight     - Feedforward gain (scales feedforward alpha contribution)
%                           Total alpha = feedforwardWeight * feedforward + feedbackWeight * feedback
%                           Set feedforwardWeight=0 for pure feedback
%                           Set feedbackWeight=0 for pure feedforward
%   sarcE_ActToPcaGridded - Gridded interpolant for activation to pCa
%   sineStart             - Index where sinusoidal motion begins
%   cdl                   - Commanded length profile (perturbations already applied)
%   fb_flag               - 0 = no feedback, 1 = feedback enabled
%   useReference          - true = compare to reference Ia, false = direct Ia mode
%   perturbFbConfig       - struct with perturbation feedback settings:
%                           .usePerturbFeedbackGain - use different gain during perturbation
%                           .perturbFeedbackWeight - feedback gain during perturbation
%                           .perturbStart - index(es) where perturbation starts (scalar for ramp, array for pulse)
%                           .perturbEnd - index(es) where perturbation ends (scalar for ramp, array for pulse)
%                           .perturbEnabled - whether perturbation is enabled
%                           .feedbackLowpassHz - (optional) cutoff (Hz) for a
%                             causal 1st-order low-pass on the Ia signal that
%                             drives feedback. [] / absent / <=0 = no filtering,
%                             no filtering.
%                             Matches differenceFeedbackAlphaSim_r_lpf: only the
%                             CONTROL path is filtered, the raw r and the plotted
%                             Ia are untouched. The filter state is initialised
%                             to the first sample it sees rather than to zero,
%                             because this path feeds back ABSOLUTE r (which has
%                             a large DC level) rather than an r-difference --
%                             starting from zero would inject a spurious ramp
%                             over the first few time constants.
%
% Outputs:
%   fbData - Structure containing all simulation results
% Updated February 2026 - simplified inputs, added feedforwardWeight
% Updated March 2026 - Option B: run from scratch with burn-in period

tic

%% Get parameters from refData (waveforms and configuration, not state)
sarcE = refData.sarcE;
sarcC = refData.sarcC;  % Already has pCa profile from initialization
sarcB = refData.sarcB;  % Already has pCa profile from initialization

time_step = t(2) - t(1);
n_steps = length(t);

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

% Store original feedforward activation (before feedback modifies it)
sarcE_feedforward_act = sarcE.act;

%% Set up reference Ia signal based on mode
if useReference
    % Reference mode: compare Ia to reference (efference copy)
    r_reference = refData.r - refData.r(1);
    r_reference = max(0.0, r_reference);
else
    % Direct mode: all Ia drives alpha (no reference to compare against)
    r_reference = zeros(n_steps, 1);
end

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
prev_error_signal = 0;

%% Optional low-pass on the Ia signal that drives feedback (control path only)
if isfield(perturbFbConfig,'feedbackLowpassHz') && ~isempty(perturbFbConfig.feedbackLowpassHz) ...
        && perturbFbConfig.feedbackLowpassHz > 0
    lpf_alpha = time_step / (1/(2*pi*perturbFbConfig.feedbackLowpassHz) + time_step);
else
    lpf_alpha = 1;      % passthrough
end
r_lpf_state = NaN;                       % NaN = not yet seeded
r_feedback_filtered = zeros(n_steps, 1); % what the controller actually saw

%% Preallocate arrays to store feedforward and feedback components
sarcE_feedforward_component = zeros(n_steps, 1);
sarcE_feedback_component = zeros(n_steps, 1);

%% Main simulation loop - run single-step driver from i=1
for i = 1:n_steps

    if i == 1
        %% INITIALIZATION STEP (matches musTenDriver20250627 at i=1)
        % Set initial activation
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
        rs(i) = max(0, Fs * 0.5);
        rd(i) = Fd * 0.4;
        rs(i) = 2 * rs(i) / (10^5);
        rd(i) = 2 * rd(i) / (10^5);
        r(i) = max(0, rs(i) + rd(i));
        r1_baseline = r(i);

        % Store feedforward component
        sarcE_feedforward_component(i) = sarcE.act(i);
        sarcE_feedback_component(i) = 0;

    else
        %% SUBSEQUENT STEPS (i > 1) - run single-step driver
        current_length = mtData.hs_length(i-1);

        % Apply feedback (if enabled and past feedback start)
        % During burn-in period (before feedback_start), use feedforward only
        if fb_flag == 1 && i > feedback_start
            % FEEDBACK ENABLED - combine feedforward and feedback
            prev_r = r(i-1);

            % Error signal = absolute Ia firing, optionally low-passed. Seed the
            % filter with the first sample so the DC level does not have to be
            % charged up from zero.
            if isnan(r_lpf_state), r_lpf_state = prev_r; end
            r_lpf_state = r_lpf_state + lpf_alpha * (prev_r - r_lpf_state);
            r_feedback_filtered(i) = r_lpf_state;
            raw_error_signal = r_lpf_state;

            thresholded_error_signal = raw_error_signal;

            % Determine which feedback weight to use
            % Use different gain during perturbation period if enabled
            % Works for both scalar (ramp) and array (pulse) perturbStart/perturbEnd
            if perturbFbConfig.usePerturbFeedbackGain && perturbFbConfig.perturbEnabled && ...
               any(i >= perturbFbConfig.perturbStart & i <= perturbFbConfig.perturbEnd)
                currentFeedbackWeight = perturbFbConfig.perturbFeedbackWeight;
            else
                currentFeedbackWeight = feedbackWeight;
            end

            weighted_error_signal = currentFeedbackWeight * thresholded_error_signal;

            % Rate limit error signal
            max_error_change = 10000;
            error_change = weighted_error_signal - prev_error_signal;
            error_change = max(-max_error_change, min(max_error_change, error_change));

            error_signal = max(0, weighted_error_signal);
%             error_signal = max(0, prev_error_signal + error_change);
            prev_error_signal = error_signal;

            % Combine feedforward and feedback contributions
            feedforward_contribution = feedforwardWeight * sarcE_feedforward_act(i);
            feedback_contribution = error_signal;
            sarcE.act(i) = max(0, min(1, feedforward_contribution + feedback_contribution));
            sarcE.pCa(i) = sarcE_ActToPcaGridded(sarcE.act(i));

            % Store components for plotting
            sarcE_feedforward_component(i) = feedforward_contribution;
            sarcE_feedback_component(i) = feedback_contribution;
        else
            % BURN-IN / NO FEEDBACK - use feedforward only
            % This allows force balance to stabilize before feedback kicks in
            if fb_flag == 1
                % Feedback will be enabled later, use full feedforward activation
                feedforward_contribution = sarcE_feedforward_act(i);
            else
                % No feedback mode: apply feedforward weight
                feedforward_contribution = feedforwardWeight * sarcE_feedforward_act(i);
            end
            sarcE.act(i) = feedforward_contribution;
            sarcE.pCa(i) = sarcE_ActToPcaGridded(sarcE.act(i));

            % Store components for plotting
            sarcE_feedforward_component(i) = feedforward_contribution;
            sarcE_feedback_component(i) = 0;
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

        rs(i) = Fs * 0.5;  % Static component
        rd(i) = Fd * 0.4 + Y * 0.005;  % Dynamic component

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
% the Ia signal the controller actually saw (== r when unfiltered), plus the
% cutoff used, so a saved run is self-describing
fbData.r_feedback_filtered = r_feedback_filtered;
fbData.feedbackLowpassHz = getFieldOrEmpty(perturbFbConfig,'feedbackLowpassHz');

fprintf('feedback signal computation ')
toc
end

function v = getFieldOrEmpty(S, fn)
    if isfield(S, fn), v = S.(fn); else, v = []; end
end
