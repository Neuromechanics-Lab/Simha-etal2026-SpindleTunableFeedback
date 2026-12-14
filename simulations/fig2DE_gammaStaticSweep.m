% FIG2DE_GAMMASTATICSWEEP  Sweep gamma static phase and magnitude (Figure 2 D-E).
%
% Runs the Figure 2 condition (1.5 Hz, 1% L0 muscle-tendon sinusoid at 1280 nm;
% alpha antiphase, 5-65% activation; gamma dynamic off) over a grid of gamma
% static drives: phase shift -50..50% of the cycle (11 values) by activating
% level 25..60% around a fixed 25% baseline (16 values), i.e. peak-to-peak
% swing 0..70% activation. 176 simulations; the full traces of each are saved.
% figures/plotFig2.m derives the two plotted metrics (Ia peak-to-peak and the
% location of peak Ia) from them.
%
% INTRAFUSAL START LENGTH. The published panels were simulated before a
% correction to the model setup: the intrafusal fibres started at the model's
% default 1250 nm rather than at the 1280 nm of the fascicle they sit in.
% Every other figure uses the corrected (1280 nm) start. intrafusalStart below
% selects which one to run:
%   'published' (default) 1250 nm. Reproduces the deposited
%                GammaStaticSweepResults_20260401.mat: identical Ia firing,
%                receptor potential within 3e-7.
%   'matched'    1280 nm, as in the rest of the paper. The surfaces keep their
%                shape: Ia peak-to-peak changes by 2.7 spikes/s on average
%                (4%; correlation with the published surface 0.990), and the
%                location of peak Ia by 2% of the cycle on average.
%
% Input    data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/GammaStaticSweepResults_<today>.mat ('published')
%          data/regenerated/GammaStaticSweepResults_matchedStart_<today>.mat ('matched')
% Runtime  about 35 min (see README)
% Next     figures/plotFig2.m (set sweepFile there to plot a new run)

clear
close all

%% Setup paths and configuration
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig();
paths = config.paths;
git_hash = getGitHash();

% Timing parameters
time_step = config.time_step;
t = 0:time_step:config.t_end;

%% Settings (manuscript values)
intrafusalStart = 'published';   % 'published' (1250 nm) or 'matched' (1280 nm); see header
assert(any(strcmp(intrafusalStart, {'published','matched'})), 'intrafusalStart must be ''published'' or ''matched''');

date = str2double(datestr(now, 'yyyymmdd'));

% Gamma static sweep parameters
sarcC_activating_act_values = [25, 27.5, 30, 32.5, 35, 37.5, 38.5, 40, 42.5, 45, 47.5, 50, 52.5, 55, 57.5, 60];
sarcC_phaseShift_pct_values = [-50, -40, -30,-20 ,-10, 0, 10, 20, 30, 40, 50];

% Fixed parameters
sarcC_initial_act = 25;  % gamma static baseline, % activation
gDynOnPct = 0;
gDynOffPct = 0;
sarcB_initial_act = 0;
sarcB_activating_act = 0;

%% Muscle-tendon length and alpha drive (as in Figure 2 A-C)
extrafusal_config = struct();
extrafusal_config.mtu_amplitude_pct = 1;
extrafusal_config.mtu_freq = 1.5;
extrafusal_config.hs_length = 1280;

cycle_period = 1 / extrafusal_config.mtu_freq;
act_freq = extrafusal_config.mtu_freq;

extrafusal_config.initial_act = 35;
extrafusal_config.activating_act = 65;
extrafusal_config.act_freq = act_freq;
extrafusal_config.act_phaseShift_pct = 50;

%% Activation curve

fprintf('Loading activation curve data...\n');
pCatoAct = load(fullfile(paths.model, ...
    sprintf('ActCurveSim%d%d.mat', config.ActCurveSimNo, config.ActCurveDate)));

% Create gridded interpolants
sarcC_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormC);
sarcC_ActToPcaGridded = createFineGrid(pCatoAct.fracBoundNormC, pCatoAct.pCaList);
sarcB_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormB);
sarcB_ActToPcaGridded = createFineGrid(pCatoAct.fracBoundNormB, pCatoAct.pCaList);
sarcE_pCaToActGridded = createFineGrid(pCatoAct.pCaList, pCatoAct.fracBoundNormE);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% RUN SWEEP
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

nActivating = length(sarcC_activating_act_values);
nPhaseShift = length(sarcC_phaseShift_pct_values);
nTotal = nActivating * nPhaseShift;

fprintf('\n=== Starting Gamma Static Parameter Sweep ===\n');
fprintf('sarcC_activating_act values: %s\n', mat2str(sarcC_activating_act_values));
fprintf('sarcC_phaseShift_pct values: %s\n', mat2str(sarcC_phaseShift_pct_values));
fprintf('Total simulations: %d\n\n', nTotal);

% Pre-allocate storage
sweepResults = struct();
sweepResults.sarcC_activating_act_values = sarcC_activating_act_values;
sweepResults.sarcC_phaseShift_pct_values = sarcC_phaseShift_pct_values;
sweepResults.sarcC_initial_act = sarcC_initial_act;
sweepResults.extrafusal_config = extrafusal_config;
sweepResults.cycle_period = cycle_period;
sweepResults.t = t;
sweepResults.simData = cell(nActivating, nPhaseShift);

% Convert fixed gamma dynamic parameters to pCa
sarcB_initial_pCa = sarcB_ActToPcaGridded(sarcB_initial_act / 100);
sarcB_activating_pCa = sarcB_ActToPcaGridded(sarcB_activating_act / 100);

% Convert fixed gamma static initial activation to pCa
sarcC_initial_pCa = sarcC_ActToPcaGridded(sarcC_initial_act / 100);

totalStartTime = tic;
simCount = 0;

for aIdx = 1:nActivating
    for pIdx = 1:nPhaseShift
        simCount = simCount + 1;

        sarcC_activating_act = sarcC_activating_act_values(aIdx);
        sarcC_phaseShift_pct = sarcC_phaseShift_pct_values(pIdx);

        fprintf('Simulation %d/%d: activating_act=%.1f, phaseShift_pct=%.1f\n', ...
            simCount, nTotal, sarcC_activating_act, sarcC_phaseShift_pct);

        simStart = tic;

        % Convert gamma static activating to pCa
        sarcC_activating_pCa = sarcC_ActToPcaGridded(sarcC_activating_act / 100);

        % Get extrafusal dynamics
        [sineStart, MTUfreq, ~, hsE, mtData, sarcE] = getExtrafusalConfigurable(t, pCatoAct, extrafusal_config);

        % Get default intrafusal properties
        sarcB = getDefaultSarcB();
        sarcC = getDefaultSarcC();

        % Apply gamma dynamic configuration (all zeros)
        sarcB.initial_pCa = sarcB_initial_pCa;
        sarcB.activating_pCa = sarcB_activating_pCa;

        % Apply gamma static configuration
        sarcC.initial_pCa = sarcC_initial_pCa;
        sarcC.activating_pCa = sarcC_activating_pCa;
        sarcC.act_phaseShift_s = (sarcC_phaseShift_pct / 100) * cycle_period;
        sarcC.act_phaseShift_pct = sarcC_phaseShift_pct;

        % Generate intrafusal activation waveforms
        [sarcC, sarcB] = getIntrafusal_pCa_IdealSine(t, sineStart, act_freq, sarcC, sarcB, ...
            gDynOnPct, gDynOffPct, sarcC_pCaToActGridded, sarcC_ActToPcaGridded, cycle_period);

        % Run spindle simulation
        [r_t, hsL, mL, r, rs, rd, hsB, dataB, hsC, dataC] = runSpindleSimForGammaFwdSim(t, sarcC, sarcB, mtData, ...
            strcmp(intrafusalStart, 'matched'));

        % Convert to firing rate
        [t_firing, r_IFR] = integrateAndFire_v2(r_t, r, 1);

        % Convert pCa to activation for storage
        sarcE.actToPlot = sarcE_pCaToActGridded(sarcE.pCa);
        sarcC.actToPlot = sarcC_pCaToActGridded(sarcC.pCa);
        sarcB.actToPlot = sarcB_pCaToActGridded(sarcB.pCa);

        % Store results
        simData = struct();
        simData.sarcC_activating_act = sarcC_activating_act;
        simData.sarcC_phaseShift_pct = sarcC_phaseShift_pct;
        simData.sineStart = sineStart;
        simData.MTUfreq = MTUfreq;

        % Store fiber results
        simData.sarcE = sarcE;
        simData.sarcB = sarcB;
        simData.sarcC = sarcC;
        simData.mtData = mtData;

        % Store spindle results
        simData.r_t = r_t;
        simData.hsL = hsL;
        simData.mL = mL;
        simData.r = r;
        simData.rs = rs;
        simData.rd = rd;
        simData.t_firing = t_firing;
        simData.r_IFR = r_IFR;

        simData.simTime = toc(simStart);

        sweepResults.simData{aIdx, pIdx} = simData;

        fprintf('  Completed in %.1f seconds\n', simData.simTime);
    end
end

totalTime = toc(totalStartTime);
fprintf('\n=== Sweep Complete ===\n');
fprintf('Total time: %.1f seconds (%.1f minutes)\n', totalTime, totalTime/60);

% Add metadata
sweepResults.totalTime = totalTime;
sweepResults.date = date;
sweepResults.git_hash = git_hash;
sweepResults.gDynOnPct = gDynOnPct;
sweepResults.gDynOffPct = gDynOffPct;
sweepResults.sarcB_initial_act = sarcB_initial_act;
sweepResults.sarcB_activating_act = sarcB_activating_act;
sweepResults.intrafusalStart = intrafusalStart;

% Save results
if strcmp(intrafusalStart, 'matched'), tag = 'matchedStart_'; else, tag = ''; end
outputFile = fullfile(paths.regenerated, sprintf('GammaStaticSweepResults_%s%d.mat', tag, date));
save(outputFile, 'sweepResults', '-v7.3');
fprintf('Results saved to: %s\n', outputFile);

fprintf('\n=== Done! ===\n');
