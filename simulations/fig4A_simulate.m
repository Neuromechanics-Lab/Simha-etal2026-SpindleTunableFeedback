% FIG4A_SIMULATE  Trip inside the gamma dynamic burst: time series (Figure 4A).
%
% The condition is the Figure 1E optimum (solution 7), gamma static locked to
% alpha, simulated with gamma dynamic off and with its optimized burst on (bag
% 0 to 38.5% activation, 4.5-42.0% of the cycle). The trip is centred in the
% burst. Each arm gets its own Ia gain, fitted on the same 1% L0, 3 Hz sine as
% the Figure 3 gain (samples 2500-3633, disturbance rejection), so the trip
% stays out of sample. At the Figure 1E phase this refit returns the deposited
% gains unchanged.
%
% Gains are fitted over the whole cycle even though the bag is silent for part
% of it: the bag carries state across its off phase. Mean receptor potential
% during the silent window is 0.83 with the burst against 0.58 without it, and
% the two never re-converge within a trial.
%
% Figure 4A plots the time series at tsMagnitude (0.006 L0, well below alpha
% saturation on the trip, about 0.025 L0). The script also computes 1-D cuts
% (trip magnitude at the Figure 1E phase; burst phase at 0.0125 L0, the largest
% magnitude unsaturated at every phase) and the stretch/shortening geometry
% that shades panels B-G. The cuts are not plotted; panels B-G use the full
% grid from fig4BG_phaseMagnitudeSweep.m.
%
% Magnitudes stop at 0.06 L0: at 0.10 the muscle-tendon force balance (fzero)
% has no solution at phase 0.
%
% Inputs   data/simulations/HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat
%          data/simulations/DifferenceGainOptimization_sine_20260816.mat (gamma dynamic off)
%          data/simulations/RDirectGain_gDynON_20260816.mat (gamma dynamic on)
%          data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/Figure5TripAligned_<today>.mat
%          (named with the preprint's figure number)
% Runtime  about 1 h (see README)
% Next     fig4BG_phaseMagnitudeSweep.m, then figures/plotFig4.m

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
config = getSimulationConfig(); paths = config.paths;
git_hash = getGitHash(); time_step = config.time_step;
t = 0:time_step:config.t_end;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
idealSineResults = 'HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat';
idealSineSolIdx  = 7;
rGainOffResults  = 'DifferenceGainOptimization_sine_20260816.mat';
rGainOnResults   = 'RDirectGain_gDynON_20260816.mat';
% Phase cut magnitude: 0.0125 L0 (1.23% L0), the largest at which alpha is
% unsaturated at every phase (at 0.02 it saturates at phases 37.5, 50, 62.5).
baselineMagnitude = 0.0125;
% Time series (Figure 4A): 0.006 L0 (0.59% L0), mid-range on the landscape
% magnitude axis and well below alpha saturation on the trip.
tsMagnitude       = 0.006;
sweepMagnitudes   = [0.005 0.01 0.015 0.02 0.025 0.03 0.035 0.04 0.06];   % capped at 0.06, see header
phases            = 0:12.5:87.5;      % burst onset offset from the Figure 1E value, % of cycle
gainGrid          = [0.1 0.25 0.5 0.75 1 1.5 2 3 4 6 8 10 14 20];   % gain refit: grid, then refined
fitSine           = struct('pct',1.0,'freq',3);   % gain-fitting disturbance: 1% L0 at 3 Hz
sineWindow        = [2500 3633];
pulseCycleShift   = -1;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

runDate = str2double(datestr(now,'yyyymmdd'));
outDir = paths.regenerated;
acName = sprintf('ActCurveSim%d%d.mat', config.ActCurveSimNo, config.ActCurveDate);
pA = load(fullfile(paths.model, acName));
E2A=createFineGrid(pA.pCaList,pA.fracBoundNormE); E2P=createFineGrid(pA.fracBoundNormE,pA.pCaList);
C2A=createFineGrid(pA.pCaList,pA.fracBoundNormC); C2P=createFineGrid(pA.fracBoundNormC,pA.pCaList);
B2A=createFineGrid(pA.pCaList,pA.fracBoundNormB); B2P=createFineGrid(pA.fracBoundNormB,pA.pCaList);

Coff = getIdealSineCondition(idealSineResults, idealSineSolIdx, true);
Con  = getIdealSineCondition(idealSineResults, idealSineSolIdx, false);
Coff.sarcC_phaseShift_pct = Coff.extrafusal_config.act_phaseShift_pct;
Con.sarcC_phaseShift_pct  = Con.extrafusal_config.act_phaseShift_pct;
GO = getRDifferenceGainFromOptimization(rGainOffResults, Coff.extrafusal_config, Coff.sarcC_phaseShift_pct);
GN = getRDifferenceGainFromOptimization(rGainOnResults,  Con.extrafusal_config,  Con.sarcC_phaseShift_pct);
lp = GO.feedbackLowpassHz; gOff0 = GO.rDifferenceGain; gOn0 = GN.rDifferenceGain;
hsL = Coff.extrafusal_config.hs_length; L0 = 1300;
cp = Coff.cycle_period; cyc = round(cp/time_step);
burstDur = Con.gDynOffPct - Con.gDynOnPct;
fprintf('burst %.1f-%.1f%% (dur %.1f%%) | deposited gains OFF %.4f, phasic %.4f\n', ...
    Con.gDynOnPct, Con.gDynOffPct, burstDur, gOff0, gOn0);

% OFF arm: no burst, so one reference and one gain serve every phase
sOff = mkSim(Coff,C2P,B2P,E2P,C2A,B2A);
[initOff, sineStart, cdl] = referenceAlphaSim(t, E2P, C2P, sOff);
refOff = differenceFeedbackAlphaSim_r_lpf(t, initOff, zeros(size(t)), 0, E2P, sineStart, cdl, 0, mkFb(lp,[],[]));
refOff = addAct(refOff,E2A,C2A,B2A);
[refOff.t_firing, refOff.r_IFR] = integrateAndFire_v2(refOff.r_t, refOff.r, 0);
refHsOff = refOff.mtData.hs_length;
gOffRefit = refitOnSine(gainGrid,t,initOff,refOff.r,E2P,sineStart,cdl,refHsOff,hsL,lp,fitSine,sineWindow,time_step);
fprintf('OFF sine refit %.4f vs deposited %.4f (%+.2f%%)\n', gOffRefit, gOff0, 100*(gOffRefit-gOff0)/gOff0);

% default trip geometry, for centring
pc0 = struct('enable',true,'type','pulse','magnitude',baselineMagnitude, ...
    'rampOffsetSteps',50,'pulseCycleShift',pulseCycleShift);
[~, pc0] = getRampPulsePerturbation(cdl, pc0, sineStart, cp, time_step, hsL);
pkPct0 = 100*(pc0.pulse_peak - sineStart)*time_step/cp;

% Context shared by the two builders below. MATLAB requires local functions at
% the end of a script, so they cannot capture the workspace and take this
% instead -- one struct rather than seventeen positional arguments.
P = struct('Con',Con,'burstDur',burstDur,'C2P',{C2P},'B2P',{B2P},'E2P',{E2P}, ...
    'C2A',{C2A},'B2A',{B2A},'t',t,'lp',lp,'sineStart',sineStart,'cdl',cdl, ...
    'cp',cp,'dt',time_step,'hsL',hsL,'cyc',cyc,'pkPct0',pkPct0, ...
    'pulseCycleShift',pulseCycleShift,'E2A',{E2A});

%% ================= MAGNITUDE SWEEP, at the Fig 1E phase =================
[initOn0, cdlOn0, refOn0, refHsOn0, b0On, b0Off] = phasicArm(P, 0);
gOn0refit = refitOnSine(gainGrid,t,initOn0,refOn0.r,E2P,sineStart,cdlOn0,refHsOn0,hsL,lp,fitSine,sineWindow,time_step);
fprintf('phasic sine refit at Fig 1E phase: %.4f vs deposited %.4f (%+.2f%%)\n', ...
    gOn0refit, gOn0, 100*(gOn0refit-gOn0)/gOn0);

MAG = struct('magnitude',{},'peakNo',{},'peakOff',{},'peakOn',{}, ...
             'rmseNo',{},'rmseOff',{},'rmseOn',{},'drOff',{},'drOn',{},'aOff',{},'aOn',{});
for m = sweepMagnitudes
    [cdlP,p0,p1] = tripAt(P, 0, m); w = p0:min(p1,numel(t)); fb = mkFb(lp,p0,p1);
    % A cell the force-balance solver cannot handle is recorded as missing
    % rather than aborting the sweep -- and named, so a hole is never silent.
    try
        dNo = differenceFeedbackAlphaSim_r_lpf(t, initOff, refOff.r, 0,          E2P, sineStart, cdlP, 0, fb);
        dOf = differenceFeedbackAlphaSim_r_lpf(t, initOff, refOff.r, gOffRefit,  E2P, sineStart, cdlP, 1, fb);
        dOn = differenceFeedbackAlphaSim_r_lpf(t, initOn0, refOn0.r, gOn0refit,  E2P, sineStart, cdlP, 1, fb);
    catch ME
        fprintf(2,'  magnitude %.3f L0 UNSOLVABLE (%s) -- recorded as NaN\n', m, ME.identifier);
        MAG(end+1) = struct('magnitude',m,'peakNo',NaN,'peakOff',NaN,'peakOn',NaN, ...
            'rmseNo',NaN,'rmseOff',NaN,'rmseOn',NaN,'drOff',NaN,'drOn',NaN, ...
            'aOff',NaN,'aOn',NaN); %#ok<SAGROW>
        continue
    end
    MAG(end+1) = struct('magnitude',m, ...
        'peakNo',100*max(abs(dNo.mtData.hs_length(w)-refHsOff(w)))/L0, ...
        'peakOff',100*max(abs(dOf.mtData.hs_length(w)-refHsOff(w)))/L0, ...
        'peakOn',100*max(abs(dOn.mtData.hs_length(w)-refHsOn0(w)))/L0, ...
        'rmseNo',100*rms(dNo.mtData.hs_length(w)-refHsOff(w))/L0, ...
        'rmseOff',100*rms(dOf.mtData.hs_length(w)-refHsOff(w))/L0, ...
        'rmseOn',100*rms(dOn.mtData.hs_length(w)-refHsOn0(w))/L0, ...
        'drOff',mean(dOf.r(w)-refOff.r(w)),'drOn',mean(dOn.r(w)-refOn0.r(w)), ...
        'aOff',max(dOf.sarcE.act(w)),'aOn',max(dOn.sarcE.act(w))); %#ok<SAGROW>
end
fprintf('magnitude sweep done (%d magnitudes)\n', numel(sweepMagnitudes));

%% ================= PHASE SWEEP, at the baseline magnitude =================
PH = struct('phase',{},'bOn',{},'bOff',{},'pStart',{},'pEnd',{},'gainOn_refit',{}, ...
            'peakNo',{},'peakOff',{},'peakOn_re',{},'peakOn_no',{}, ...
            'rmseNo',{},'rmseOff',{},'rmseOn_re',{},'rmseOn_no',{}, ...
            'drOff',{},'drOn_re',{},'drOn_no',{},'aOff',{},'aOn_re',{},'aOn_no',{});
for ph = phases
    [initOn, cdlOn, refOn, refHsOn, bOn, bOff] = phasicArm(P, ph);
    gRe = refitOnSine(gainGrid,t,initOn,refOn.r,E2P,sineStart,cdlOn,refHsOn,hsL,lp,fitSine,sineWindow,time_step);
    [cdlP,p0,p1,s0,s1] = tripAt(P, ph, baselineMagnitude);
    w = p0:min(p1,numel(t)); fb = mkFb(lp,p0,p1);
    dNo = differenceFeedbackAlphaSim_r_lpf(t, initOff, refOff.r, 0,         E2P, sineStart, cdlP, 0, fb);
    dOf = differenceFeedbackAlphaSim_r_lpf(t, initOff, refOff.r, gOffRefit, E2P, sineStart, cdlP, 1, fb);
    dRe = differenceFeedbackAlphaSim_r_lpf(t, initOn,  refOn.r,  gRe,       E2P, sineStart, cdlP, 1, fb);
    dNr = differenceFeedbackAlphaSim_r_lpf(t, initOn,  refOn.r,  gOn0,      E2P, sineStart, cdlP, 1, fb);
    PH(end+1) = struct('phase',ph,'bOn',bOn,'bOff',bOff,'pStart',s0,'pEnd',s1, ...
        'gainOn_refit',gRe, ...
        'peakNo',100*max(abs(dNo.mtData.hs_length(w)-refHsOff(w)))/L0, ...
        'peakOff',100*max(abs(dOf.mtData.hs_length(w)-refHsOff(w)))/L0, ...
        'peakOn_re',100*max(abs(dRe.mtData.hs_length(w)-refHsOn(w)))/L0, ...
        'peakOn_no',100*max(abs(dNr.mtData.hs_length(w)-refHsOn(w)))/L0, ...
        'rmseNo',100*rms(dNo.mtData.hs_length(w)-refHsOff(w))/L0, ...
        'rmseOff',100*rms(dOf.mtData.hs_length(w)-refHsOff(w))/L0, ...
        'rmseOn_re',100*rms(dRe.mtData.hs_length(w)-refHsOn(w))/L0, ...
        'rmseOn_no',100*rms(dNr.mtData.hs_length(w)-refHsOn(w))/L0, ...
        'drOff',mean(dOf.r(w)-refOff.r(w)),'drOn_re',mean(dRe.r(w)-refOn.r(w)), ...
        'drOn_no',mean(dNr.r(w)-refOn.r(w)), ...
        'aOff',max(dOf.sarcE.act(w)),'aOn_re',max(dRe.sarcE.act(w)), ...
        'aOn_no',max(dNr.sarcE.act(w))); %#ok<SAGROW>
    fprintf('  phase %5.1f%% (burst %.1f-%.1f%%, trip %.1f-%.1f%%) gain %.3f\n', ph,bOn,bOff,s0,s1,gRe);
end

%% ================= TIME SERIES, Fig 1E phase, tsMagnitude ==========
[cdlP,p0,p1,s0,s1] = tripAt(P, 0, tsMagnitude); w=p0:min(p1,numel(t)); fb=mkFb(lp,p0,p1);
TS = struct();
TS.cdl = cdl; TS.cdl_perturbed = cdlP; TS.p0=p0; TS.p1=p1; TS.pStart=s0; TS.pEnd=s1;
TS.bOn=b0On; TS.bOff=b0Off; TS.sineStart=sineStart;
TS.refOff = slim(refOff); TS.refOn = slim(refOn0);
d = differenceFeedbackAlphaSim_r_lpf(t, initOff, refOff.r, 0, E2P, sineStart, cdlP, 0, fb);
TS.noFb = slim(fin(d,E2A,C2A,B2A));
d = differenceFeedbackAlphaSim_r_lpf(t, initOff, refOff.r, gOffRefit, E2P, sineStart, cdlP, 1, fb);
TS.off  = slim(fin(d,E2A,C2A,B2A));
d = differenceFeedbackAlphaSim_r_lpf(t, initOn0, refOn0.r, gOn0refit, E2P, sineStart, cdlP, 1, fb);
TS.on   = slim(fin(d,E2A,C2A,B2A));

%% ---- report ----
fprintf('\n===== MAGNITUDE sweep, Fig 1E phase (trip %.1f-%.1f%%) =====\n', s0, s1);
fprintf('%-8s | %7s %7s %7s | %8s %8s | %8s %8s | %s\n','mag%L0','noFb','OFF','ON','OFF rej','ON rej','dr OFF','dr ON','alpha OFF/ON');
for q = MAG
    fprintf('%-8.3f | %7.3f %7.3f %7.3f | %7.1f%% %7.1f%% | %8.4f %8.4f | %.2f %.2f%s\n', ...
        100*q.magnitude*hsL/L0, q.peakNo,q.peakOff,q.peakOn, ...
        100*(1-q.peakOff/q.peakNo),100*(1-q.peakOn/q.peakNo),q.drOff,q.drOn,q.aOff,q.aOn, ...
        ternS(q.aOff>=0.999||q.aOn>=0.999,'  *',''));
end
fprintf('\n===== PHASE sweep, magnitude %.3f L0 =====\n', baselineMagnitude);
fprintf('%-7s %-13s | %7s %7s %8s %8s | %8s %8s | %s\n','phase%','trip','noFb','OFF','ON refit','ON ship','OFF rej','ONre rej','gain / alpha');
for q = PH
    fprintf('%-7.1f %5.1f-%5.1f%% | %7.3f %7.3f %8.3f %8.3f | %7.1f%% %7.1f%% | %.3f  %.2f/%.2f\n', ...
        q.phase,q.pStart,q.pEnd,q.peakNo,q.peakOff,q.peakOn_re,q.peakOn_no, ...
        100*(1-q.peakOff/q.peakNo),100*(1-q.peakOn_re/q.peakNo),q.gainOn_refit,q.aOff,q.aOn_re);
end

% MTU geometry, for shading stretch vs shortening on the phase axis.
% Computed from cdl, not assumed: the MTU PEAKS at ~25% of the cycle and troughs
% at ~75%, so lengthening runs 75% -> 25% (through zero) and shortening 25% ->
% 75%. The trip centre sits at burstOnset + burstDur/2 relative to the cycle, so
% a phase-axis offset maps to a trip centre of mod(offset + gDynOnPct + dur/2).
cycOne = sineStart + (0:round(cp/time_step)-1);
segOne = cdl(cycOne); phOne = 100*(0:numel(cycOne)-1)/numel(cycOne);
[~,ipk] = max(segOne); [~,itr] = min(segOne);
GEO = struct('mtuPeakPct',phOne(ipk),'mtuTroughPct',phOne(itr), ...
             'tripCentreOffsetPct', Con.gDynOnPct + burstDur/2);
% phase-axis intervals where the TRIP CENTRE falls in shortening (peak->trough)
lo = mod(GEO.mtuPeakPct   - GEO.tripCentreOffsetPct, 100);
hi = mod(GEO.mtuTroughPct - GEO.tripCentreOffsetPct, 100);
GEO.shorteningFrom = lo; GEO.shorteningTo = hi;
fprintf('MTU peak %.1f%%, trough %.1f%% | on the phase axis, shortening spans %.2f-%.2f%%\n', ...
    GEO.mtuPeakPct, GEO.mtuTroughPct, lo, hi);

f5 = struct('MAG',MAG,'PH',PH,'TS',TS,'GEO',GEO,'t',t,'L0',L0,'hsL',hsL,'cycle_period',cp, ...
  'time_step',time_step,'sineStart',sineStart,'phases',phases,'sweepMagnitudes',sweepMagnitudes, ...
  'baselineMagnitude',baselineMagnitude,'tsMagnitude',tsMagnitude, ...
  'burstDur',burstDur,'gainOff_ship',gOff0, ...
  'gainOff_refit',gOffRefit,'gainOn_ship',gOn0,'gainOn_refit0',gOn0refit, ...
  'feedbackLowpassHz',lp,'Coff',Coff,'Con',Con,'sarcC_pCaToAct',C2A,'sarcB_pCaToAct',B2A, ...
  'git_hash',git_hash,'date',runDate,'ActCurve',acName);
outFile = fullfile(outDir, sprintf('Figure5TripAligned_%d.mat', runDate));
save(outFile,'f5','-v7.3'); fprintf('\nSaved %s\n', outFile);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [initOn, cdlOn, refOn, refHsOn, bOn, bOff] = phasicArm(P, ph)
% Phasic arm at a burst rotated by ph. Duration and magnitude are untouched.
    bOn  = mod(P.Con.gDynOnPct + ph, 100); bOff = mod(bOn + P.burstDur, 100);
    Cp = P.Con; Cp.gDynOnPct = bOn; Cp.gDynOffPct = bOff;
    sOn = mkSim(Cp,P.C2P,P.B2P,P.E2P,P.C2A,P.B2A);
    [initOn, ~, cdlOn] = referenceAlphaSim(P.t, P.E2P, P.C2P, sOn);
    refOn = differenceFeedbackAlphaSim_r_lpf(P.t, initOn, zeros(size(P.t)), 0, ...
        P.E2P, P.sineStart, cdlOn, 0, mkFb(P.lp,[],[]));
    refOn = addAct(refOn,P.E2A,P.C2A,P.B2A);
    [refOn.t_firing, refOn.r_IFR] = integrateAndFire_v2(refOn.r_t, refOn.r, 0);
    refHsOn = refOn.mtData.hs_length;
end

function [cdlP,p0,p1,s0,s1] = tripAt(P, ph, mag)
% Trip centred in the burst for that phase.
    tgt = mod(P.Con.gDynOnPct + ph, 100) + P.burstDur/2;
    shift = round((tgt - P.pkPct0)/100*P.cyc);
    pc = struct('enable',true,'type','pulse','magnitude',mag, ...
        'rampOffsetSteps',50,'pulseCycleShift',P.pulseCycleShift);
    [cdlP, pc] = getRampPulsePerturbation(P.cdl, pc, P.sineStart+shift, P.cp, P.dt, P.hsL);
    p0 = pc.pulse_start; p1 = pc.pulse_end;
    s0 = mod(100*(p0-P.sineStart)*P.dt/P.cp,100); s1 = mod(100*(p1-P.sineStart)*P.dt/P.cp,100);
end

function g = refitOnSine(grid,t,init,refR,E2P,ss,cdl,refHs,hsL,lp,fitSine,sineWindow,dt)
    cdlFit = cdl; idx = sineWindow(1):min(sineWindow(2),numel(t));
    tp = (idx-sineWindow(1))*dt;
    cdlFit(idx) = cdlFit(idx) + (fitSine.pct/100)*hsL*sin(2*pi*fitSine.freq*tp);
    fbF = mkFb(lp,sineWindow(1),sineWindow(2)); w = idx;
    c = arrayfun(@(gn) cost1(gn,t,init,refR,E2P,ss,cdlFit,fbF,w,refHs), grid);
    [~,i]=min(c); lo=grid(max(1,i-1)); hi=grid(min(numel(grid),i+1));
    g = fminbnd(@(gn) cost1(gn,t,init,refR,E2P,ss,cdlFit,fbF,w,refHs), lo, hi, optimset('TolX',5e-3));
end
function c = cost1(gn,t,init,refR,E2P,ss,cdlP,fb,w,refHs)
    d = differenceFeedbackAlphaSim_r_lpf(t, init, refR, gn, E2P, ss, cdlP, 1, fb);
    c = sqrt(mean((d.mtData.hs_length(w)-refHs(w)).^2));
end
function s = mkSim(C,C2P,B2P,E2P,C2A,B2A)
    s = struct('extrafusal',C.extrafusal_config, ...
        'sarcC_initial_pCa',C2P(C.sarcC_initial_act/100), ...
        'sarcC_activating_pCa',C2P(C.sarcC_activating_act/100), ...
        'sarcC_phaseShift_pct',C.sarcC_phaseShift_pct, ...
        'sarcB_initial_pCa',B2P(C.sarcB_initial_act/100), ...
        'sarcB_activating_pCa',B2P(C.sarcB_activating_act/100), ...
        'gDynOnPct',C.gDynOnPct,'gDynOffPct',C.gDynOffPct, ...
        'cycle_period',C.cycle_period,'act_freq',C.act_freq, ...
        'sarcE_ActToPcaGridded',E2P,'sarcC_ActToPcaGridded',C2P, ...
        'sarcC_pCaToActGridded',C2A,'sarcB_pCaToActGridded',B2A);
end
function fb = mkFb(lp,a,b)
    fb = struct('usePerturbFeedbackGain',false,'perturbRDifferenceGain',0, ...
        'perturbEnabled',~isempty(a),'perturbStart',a,'perturbEnd',b,'feedbackLowpassHz',lp);
end
function D = addAct(D,gE,gC,gB)
    D.sarcE.actToPlot=gE(D.sarcE.pCa); D.sarcC.actToPlot=gC(D.sarcC.pCa); D.sarcB.actToPlot=gB(D.sarcB.pCa);
end
function D = fin(D,gE,gC,gB)
    D = addAct(D,gE,gC,gB);
    [D.t_firing, D.r_IFR] = integrateAndFire_v2(D.r_t, D.r, 0);
end
function s = slim(d)
% everything the 8-row time-series panel needs; bin_pops dropped
    s = struct('hs_length',d.mtData.hs_length,'act',d.sarcE.actToPlot, ...
        'gStat',d.sarcC.actToPlot,'gDyn',d.sarcB.actToPlot, ...
        'r',d.r,'r_t',d.r_t,'t_firing',[],'r_IFR',[],'fb',[]);
    if isfield(d,'t_firing'), s.t_firing=d.t_firing; end
    if isfield(d,'r_IFR'),    s.r_IFR=d.r_IFR; end
    if isfield(d,'sarcE_feedback_component'), s.fb=d.sarcE_feedback_component; end
end
function v = ternS(c,a,b), if c, v=a; else, v=b; end, end
