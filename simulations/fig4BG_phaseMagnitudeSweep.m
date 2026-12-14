% FIG4BG_PHASEMAGNITUDESWEEP  Trip phase x magnitude landscapes (Figure 4 B-G).
%
% Same condition, trip and gain fitting as fig4A_simulate.m, over the full
% grid of gamma dynamic burst phase (8 values, 0-87.5% of the cycle) by trip
% magnitude (5 values, 0.25-1.23% L0). At each phase the burst is rotated with
% its duration and level unchanged, the trip is centred in it, and the gamma
% dynamic arm's Ia gain is refitted on the sine for that phase. Every metric is
% stored per cell: peak fascicle error and mean change in receptor potential
% for the no-feedback, gamma dynamic off and gamma dynamic on arms, and peak
% alpha (to flag saturation).
%
% Magnitudes stop below the alpha saturation floor: saturation binds first at
% phases 50 and 62.5% (from 1.48% L0), and a saturated cell is not a control
% result.
%
% The script also prints a two-way decomposition of each landscape (phase
% effect + magnitude effect + interaction), over all cells and over
% unsaturated cells only. That decomposition is not in the manuscript.
%
% Inputs   data/simulations/HybridOptResultsSim1_IdealSine_grid_rPotential_20260814.mat
%          data/simulations/DifferenceGainOptimization_sine_20260816.mat
%          data/simulations/RDirectGain_gDynON_20260816.mat
%          data/model/ActCurveSim1<date>.mat
% Output   data/regenerated/PhaseMagnitudeSurface_gDyn_<today>.mat
% Runtime  about 1 h (see README)
% Next     figures/plotFig4.m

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
% Capped below the alpha saturation floor (see header)
magnitudes = [0.0025 0.005 0.0075 0.01 0.0125];   % 0.25-1.23% L0
phases     = 0:12.5:87.5;
gainGrid   = [0.1 0.25 0.5 0.75 1 1.5 2 3 4 6 8 10 14 20];
fitSine    = struct('pct',1.0,'freq',3);
sineWindow = [2500 3633];
pulseCycleShift = -1;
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
GN = getRDifferenceGainFromOptimization(rGainOnResults, Con.extrafusal_config, Con.sarcC_phaseShift_pct);
lp = GO.feedbackLowpassHz; gOff0 = GO.rDifferenceGain; gOn0 = GN.rDifferenceGain;
hsL = Coff.extrafusal_config.hs_length; L0 = 1300;
cp = Coff.cycle_period; cyc = round(cp/time_step); burstDur = Con.gDynOffPct - Con.gDynOnPct;

sOff = mkSim(Coff,C2P,B2P,E2P,C2A,B2A);
[initOff, sineStart, cdl] = referenceAlphaSim(t, E2P, C2P, sOff);
refOff = differenceFeedbackAlphaSim_r_lpf(t, initOff, zeros(size(t)), 0, E2P, sineStart, cdl, 0, mkFb(lp,[],[]));
refHsOff = refOff.mtData.hs_length;
gOffRefit = refitOnSine(gainGrid,t,initOff,refOff.r,E2P,sineStart,cdl,refHsOff,hsL,lp,fitSine,sineWindow,time_step);

pc0 = struct('enable',true,'type','pulse','magnitude',0.02,'rampOffsetSteps',50,'pulseCycleShift',pulseCycleShift);
[~, pc0] = getRampPulsePerturbation(cdl, pc0, sineStart, cp, time_step, hsL);
pkPct0 = 100*(pc0.pulse_peak - sineStart)*time_step/cp;
P = struct('Con',Con,'burstDur',burstDur,'C2P',{C2P},'B2P',{B2P},'E2P',{E2P}, ...
    'C2A',{C2A},'B2A',{B2A},'t',t,'lp',lp,'sineStart',sineStart,'cdl',cdl, ...
    'cp',cp,'dt',time_step,'hsL',hsL,'cyc',cyc,'pkPct0',pkPct0,'pulseCycleShift',pulseCycleShift);

nP = numel(phases); nM = numel(magnitudes);
% Every metric is stored per cell.
Roff = nan(nP,nM); Rre = nan(nP,nM); Rno = nan(nP,nM);
Aoff = nan(nP,nM); Are = nan(nP,nM); gains = nan(1,nP);
PkNo = nan(nP,nM); PkOff = nan(nP,nM); PkOn = nan(nP,nM);
RmNo = nan(nP,nM); RmOff = nan(nP,nM); RmOn = nan(nP,nM);
DrOff = nan(nP,nM); DrOn = nan(nP,nM); DrPkOff = nan(nP,nM); DrPkOn = nan(nP,nM);
for i = 1:nP
    [initOn, cdlOn, refOn, refHsOn] = phasicArm(P, phases(i));   % refOn used for delta-r
    gRe = refitOnSine(gainGrid,t,initOn,refOn.r,E2P,sineStart,cdlOn,refHsOn,hsL,lp,fitSine,sineWindow,time_step);
    gains(i) = gRe;
    for j = 1:nM
        [cdlP,p0,p1] = tripAt(P, phases(i), magnitudes(j));
        w = p0:min(p1,numel(t)); fb = mkFb(lp,p0,p1);
        dNo = differenceFeedbackAlphaSim_r_lpf(t, initOff, refOff.r, 0,         E2P, sineStart, cdlP, 0, fb);
        dOf = differenceFeedbackAlphaSim_r_lpf(t, initOff, refOff.r, gOffRefit, E2P, sineStart, cdlP, 1, fb);
        dRe = differenceFeedbackAlphaSim_r_lpf(t, initOn,  refOn.r,  gRe,       E2P, sineStart, cdlP, 1, fb);
        eN0 = dNo.mtData.hs_length(w)-refHsOff(w);
        eO0 = dOf.mtData.hs_length(w)-refHsOff(w);
        eP0 = dRe.mtData.hs_length(w)-refHsOn(w);
        eN = max(abs(eN0));
        Rno(i,j) = 100*eN/L0;
        Roff(i,j) = 100*(1 - max(abs(eO0))/eN);
        Rre(i,j)  = 100*(1 - max(abs(eP0))/eN);
        PkNo(i,j) = 100*eN/L0; PkOff(i,j) = 100*max(abs(eO0))/L0; PkOn(i,j) = 100*max(abs(eP0))/L0;
        RmNo(i,j) = 100*rms(eN0)/L0; RmOff(i,j) = 100*rms(eO0)/L0; RmOn(i,j) = 100*rms(eP0)/L0;
        drO = dOf.r(w)-refOff.r(w); drP = dRe.r(w)-refOn.r(w);
        DrOff(i,j) = mean(drO); DrOn(i,j) = mean(drP);
        DrPkOff(i,j) = max(drO); DrPkOn(i,j) = max(drP);
        Aoff(i,j) = max(dOf.sarcE.act(w)); Are(i,j) = max(dRe.sarcE.act(w));
    end
    fprintf('  phase %5.1f%% done (gain %.3f)\n', phases(i), gRe);
end

%% ---- decomposition ----
fprintf('\n===== rejection surfaces (%% of no-feedback peak error) =====\n');
show('gamma dynamic OFF', Roff, Aoff, phases, magnitudes, hsL, L0);
show('gamma dynamic PHASIC (refit)', Rre, Are, phases, magnitudes, hsL, L0);

fprintf('\n===== do phase and magnitude interact? =====\n');
decomp('OFF',    Roff, Aoff);
decomp('PHASIC', Rre,  Are);

fprintf('\n===== shape check: correlation between per-phase magnitude curves =====\n');
shapes('OFF', Roff); shapes('PHASIC', Rre);

sf = struct('phases',phases,'magnitudes',magnitudes,'Roff',Roff,'Rphasic',Rre, ...
  'peakNoFb',Rno,'alphaOff',Aoff,'alphaPhasic',Are,'gainsPhasic',gains, ...
  'peakNo',PkNo,'peakOff',PkOff,'peakOn',PkOn, ...
  'rmseNo',RmNo,'rmseOff',RmOff,'rmseOn',RmOn, ...
  'drOff',DrOff,'drOn',DrOn,'drPeakOff',DrPkOff,'drPeakOn',DrPkOn, ...
  'gainOffRefit',gOffRefit,'gainOffShip',gOff0,'gainOnShip',gOn0,'hsL',hsL,'L0',L0, ...
  'git_hash',git_hash,'date',runDate);
outFile = fullfile(outDir, sprintf('PhaseMagnitudeSurface_gDyn_%d.mat', runDate));
save(outFile,'sf','-v7.3'); fprintf('\nSaved %s\n', outFile);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function show(nm, R, A, ph, mg, hsL, L0)
    fprintf('\n-- %s --\n%-8s', nm, 'phase\\mag');
    fprintf('%8.2f', mg*hsL/L0*100); fprintf('   (%% L0)\n');
    for i=1:numel(ph)
        fprintf('%-8.1f', ph(i));
        for j=1:numel(mg)
            fprintf('%7.1f%s', R(i,j), ternS(A(i,j)>=0.999,'*',' '));
        end
        fprintf('\n');
    end
    fprintf('  (* = alpha saturated)\n');
end
function decomp(nm, R, A)
    for pass = 1:2
        M = R;
        if pass==2, M(A>=0.999) = NaN; end
        if all(isnan(M(:))), continue; end
        ok = ~any(isnan(M),2); Mo = M(ok,:);
        if size(Mo,1) < 2, fprintf('  %s (%s): too few clean rows\n', nm, ternS(pass==1,'all','unsat')); continue; end
        g = mean(Mo(:)); rEff = mean(Mo,2)-g; cEff = mean(Mo,1)-g;
        inter = Mo - (g + rEff + cEff);
        tot = sum((Mo(:)-g).^2);
        fprintf('  %-7s %-14s phase %4.1f%% | magnitude %4.1f%% | INTERACTION %4.1f%%  (rows kept %d/%d)\n', ...
            nm, ternS(pass==1,'[all cells]','[unsaturated]'), ...
            100*sum(rEff.^2)*size(Mo,2)/tot, 100*sum(cEff.^2)*size(Mo,1)/tot, ...
            100*sum(inter(:).^2)/tot, size(Mo,1), size(M,1));
    end
end
function shapes(nm, R)
    Z = (R - mean(R,2)) ./ std(R,0,2);      % remove each phase's offset and scale
    C = corrcoef(Z');
    off = C(~eye(size(C)));
    fprintf('  %-7s per-phase curves, after removing offset+scale: corr %.3f to %.3f (mean %.3f)\n', ...
        nm, min(off), max(off), mean(off));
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
function [initOn, cdlOn, refOn, refHsOn] = phasicArm(P, ph)
    bOn = mod(P.Con.gDynOnPct + ph,100); bOff = mod(bOn + P.burstDur,100);
    Cp = P.Con; Cp.gDynOnPct = bOn; Cp.gDynOffPct = bOff;
    sOn = mkSim(Cp,P.C2P,P.B2P,P.E2P,P.C2A,P.B2A);
    [initOn, ~, cdlOn] = referenceAlphaSim(P.t, P.E2P, P.C2P, sOn);
    refOn = differenceFeedbackAlphaSim_r_lpf(P.t, initOn, zeros(size(P.t)), 0, ...
        P.E2P, P.sineStart, cdlOn, 0, mkFb(P.lp,[],[]));
    refHsOn = refOn.mtData.hs_length;
end
function [cdlP,p0,p1] = tripAt(P, ph, mag)
    tgt = mod(P.Con.gDynOnPct + ph,100) + P.burstDur/2;
    shift = round((tgt - P.pkPct0)/100*P.cyc);
    pc = struct('enable',true,'type','pulse','magnitude',mag,'rampOffsetSteps',50, ...
        'pulseCycleShift',P.pulseCycleShift);
    [cdlP, pc] = getRampPulsePerturbation(P.cdl, pc, P.sineStart+shift, P.cp, P.dt, P.hsL);
    p0 = pc.pulse_start; p1 = pc.pulse_end;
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
function v = ternS(c,a,b), if c, v=a; else, v=b; end, end
