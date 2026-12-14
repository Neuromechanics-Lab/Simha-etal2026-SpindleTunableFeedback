% PLOTFIG3  Figure 3: Ia versus PD feedback against a ramp and a trip.
%
%   A  ramp at 2% L0                         } eight rows each: perturbation |
%   B  trip at 2% L0                         } MTU length | fascicle length |
%   C  ramp and trip, gamma static leading   } alpha | gamma static | receptor
%      alpha, reference not updated          } potential | Ia firing | feedback
%   D  ramp: fascicle length RMSE from unperturbed vs perturbation magnitude
%   E  trip: peak fascicle error from unperturbed vs perturbation magnitude
%
% D and E also show the gamma static variants (lead / lag / tonic) as
% envelopes around the Ia line:
%   reference updated      mid-purple band (at most 0.11% L0 wide on the ramp,
%                          so it mostly sits under the line)
%   reference not updated  red-orange band, hatched where all three variants
%                          have alpha saturated; it starts from its simulated
%                          zero-magnitude error and crosses the no-feedback
%                          line only inside the hatched region
% Open markers on the Ia and PD lines: alpha saturated. RMSE describes the
% sustained ramp, peak error the transient trip; both are in % L0 and scored
% over the perturbation only, the interval the time series show. The x axis is
% % of the sinusoidal cycle from the start of the stretch, 0-150%.
%
% Rows 6-8 of A-C have per-column y limits: column C's stale reference drives
% the controller all cycle (feedback signal ~4 against ~0.7 in column A), and
% a shared axis would flatten A and B.
%
% Output is two files, panels A-C and panels D-E, because MATLAB rasterizes a
% whole PDF page as soon as one object on it needs it. Everything is painters
% line art with no transparency: shaded bands are opaque patches pushed behind
% the traces, and Ia markers are drawn with a single fill colour (a marker with
% both face and edge colours exports as two stacked circles).
%
% Inputs   data/simulations/Figure4Conditions_pdSineLpf10Hz_20260910.mat (fig3_simulate.m)
%          data/simulations/GammaStaticSweepBothRefs_20260927.mat (fig3DE_gammaStaticVariants.m)
% Output   figures/output/Fig3_panelsABC.{pdf,png}, Fig3_panelsDE.{pdf,png}

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
paths = getProjectPaths();

%% ==== Inputs (deposited files; change the dates to plot a new run) ====
simDate  = 20260910;          % Figure4Conditions_<fileTag><date>.mat
fileTag  = 'pdSineLpf10Hz_';  % PD gains fitted on the Ia gain's sine, 10 Hz filter
gsDate   = 20260927;          % GammaStaticSweepBothRefs_<date>.mat; [] = no envelopes
nCycles  = 1.5;               % x axis 0-150% of the sinusoidal cycle
showBands = true;             % shade the MTU-lengthening phases
%% ======================================================================

f = fullfile(paths.simulations, sprintf('Figure4Conditions_%s%d.mat', fileTag, simDate));
if ~isfile(f), error('Missing %s -- run fig3_simulate.m first', f); end
S = load(f); F = S.fig4;

outDir = paths.results;
if ~exist(outDir,'dir'), mkdir(outDir); end

t = F.t; L0 = F.L0; cp = F.cycle_period;
pct = @(tv) (tv - t(F.sineStart))/cp*100;      % % of sinusoidal cycle
xlm = [0 nCycles*100];

% colours
col.unpert = [0.95 0.61 0.07];    % orange   -- unperturbed
col.noFb   = [0.45 0.45 0.45];    % grey     -- without feedback
col.iaFb   = [0.38 0.16 0.55];    % dark purple -- with Ia feedback
col.pdFb   = [0.66 0.53 0.83];    % light purple -- with p-d feedback
col.pert   = [0.25 0.25 0.25];    % near-black -- perturbed MTU / perturbation
col.alpha  = [0.84 0.15 0.16];    % red      -- alpha
col.gstat  = [0.12 0.47 0.71];    % blue     -- gamma static
col.band   = [0.90 0.90 0.90];

fs = 7; lw = 1.0; msz = 2.2;

%% ---------------- printed results: saturation onset, Ia vs PD rejection ----------------
% The numbers behind the two sweep panels, on the metrics those panels plot:
% RMSE for the ramp, PEAK error for the trip, both over the perturbation
% window only.
%   rejection   % of the no-feedback error removed by the controller
%   Ia/PD       Ia rejection as a % of PD rejection -- how much of what PD
%               rejects Ia also rejects
%   saturated   peak alpha >= 0.999 anywhere in the scored window; rows where
%               either controller is saturated are flagged, and excluded from
%               the Ia/PD summary because there the ceiling, not the
%               controller, sets the error
satThr = 0.999;
magPctP = F.sweepMagnitudes*F.C.extrafusal_config.hs_length/L0*100;   % true % L0, as panels D/E
pdLp = 0; if isfield(F,'pdFeedbackLowpassHz'), pdLp = F.pdFeedbackLowpassHz; end
if pdLp > 0, pdLpTxt = sprintf('PD error low-passed at %g Hz', pdLp); else, pdLpTxt = 'PD error unfiltered'; end
fprintf('\n===== Figure 3 sweep results: %s =====\n', f);
fprintf('Ia gain %.4f at %g Hz | PD Kp %.4f, Kd %.4f, %s\n', ...
    F.rDifferenceGain, F.feedbackLowpassHz, F.pdGains.Kp, F.pdGains.Kd, pdLpTxt);
sweepSpec = {'ramp','rmsePct','RMSE'; 'pulse','peakPct','peak error'};
for k = 1:size(sweepSpec,1)
    ty = sweepSpec{k,1}; M = F.metrics.(ty); E = M.(sweepSpec{k,2});
    satIa = M.peakAlpha.rFb >= satThr; satPD = M.peakAlpha.pdFb >= satThr;
    fprintf('\n--- %s (%s, %% L0) ---\n', upper(strrep(ty,'pulse','trip')), sweepSpec{k,3});
    fprintf('%8s | %7s %7s %7s | %8s %8s | %7s | %8s %8s\n', 'mag %L0', 'noFb', 'Ia', 'PD', ...
        'rej Ia', 'rej PD', 'Ia/PD', 'alpha Ia', 'alpha PD');
    rejIa = 100*(1 - E.rFb./E.noFb); rejPD = 100*(1 - E.pdFb./E.noFb);
    ratio = 100*rejIa./rejPD;
    for mi = 1:numel(magPctP)
        fl = ''; if satIa(mi), fl = [fl ' Ia sat']; end; if satPD(mi), fl = [fl ' PD sat']; end
        fprintf('%8.2f | %7.3f %7.3f %7.3f | %7.1f%% %7.1f%% | %6.1f%% | %8.3f %8.3f%s\n', ...
            magPctP(mi), E.noFb(mi), E.rFb(mi), E.pdFb(mi), rejIa(mi), rejPD(mi), ratio(mi), ...
            M.peakAlpha.rFb(mi), M.peakAlpha.pdFb(mi), fl);
    end
    onset = @(s) ternTxt(any(s), sprintf('%.2f%% L0', magPctP(find(s,1))), ...
        sprintf('not within the sweep (max %.2f%% L0)', magPctP(end)));
    fprintf('alpha saturates from: Ia %s | PD %s\n', onset(satIa), onset(satPD));
    ok = ~satIa & ~satPD;
    if any(ok)
        fprintf('Ia/PD where neither is saturated (%.2f-%.2f%% L0): mean %.1f%%, range %.1f-%.1f%%\n', ...
            magPctP(find(ok,1)), magPctP(find(ok,1,'last')), mean(ratio(ok)), min(ratio(ok)), max(ratio(ok)));
    end
end
fprintf('\n');

%% ---------------- shared y limits across A and B ----------------
% Traces are a mix of row and column vectors across the different sims, so
% everything is flattened with (:) before concatenating -- otherwise the
% accumulators silently become matrices, or the concatenation errors outright.
lo = @(v) min(v(:)); hi = @(v) max(v(:));
mtuAll=[]; fasAll=[]; perAll=[];
fbCol = cell(1,numel(F.A)); rCol = cell(1,numel(F.A)); iaCol = cell(1,numel(F.A));
wMask = pct(t) >= xlm(1) & pct(t) <= xlm(2);
wMask = wMask(:);
cdlU = F.cdl(:);
for k = 1:numel(F.A)
    R = F.A(k);
    cdlP = R.cdl_perturbed(:);
    perAll = [perAll; (cdlP(wMask)-cdlU(wMask))/L0];                        %#ok<AGROW>
    mtuAll = [mtuAll; cdlP(wMask)/L0; cdlU(wMask)/L0];                      %#ok<AGROW>
    % FASCICLE row draws all four runs, so its limits come from all four. Each
    % column carries its own unperturbed run (column C has a different gamma
    % static, so its reference traces differ from A and B).
    dset = {R.refData, R.noFb, R.rFb};
    if ~isempty(R.pdFb), dset{end+1} = R.pdFb; end   % column C has no PD arm
    for d = dset
        hsv = d{1}.mtData.hs_length(:);   fasAll = [fasAll; hsv(wMask)/L0]; %#ok<AGROW>
    end
    % RECEPTOR POTENTIAL and IA rows draw ONLY the reference and the
    % Ia-feedback run. Accumulating the no-feedback and PD runs here too would
    % stretch both axes to cover traces that are never drawn.
    rc = []; ic = [];
    for d = {R.refData, R.rFb}
        rv = d{1}.r(:);   rc = [rc; rv(wMask)];                             %#ok<AGROW>
        g = d{1}.r_IFR(:); x = pct(d{1}.t_firing); x = x(:);
        ok = isfinite(g) & isfinite(x) & x>=xlm(1) & x<=xlm(2);
        ic = [ic; g(ok)];                                                   %#ok<AGROW>
    end
    rCol{k} = rc; iaCol{k} = ic;
    fr = R.rFb.sarcE_feedback_component(:);
    thisFb = fr(wMask);
    if ~isempty(R.pdFb)
        fp = R.pdFb.sarcE_feedback_component(:);
        thisFb = [thisFb; fp(wMask)];
    end
    fbCol{k} = thisFb;                                                      %#ok<AGROW>
end
snap = @(a,b,s) [floor(a/s)*s, ceil(b/s)*s];
rowLim = { snap(0,hi(perAll),0.01), snap(lo(mtuAll),hi(mtuAll),0.01), ...
           snap(lo(fasAll),hi(fasAll),0.01), [0 1], [0 1] };
% ROWS 6-8 ARE PER-COLUMN. Column C's stale reference drives the controller all
% cycle, so it reaches ~4 on the feedback signal against ~0.7 in column A, and
% its receptor potential and Ia traces overshoot A and B correspondingly. On a
% shared axis that flattens A and B -- the columns where the actual comparison
% lives -- into the baseline. Every column keeps its tick labels so the
% difference in scale is explicit.
%
% No padding on any of them: snapping outward to a tidy step already clears the
% data, and a fractional pad on top of that puts visible dead space above the
% Ia row, whose distribution is skewed.
rLimCol  = cellfun(@(v) snap(lo(v), hi(v), 0.1), rCol,  'UniformOutput', false);
iaLimCol = cellfun(@(v) snap(lo(v), hi(v), 10),  iaCol, 'UniformOutput', false);
fbLimCol = cellfun(@(v) snap(0,     max(v), 0.1), fbCol, 'UniformOutput', false);
perColLim = {rLimCol, iaLimCol, fbLimCol};    % rows 6, 7, 8
% two-line labels: a rotated single-line label is taller than these short rows
% and spills into the neighbouring panels
rowLab = {{'Perturbation','[L_0]'}, {'MTU Length','[L_0]'}, {'Fascicle','Length [L_0]'}, ...
          {'Alpha'}, {'Gamma','static'}, {'Receptor','potential [a.u.]'}, ...
          {'Ia firing','[pps]'}, {'Feedback','signal'}};

%% ---------------- MTU-lengthening bands ----------------
bands = [];
if showBands
    xL = pct(t); cmd = F.cdl(:).';
    rising = [false, diff(cmd) > 0] & (xL >= xlm(1) & xL <= xlm(2));
    d0 = diff([false, rising, false]);
    b0 = find(d0==1); b1 = find(d0==-1)-1;
    for q = 1:numel(b0)
        if b1(q) > b0(q), bands(end+1,:) = [xL(b0(q)) xL(b1(q))]; end %#ok<AGROW>
    end
end

%% ================= PANELS A, B and C (time series) =================
figABC = figure('Color','w','Units','centimeters','Position',[2 2 24 22], ...
               'PaperPositionMode','auto','Renderer','painters');
nR = 8; nC = numel(F.A);
mL=0.105; mR=0.02; mT=0.105; mB=0.045; hGap=0.011; vGap=0.055;
pw = (1-mL-mR-(nC-1)*vGap)/nC;
ph = (1-mT-mB-(nR-1)*hGap)/nR;

titles = {{'A. Prolonged stretch of TA:','unexpected down ramp at heel-strike', ...
           '\gamma static locked to \alpha'}, ...
          {'B. Quick stretch of TA:','unexpected trip during swing phase', ...
           '\gamma static locked to \alpha'}, ...
          {'C. Both stretches, \gamma static PHASE LEAD:', ...
           'feedback reference still at the locked phase', ...
           '(efference copy has not tracked \gamma)'}};

for c = 1:nC
    R = F.A(c);
    for r = 1:nR
        ax = axes('Position',[mL+(c-1)*(pw+vGap), 1-mT-r*ph-(r-1)*hGap, pw, ph]); %#ok<LAXES>
        hold(ax,'on');
        switch r
            case 1
                plot(ax, pct(t), (R.cdl_perturbed-F.cdl)/L0, '-','Color',col.pert,'LineWidth',lw);
            case 2
                plot(ax, pct(t), R.cdl_perturbed/L0, '-','Color',col.pert,'LineWidth',lw);
                plot(ax, pct(t), F.cdl/L0, '-','Color',col.unpert,'LineWidth',lw);
            case 3
                % unperturbed reference first, so it sits under the three
                % perturbed traces; each column uses its OWN reference, which
                % matters for C where gamma static differs
                plot(ax, pct(t), R.refData.mtData.hs_length/L0, '-','Color',col.unpert,'LineWidth',lw);
                plot(ax, pct(t), R.noFb.mtData.hs_length/L0, '-','Color',col.noFb,'LineWidth',lw);
                if ~isempty(R.pdFb)
                    plot(ax, pct(t), R.pdFb.mtData.hs_length/L0, '-','Color',col.pdFb,'LineWidth',lw);
                end
                plot(ax, pct(t), R.rFb.mtData.hs_length/L0,  '-','Color',col.iaFb,'LineWidth',lw);
            case 4
                plot(ax, pct(t), R.refData.sarcE.act, '-','Color',col.unpert,'LineWidth',lw);
                if ~isempty(R.pdFb)
                    plot(ax, pct(t), R.pdFb.sarcE.act, '-','Color',col.pdFb,'LineWidth',lw);
                end
                plot(ax, pct(t), R.rFb.sarcE.act,  '-','Color',col.alpha,'LineWidth',lw);
            case 5
                plot(ax, pct(t), F.sarcC_pCaToAct(R.rFb.sarcC.pCa), '-','Color',col.gstat,'LineWidth',lw);
            case 6
                % "perturbed" = the Ia-feedback run, i.e. the r that actually
                % drove the loop; "unperturbed" = the reference
                plot(ax, pct(R.refData.r_t), R.refData.r, '-','Color',col.unpert,'LineWidth',lw);
                plot(ax, pct(R.rFb.r_t),     R.rFb.r,     '-','Color',col.iaFb,'LineWidth',lw);
            case 7
                markers(ax, pct(R.refData.t_firing), R.refData.r_IFR, col.unpert, msz);
                markers(ax, pct(R.rFb.t_firing),     R.rFb.r_IFR,     col.iaFb,   msz);
            case 8
                if ~isempty(R.pdFb)
                    plot(ax, pct(t), R.pdFb.sarcE_feedback_component, '-','Color',col.pdFb,'LineWidth',lw);
                end
                plot(ax, pct(t), R.rFb.sarcE_feedback_component,  '-','Color',col.iaFb,'LineWidth',lw);
        end
        box(ax,'off'); set(ax,'FontSize',fs,'TickDir','out','Layer','top');
        perColRow = r >= 6;
        if perColRow, yl = perColLim{r-5}{c}; else, yl = rowLim{r}; end
        ylim(ax,yl); xlim(ax,xlm);
        set(ax,'YTick',[yl(1) mean(yl) yl(2)]);
        for q = 1:size(bands,1)
            hb = patch(ax, bands(q,[1 2 2 1]), [yl(1) yl(1) yl(2) yl(2)], col.band, ...
                'EdgeColor','none','HandleVisibility','off');
            uistack(hb,'bottom');
        end
        ylim(ax,yl); xlim(ax,xlm);
        if c == 1
            ylabel(ax, rowLab{r}, 'FontSize', fs);
        elseif ~perColRow
            set(ax,'YTickLabel',[]);          % keep them on the per-column rows
        end
        if r < nR, set(ax,'XTickLabel',[]); else, xlabel(ax,'% sinusoidal cycle','FontSize',fs); end
        if r == 1
            % title anchored to this column's own axes, left-aligned, so the two
            % columns cannot run into each other
            text(ax, 0, 1.60, titles{c}, 'Units','normalized', ...
                'FontSize',fs+1,'FontWeight','bold', ...
                'HorizontalAlignment','left','VerticalAlignment','top');
        end
    end
end
% match the paper to the figure, otherwise print() drops it on a default page
% and crops it -- this figure is 24 x 22 cm, well past A4
fp=get(figABC,'Position');
set(figABC,'PaperUnits','centimeters','PaperSize',fp(3:4),'PaperPosition',[0 0 fp(3:4)]);
print(figABC, fullfile(outDir,'Fig3_panelsABC.pdf'),'-dpdf','-vector');
exportgraphics(figABC, fullfile(outDir,'Fig3_panelsABC.png'), 'Resolution', 300);

%% ================= PANELS D and E =================
figDE = figure('Color','w','Units','centimeters','Position',[2 2 14 6.6], ...
               'PaperPositionMode','auto','Renderer','painters');
% X AXIS IN TRUE % L0. getRampPulsePerturbation scales the magnitude by
% hs_length (1280 nm), not L0 (1300 nm), while the error on the y axis is
% divided by L0 -- so plotting the nominal magnitude would put the two axes on
% different denominators and overstate x by 1.54%. Convert here rather than
% rescaling the perturbation: the stimulus is unchanged, only its label, so no
% simulation and no gain fit is affected (the r gain was fitted against an
% RMSE in nm, which does not care what fraction we call it).
hsL = F.C.extrafusal_config.hs_length;
magPct = F.sweepMagnitudes*hsL/L0*100;
spec = { 'ramp',  'rmsePct', 'D. Ramp: error from unperturbed', 'Fascicle length rmse [% L_0]'; ...
         'pulse', 'peakPct', 'E. Trip: error from unperturbed', 'Peak Error [%L_0]' };
col.envM = 1 - 0.45*(1 - col.iaFb);     % reference updated: mid purple, Ia family
col.envF = [0.93 0.72 0.66];            % reference not updated: desaturated red-orange
col.envFedge = [0.80 0.42 0.33];

% gamma-static envelopes: the sweep's locked curve must BE this figure's Ia arm
showGS = ~isempty(gsDate);
if showGS
    gf = fullfile(paths.simulations, sprintf('GammaStaticSweepBothRefs_%d.mat', gsDate));
    if ~isfile(gf), error('Missing %s -- run fig3DE_gammaStaticVariants.m, or set gsDate = []', gf); end
    GSd = load(gf); GSd = GSd.gb;
    assert(isequal(GSd.sweepMagnitudes(2:end), F.sweepMagnitudes) && GSd.sweepMagnitudes(1) == 0, ...
        'gamma-static sweep magnitudes differ from this figure''s');
    gsPick = @(vn,rf,ty) GSd.RES(strcmp({GSd.RES.variant},vn) & strcmp({GSd.RES.ref},rf) & strcmp({GSd.RES.type},ty));
    gsVar = {'lead','lag','tonic'};
    gsX = GSd.magPct;                    % includes the simulated 0
end

% explicit positions rather than subplot, so the titles have guaranteed headroom
cdPos = {[0.09 0.17 0.37 0.68], [0.59 0.17 0.37 0.68]};
for k = 1:2
    ty = spec{k,1}; fld = spec{k,2};
    ax = axes('Position', cdPos{k}); hold(ax,'on'); box(ax,'off'); %#ok<LAXES>
    M = F.metrics.(ty).(fld);
    hB = gobjects(0); bLab = {};

    if showGS
        lk = gsPick('locked','matched',ty);
        dIa = max(abs([lk(2:end).(fld)] - M.rFb));
        assert(dIa < 1e-9, 'gamma-static sweep locked curve and this figure''s Ia arm differ by %g %% L0', dIa);
        envM = zeros(numel(gsVar), numel(gsX)); envF = envM; satF = false(size(envF));
        for v = 1:numel(gsVar)
            qm = gsPick(gsVar{v},'matched',ty); qf = gsPick(gsVar{v},'fixed',ty);
            envM(v,:) = [qm.(fld)]; envF(v,:) = [qf.(fld)]; satF(v,:) = [qf.peakAlpha] >= 0.999;
        end
        hF = fillBand(ax, gsX, min(envF), max(envF), col.envF);
        plot(ax, gsX, min(envF), '-', 'Color', col.envFedge, 'LineWidth', 0.5, 'HandleVisibility','off');
        plot(ax, gsX, max(envF), '-', 'Color', col.envFedge, 'LineWidth', 0.5, 'HandleVisibility','off');
        hM = fillBand(ax, gsX, min(envM), max(envM), col.envM);
        hB = [hM hF];
        bLab = {'Ia, \gamma_s lead/lag/tonic, reference updated', ...
                ['Ia, \gamma_s lead/lag/tonic, reference not updated' newline '(hatched: \alpha saturated)']};
    end

    % traces on top; open markers where alpha saturated. Include the origin:
    % zero magnitude is zero error by construction for these three.
    x = [0 magPct];
    hL = gobjects(1,3);
    hL(1) = plot(ax, x, [0 M.noFb], 'o-','Color',col.noFb,'MarkerFaceColor',col.noFb, ...
        'MarkerSize',3,'LineWidth',lw);
    hL(2) = satLine(ax, x, [0 M.pdFb], [false F.metrics.(ty).peakAlpha.pdFb >= 0.999], col.pdFb, lw, 3);
    hL(3) = satLine(ax, x, [0 M.rFb],  [false F.metrics.(ty).peakAlpha.rFb  >= 0.999], col.iaFb, lw, 3);

    set(ax,'FontSize',fs,'TickDir','out');
    xlabel(ax,'Perturbation magnitude [% L_0]','FontSize',fs);
    ylabel(ax, spec{k,4},'FontSize',fs);
    title(ax, spec{k,3},'FontSize',fs+1,'FontWeight','bold', ...
        'HorizontalAlignment','left','Units','normalized','Position',[0 1.05 0]);
    xlim(ax,[0 max(magPct)*1.05]); yl = ylim(ax); ylim(ax,[0 yl(2)]);

    % HATCH the not-updated band where ALL three variants are saturated -- there
    % it is entirely ceiling-limited, and it is where it crosses no feedback.
    % After the limits are final so the hatch is 45 degrees on the page; then
    % restacked band < hatch < everything else. Line segments, so still vector.
    if showGS
        iAll = find(all(satF,1), 1);
        if ~isempty(iAll)
            hH = hatchBand(ax, gsX, min(envF), max(envF), gsX(iAll), col.envFedge);
            uistack(hH,'bottom'); uistack(hF,'bottom');
            fprintf('%s: not-updated band hatched from %.2f%% L0 (all variants saturated)\n', ...
                strrep(ty,'pulse','trip'), gsX(iAll));
        end
        fprintf('%s: reference-updated spread max %.3f%% L0 below Ia saturation; not-updated error at 0 magnitude %.2f-%.2f%% L0\n', ...
            strrep(ty,'pulse','trip'), max((max(envM(:,2:end),[],1) - min(envM(:,2:end),[],1)) .* ...
            ~(F.metrics.(ty).peakAlpha.rFb >= 0.999)), min(envF(:,1)), max(envF(:,1)));
    end

    % traces in the first panel's legend only (shared)
    if k == 1
        legend(ax, [hL hB], [{'without feedback','with p-d feedback','with Ia feedback'}, bLab], ...
            'Box','off','FontSize',fs-1,'Location','northwest');
    end
end
fp=get(figDE,'Position');
set(figDE,'PaperUnits','centimeters','PaperSize',fp(3:4),'PaperPosition',[0 0 fp(3:4)]);
print(figDE, fullfile(outDir,'Fig3_panelsDE.pdf'),'-dpdf','-vector');
exportgraphics(figDE, fullfile(outDir,'Fig3_panelsDE.png'), 'Resolution', 300);

fprintf('wrote Fig3_panelsABC.{pdf,png} and Fig3_panelsDE.{pdf,png} to %s\n', outDir);

%% ------------------------------------------------------------------
function s = ternTxt(c, a, b)
    if c, s = a; else, s = b; end
end

function h = fillBand(ax, x, lo, hi, c)
% opaque patch between two curves (no alpha, so the page stays vector)
    h = patch(ax, [x fliplr(x)], [lo fliplr(hi)], c, 'EdgeColor','none');
end

function h = hatchBand(ax, x, lo, hi, x0, c)
% 45-degree hatch inside lo(x)..hi(x) for x >= x0, as ONE line object with NaN
% breaks (MATLAB has no native hatch fill). Slope set in page terms from the
% final axis limits and axes size; lines 1.2 mm apart.
    xl = xlim(ax); yl = ylim(ax);
    ax.Units = 'centimeters'; pos = ax.Position; ax.Units = 'normalized';
    slope = (diff(yl)/pos(4)) / (diff(xl)/pos(3));
    spacing = 0.12 * diff(xl)/pos(3);
    x1 = max(x);
    loF = @(xx) interp1(x, lo, xx); hiF = @(xx) interp1(x, hi, xx);
    X = []; Y = [];
    for c0 = (x0 - diff(yl)/slope - spacing) : spacing : x1
        xx = linspace(x0, x1, 300);
        yy = slope*(xx - c0) + yl(1);
        yy(yy < loF(xx) | yy > hiF(xx)) = NaN;
        X = [X xx NaN]; Y = [Y yy NaN]; %#ok<AGROW>
    end
    h = plot(ax, X, Y, '-', 'Color', c, 'LineWidth', 0.4, 'HandleVisibility','off');
end

function h = satLine(ax, x, y, sat, c, lw, msz)
% line with filled markers, OPEN (white-faced) markers where alpha saturated
    h = plot(ax, x, y, '-', 'Color', c, 'LineWidth', lw);
    plot(ax, x(~sat), y(~sat), 'o', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', msz, 'HandleVisibility','off');
    plot(ax, x(sat),  y(sat),  'o', 'Color', c, 'MarkerFaceColor', 'w', 'MarkerSize', msz, 'LineWidth', 0.8, 'HandleVisibility','off');
    h.Marker = 'o'; h.MarkerFaceColor = c; h.MarkerSize = msz;   % legend swatch shows a filled marker
    h.MarkerIndices = [];                                          % ...but the line draws none itself
end

function markers(ax, x, y, c, sz)
% single-path circles -- see the header note
    ok = isfinite(x) & isfinite(y);
    plot(ax, x(ok), y(ok), 'o', 'MarkerSize', sz, 'MarkerFaceColor', c, ...
        'MarkerEdgeColor','none','LineStyle','none');
end
