% PLOTFIG2  Figure 2: gamma static forward simulations.
%
% Panels A-C: three time-series columns, seven rows each
%   MTU length | fascicle length | alpha | gamma static | gamma dynamic |
%   receptor potential | Ia firing rate
%   A  no alpha, constant gamma static
%   B  active alpha, constant gamma static        (A overlaid in light grey)
%   C  active alpha, modulated gamma static       (B overlaid in light grey,
%                                                  plus the smaller swing)
% Panels D-E: gamma static sweep surfaces over phase shift x peak-to-peak
%   magnitude: D, Ia peak-to-peak; E, location of peak Ia in the cycle. Both
%   are derived here from the saved traces of one steady-state cycle.
%
% Grey bands mark MTU lengthening (length trough to length peak), computed
% from the MTU trace.
%
% Output is three files, because MATLAB rasterizes a whole PDF page as soon as
% one object on it needs it: panels A-C are pure line art; D and E are one
% surface each. Surfaces use flat shading and no lighting to stay vector; if
% they still rasterize, set surfaceAsImage = true for a print-resolution PNG
% of the surface alone.
%
% Inputs   data/simulations/GammaDriveFwdSim{1..4}_20260815.mat (fig2ABC_simulate.m)
%          data/simulations/GammaStaticSweepResults_20260401.mat (fig2DE_gammaStaticSweep.m;
%          see that script for the intrafusal start length of this sweep)
% Output   figures/output/Fig2_panelsABC.{pdf,png}, Fig2_panelD.{pdf,png},
%          Fig2_panelE.{pdf,png}

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
paths = getProjectPaths();

%% ==== Inputs (deposited files; change these to plot a new run) ====
simDate   = 20260815;      % date on GammaDriveFwdSim{1..4}_<date>.mat
sweepFile = 'GammaStaticSweepResults_20260401.mat';   % '' to skip panels D-E
surfaceAsImage = false;    % true = also write PNG-only versions of D and E
nCycles   = 1.5;           % gait cycles to show (x axis 0-150%)
showBands = true;          % shade the MTU-lengthening phases
%% ==================================================================

outDir = paths.results;

% colours
col.mtu   = [0.10 0.10 0.10];
col.fasc  = [0.35 0.35 0.35];
col.alpha = [0.8392 0.1529 0.1569];
col.gstat = [0.1216 0.4667 0.7059];
col.gdyn  = [0.1725 0.6275 0.1725];
col.r     = [0.4940 0.1840 0.5560];
col.ia    = [0.4940 0.1840 0.5560];
col.ghost = [0.72 0.72 0.72];      % previous condition, drawn behind
col.band  = [0.92 0.92 0.92];      % stance shading (no transparency)
L0 = 1300;                          % muscle resting length

fs = 8; lw = 1.2; lwGhost = 1.0;

%% ---------- load the four conditions ----------
S = cell(1,4);
for i = 1:4
    f = fullfile(paths.simulations, sprintf('GammaDriveFwdSim%d_%d.mat', i, simDate));
    if ~isfile(f), error('Missing %s -- run fig2ABC_simulate.m first', f); end
    D = load(f); S{i} = D.results;
end
cp = S{1}.cycle_period;
tOff = S{1}.t(S{1}.sineStart) + cp;      % skip one settling cycle
pct  = @(tv) (tv - tOff)/cp*100;
xlm  = [0 nCycles*100];

% Per column: the conditions to draw, in back-to-front order.
%   {index, style}  style: 'ghost' = previous condition in grey,
%                          'light' = same condition family, lighter shade,
%                          'main'  = this column's condition, full colour
colSpec = { {{1,'main'}}, ...
            {{1,'ghost'},{2,'main'}}, ...
            {{2,'ghost'},{4,'light'},{3,'main'}} };
colTitles = {{'A. No alpha','No gamma modulation'}, ...
             {'B. Active alpha','No gamma modulation'}, ...
             {'C. Active alpha','Active gamma'}};
% kept short so they fit the row height without colliding; expand in Illustrator
rowLabels = {'MTU [L_0]','Fascicle [L_0]','Alpha','\gamma_{static}', ...
             '\gamma_{dynamic}','r [a.u.]','Ia [spk/s]'};

% Shaded bands: MTU lengthening, i.e. from each length trough (onset of
% lengthening) to the next peak (onset of shortening). Derived from the trace.
bands = [];
if showBands
    xL = pct(S{1}.t); cmd = S{1}.fiberResults.mtData.cmd_length(:).';
    inWin = xL >= xlm(1) & xL <= xlm(2);
    rising = [false, diff(cmd) > 0];
    rising = rising & inWin;
    d = diff([false, rising, false]);
    b0 = find(d == 1); b1 = find(d == -1) - 1;
    for q = 1:numel(b0)
        if b1(q) > b0(q), bands(end+1,:) = [xL(b0(q)), xL(b1(q))]; end %#ok<AGROW>
    end
end

% Shared y-limits per row. Rows 1-2 (lengths) and 3-5 (activations) are fixed;
% rows 6-7 span every condition drawn in any column so the columns are
% comparable. Each row gets exactly three ticks (min, midpoint, max).
usedIdx = unique(cellfun(@(c) c{1}, [colSpec{:}]));
rLo = inf; rHi = -inf; fLo = inf; fHi = -inf;
for q = usedIdx
    SP = S{q}.spindleResults;
    xr = pct(SP.r_t);       m1 = xr >= xlm(1) & xr <= xlm(2);
    xf = pct(SP.t_firing);  m2 = xf >= xlm(1) & xf <= xlm(2) & isfinite(SP.r_IFR(:).');
    rLo = min(rLo, min(SP.r(m1)));       rHi = max(rHi, max(SP.r(m1)));
    fLo = min(fLo, min(SP.r_IFR(m2)));   fHi = max(fHi, max(SP.r_IFR(m2)));
end
% round the shared limits out to a tidy step so the three ticks read cleanly
snap = @(lo,hi,st) [floor(lo/st)*st, ceil(hi/st)*st];
rowLim = {[0.96 1], [0.96 1], [0 1], [0 1], [0 1], ...
          snap(rLo, rHi, 0.05), snap(fLo, fHi, 10)};
rowTick = cellfun(@(v) [v(1), mean(v), v(2)], rowLim, 'UniformOutput', false);
rowTick{1} = [0.96 0.98 1]; rowTick{2} = [0.96 0.98 1];
rowTick{3} = [0 0.5 1]; rowTick{4} = [0 0.5 1]; rowTick{5} = [0 0.5 1];

%% ---------- panels A-C ----------
figABC = figure('Color','w','Units','centimeters','Position',[2 2 12 16], ...
                'PaperPositionMode','auto','Renderer','painters');
nR = 7; nC = 3;
mL = 0.13; mR = 0.02; mT = 0.07; mB = 0.06; hGap = 0.008; vGap = 0.035;
pw = (1 - mL - mR - (nC-1)*vGap)/nC;
ph = (1 - mT - mB - (nR-1)*hGap)/nR;

for c = 1:nC
    spec = colSpec{c};
    for rIdx = 1:nR
        ax = axes('Position',[mL + (c-1)*(pw+vGap), 1 - mT - rIdx*ph - (rIdx-1)*hGap, pw, ph]); %#ok<LAXES>
        hold(ax,'on');
        for q = 1:numel(spec)
            idx = spec{q}{1}; sty = spec{q}{2};
            switch sty
                case 'ghost', plotRow(ax, rIdx, S, idx, col.ghost, lwGhost, pct, L0, col, true);
                case 'light', plotRow(ax, rIdx, S, idx, lighten(rowColour(rIdx,col)), lwGhost, pct, L0, col, true);
                case 'main',  plotRow(ax, rIdx, S, idx, [], lw, pct, L0, col, false);
            end
        end
        box(ax,'off'); set(ax,'FontSize',fs,'TickDir','out','Layer','top');
        yl = rowLim{rIdx}; ylim(ax, yl); xlim(ax, xlm);
        set(ax,'YTick', rowTick{rIdx});
        % bands drawn last, sized to the final limits, then pushed behind the
        % traces -- drawing them first would drive the axis limits
        for q = 1:size(bands,1)
            hb = patch(ax, bands(q,[1 2 2 1]), [yl(1) yl(1) yl(2) yl(2)], ...
                       col.band, 'EdgeColor','none');
            uistack(hb,'bottom');
        end
        ylim(ax, yl); xlim(ax, xlm);
        if c == 1, ylabel(ax, rowLabels{rIdx}, 'FontSize', fs); else, set(ax,'YTickLabel',[]); end
        if rIdx < nR, set(ax,'XTickLabel',[]); else, xlabel(ax,'% gait cycle','FontSize',fs); end
        if rIdx == 1, title(ax, colTitles{c}, 'FontSize', fs, 'FontWeight','normal'); end
    end
end
print(figABC, fullfile(outDir,'Fig2_panelsABC.pdf'), '-dpdf','-vector');
exportgraphics(figABC, fullfile(outDir,'Fig2_panelsABC.png'), 'Resolution', 300);
fprintf('wrote Fig2_panelsABC.{pdf,png}\n');

%% ---------- panels D-E ----------
if isempty(sweepFile)
    fprintf('sweepFile empty -- panels D/E skipped\n'); return
end
sf = fullfile(paths.simulations, sweepFile);
if ~isfile(sf)
    warning('Sweep file not found: %s\nRun fig2DE_gammaStaticSweep.m.', sf);
    return
end
W = load(sf);
sw = W.sweepResults;
[X, Y, Zmag, Zloc] = sweepGrids(sw);

for panel = 1:2
    if panel == 1, Z = Zmag; ttl = 'D. Effect of gamma static on Ia firing magnitude'; zlb = 'Ia peak-to-peak [spk/s]'; nm = 'Fig2_panelD';
    else,          Z = Zloc; ttl = 'E. Effect of gamma static on location of peak Ia'; zlb = 'Location of peak Ia [% gait]'; nm = 'Fig2_panelE'; end
    fg = figure('Color','w','Units','centimeters','Position',[2 2 9 7], ...
                'PaperPositionMode','auto','Renderer','painters');
    ax = axes(fg);
    surf(ax, X, Y, Z, 'FaceColor','interp', 'EdgeColor',[0.25 0.25 0.25], 'LineWidth',0.2);
    shading(ax,'faceted'); lighting(ax,'none'); material(ax,'dull');
    colormap(ax, parula); cb = colorbar(ax); cb.FontSize = fs; cb.Box = 'off';
    xlabel(ax,'Gamma static phase shift [% gait cycle]','FontSize',fs);
    ylabel(ax,'Gamma static peak-to-peak magnitude [% act]','FontSize',fs);
    zlabel(ax, zlb,'FontSize',fs);
    title(ax, ttl, 'FontSize', fs, 'FontWeight','normal');
    set(ax,'FontSize',fs,'TickDir','out','Box','off'); view(ax, -37.5, 30); grid(ax,'on');
    print(fg, fullfile(outDir,[nm '.pdf']), '-dpdf','-vector');
    exportgraphics(fg, fullfile(outDir,[nm '.png']), 'Resolution', 300);
    if surfaceAsImage
        axis(ax,'off'); title(ax,''); colorbar(ax,'off');
        print(fg, fullfile(outDir,[nm '_surfaceOnly.png']), '-dpng','-r600');
    end
    fprintf('wrote %s.{pdf,png}\n', nm);
end

%% ================= helpers =================
function plotRow(ax, rIdx, S, idx, ghostColor, lw, pct, L0, col, isGhost)
    if isempty(idx), return; end
    R = S{idx};
    FR = R.fiberResults; SP = R.spindleResults;
    if isGhost, c1 = ghostColor; else, c1 = []; end
    switch rIdx
        case 1, x = pct(R.t);        y = FR.mtData.cmd_length/L0;  cc = col.mtu;
        case 2, x = pct(R.t);        y = FR.mtData.hs_length/L0;   cc = col.fasc;
        case 3, x = pct(R.t);        y = FR.sarcE.act;             cc = col.alpha;
        case 4, x = pct(R.t);        y = FR.sarcC.actToPlot;       cc = col.gstat;
        case 5, x = pct(R.t);        y = FR.sarcB.actToPlot;       cc = col.gdyn;
        case 6, x = pct(SP.r_t);     y = SP.r;                     cc = col.r;
        case 7, x = pct(SP.t_firing);y = SP.r_IFR;                 cc = col.ia;
    end
    if ~isempty(c1), cc = c1; end
    x = x(:).'; y = y(:).';            % traces mix row and column orientation
    ok = isfinite(x) & isfinite(y);    % integrateAndFire_v2 sets r_IFR(1) = Inf
    x = x(ok); y = y(ok);
    if rIdx == 7
        plot(ax, x, y, '.', 'Color', cc, 'MarkerSize', 4);
    else
        plot(ax, x, y, '-', 'Color', cc, 'LineWidth', lw);
    end
end

function c = rowColour(rIdx, col)
    switch rIdx
        case 1, c = col.mtu;   case 2, c = col.fasc;  case 3, c = col.alpha;
        case 4, c = col.gstat; case 5, c = col.gdyn;  otherwise, c = col.r;
    end
end

function c = lighten(c)
    c = c + 0.55*(1 - c);
end

function [X, Y, Zmag, Zloc] = sweepGrids(sw)
% Build the two surfaces from the sweep results. fig2DE_gammaStaticSweep.m
% saves the raw traces of each cell; the metrics are derived here from one
% steady-state cycle, with the peak located on a median-filtered IFR to
% suppress single-spike bursts.
%
% Axes:
%   X = gamma-static phase shift [% gait cycle]   (stored directly)
%   Y = gamma-static PEAK-TO-PEAK magnitude [% activation]. The drive is
%       act = initial + (activating - initial)*sin(...), so it swings
%       +/-(activating - initial) about `initial` and the peak-to-peak
%       excursion is twice that difference -- not the peak value itself.
    act   = sw.sarcC_activating_act_values(:).';
    phase = sw.sarcC_phaseShift_pct_values(:).';
    p2p   = 2 * (act - sw.sarcC_initial_act);
    t     = sw.t;
    cp    = sw.cycle_period;
    nA = numel(act); nP = numel(phase);
    Zmag = nan(nA, nP); Zloc = nan(nA, nP);      % rows = amplitude, cols = phase
    medFiltWindowSize = 5;
    for a = 1:nA
        for q = 1:nP
            sd = sw.simData{a, q};
            if isempty(sd), continue; end
            c0 = t(sd.sineStart) + cp;           % skip the first cycle
            c1 = c0 + cp;
            m = sd.t_firing >= c0 & sd.t_firing < c1 & isfinite(sd.r_IFR);
            if ~any(m), continue; end
            ifr = sd.r_IFR(m); tf = sd.t_firing(m);
            Zmag(a, q) = max(ifr) - min(ifr);
            if numel(ifr) >= medFiltWindowSize
                ifrF = medfilt1(ifr, medFiltWindowSize);
            else
                ifrF = ifr;
            end
            i0 = min(10, numel(ifrF));           % analysis script skips the first samples
            [~, pk] = max(ifrF(i0:end));
            Zloc(a, q) = mod((tf(pk + i0 - 1) - c0)/cp, 1) * 100;
        end
    end
    [X, Y] = meshgrid(phase, p2p);               % nA x nP, matching Zmag/Zloc
end
