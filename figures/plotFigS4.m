% PLOTFIGS4  Figure S4: alpha variants under the two Ia reference conventions.
%
% The Figure 3 D-E sweeps with alpha changed instead of gamma static (gamma
% static held at the locked waveform). Each condition is drawn as an envelope
% over the alpha lead / lag / tonic variants:
%   grey    without feedback
%   red     Ia feedback, reference not updated (fixed)
%   purple  Ia feedback, reference updated (matched)
% The two Ia envelopes overlap almost entirely on the trip; the overlap has its
% own blended fill (no transparency, so the PDF stays vector), hatched where
% every variant of both is alpha saturated. Errors are scored against each
% variant's own unperturbed trajectory (scoring = 'own'). The alpha-lag
% no-feedback trip at 9.85% L0 has no solution (muscle-tendon force balance),
% so that envelope is over lead and tonic only at that point.
%
% Inputs   data/simulations/AlphaVariantSweepBothRefs_20260928.mat (figS4_alphaVariants.m)
%          data/simulations/GammaStaticSweepBothRefs_20260927.mat (magnitude axis)
% Output   figures/output/FigS4.pdf, FigS4.png

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
paths = getProjectPaths();

%% ==== Inputs (deposited files; change the dates to plot a new run) ====
avDate  = 20260928;       % AlphaVariantSweepBothRefs_<date>.mat
gsDate  = 20260927;       % GammaStaticSweepBothRefs_<date>.mat
scoring = 'own';          % 'own' (manuscript) | 'locked'
%% ======================================================================

AV = loadRes(paths, sprintf('AlphaVariantSweepBothRefs_%d.mat', avDate)); AV = AV.av;
GS = loadRes(paths, sprintf('GammaStaticSweepBothRefs_%d.mat', gsDate)); GS = GS.gb;
assert(isequal(AV.sweepMagnitudes, GS.sweepMagnitudes), 'sweep magnitudes differ');

outDir = paths.results;

col.noFb = [0.45 0.45 0.45]; col.iaFb = [0.38 0.16 0.55];
col.envM = 1 - 0.45*(1 - col.iaFb); col.envF = [0.93 0.72 0.66]; col.envFedge = [0.80 0.42 0.33];
fs = 7;

avPick = @(vn,rf,ty) AV.RES(strcmp({AV.RES.variant},vn) & strcmp({AV.RES.ref},rf) & strcmp({AV.RES.type},ty));
vars = {'lead','lag','tonic'};
x = GS.magPct;
spec = {'ramp','rmsePct','D. Ramp: error from unperturbed','Fascicle length rmse [% L_0]'; ...
        'pulse','peakPct','E. Trip: error from unperturbed','Peak Error [%L_0]'};
sfx = ''; if strcmp(scoring,'locked'), sfx = 'VsLocked'; end

%% ================= Figure S4 =================
figS4 = figure('Color','w','Units','centimeters','Position',[2 2 14 6.6], ...
              'PaperPositionMode','auto','Renderer','painters');
col.envN = [0.82 0.82 0.82]; col.envNedge = col.noFb;
col.envMedge = col.iaFb;
cdPos = {[0.09 0.17 0.37 0.68], [0.59 0.17 0.37 0.68]};
for k = 1:2
    ty = spec{k,1}; afld = [spec{k,2} sfx];
    ax = axes('Position', cdPos{k}); hold(ax,'on'); box(ax,'off'); %#ok<LAXES>
    E = struct(); S = struct();
    for rf = {'none','matched','fixed'}
        E.(rf{1}) = zeros(3,numel(x)); S.(rf{1}) = false(3,numel(x));
        for v = 1:3
            q = avPick(vars{v}, rf{1}, ty);
            E.(rf{1})(v,:) = [q.(afld)]; S.(rf{1})(v,:) = [q.peakAlpha] >= 0.999;
        end
    end
    lo = @(M) min(M,[],1,'omitnan'); hi = @(M) max(M,[],1,'omitnan');
    spec3 = {'none', col.envN, col.envNedge; 'fixed', col.envF, col.envFedge; 'matched', col.envM, col.envMedge};
    hB = gobjects(1,4); hEdge = gobjects(0);
    for b = 1:3
        Mb = E.(spec3{b,1});
        hB(b) = patch(ax, [x fliplr(x)], [lo(Mb) fliplr(hi(Mb))], spec3{b,2}, 'EdgeColor','none');
    end
    % the two Ia envelopes overlap (almost entirely on the trip): opaque
    % patches would hide one under the other, so the overlap gets its own
    % blended fill (no transparency, so the page stays vector)
    oLo = max(lo(E.fixed), lo(E.matched)); oHi = min(hi(E.fixed), hi(E.matched));
    ov = oHi > oLo; oHi(~ov) = oLo(~ov);
    hB(4) = patch(ax, [x fliplr(x)], [oLo fliplr(oHi)], (col.envF + col.envM)/2, 'EdgeColor','none');
    for b = 1:3
        Mb = E.(spec3{b,1});
        hEdge(end+1) = plot(ax, x, lo(Mb), '-', 'Color', spec3{b,3}, 'LineWidth', 0.7, 'HandleVisibility','off'); %#ok<AGROW>
        hEdge(end+1) = plot(ax, x, hi(Mb), '-', 'Color', spec3{b,3}, 'LineWidth', 0.7, 'HandleVisibility','off'); %#ok<AGROW>
    end
    set(ax,'FontSize',fs,'TickDir','out');
    xlabel(ax,'Perturbation magnitude [% L_0]','FontSize',fs);
    ylabel(ax, spec{k,4},'FontSize',fs);
    title(ax, strrep(spec{k,3},'error from unperturbed','\alpha lead/lag/tonic'),'FontSize',fs+1,'FontWeight','bold', ...
        'HorizontalAlignment','left','Units','normalized','Position',[0 1.05 0]);
    xlim(ax,[0 max(x)*1.05]); yl = ylim(ax); ylim(ax,[0 yl(2)]);
    % ONE hatch over both Ia envelopes, from where every variant of both has
    % alpha saturated; order fills < hatch < outlines
    iAll = find(all([S.fixed; S.matched],1), 1);
    if ~isempty(iAll)
        hH = hatchBand(ax, x, min(lo(E.fixed),lo(E.matched)), max(hi(E.fixed),hi(E.matched)), x(iAll), [0.35 0.35 0.35]);
        fprintf('%s: both Ia envelopes saturated from %.2f%% L0\n', strrep(ty,'pulse','trip'), x(iAll));
    end
    uistack(hEdge,'top');
    if k == 1
        legend(ax, hB, {'without feedback', 'with Ia feedback, reference not updated', ...
            'with Ia feedback, reference updated', ['overlap of the two Ia envelopes' newline '(hatched: \alpha saturated)']}, ...
            'Box','off','FontSize',fs-1,'Location','northwest');
    end
end
fp = get(figS4,'Position');
set(figS4,'PaperUnits','centimeters','PaperSize',fp(3:4),'PaperPosition',[0 0 fp(3:4)]);
fOut = fullfile(outDir, 'FigS4');
if strcmp(scoring,'locked'), fOut = [fOut '_vsLocked']; end
print(figS4, [fOut '.pdf'], '-dpdf', '-vector');
exportgraphics(figS4, [fOut '.png'], 'Resolution', 300);

fprintf('wrote %s.{pdf,png}\n', fOut);

%% ------------------------------------------------------------------
function h = hatchBand(ax, x, lo, hi, x0, c)
% 45-degree hatch inside lo(x)..hi(x) for x >= x0, as in plotFig3.m
    xl = xlim(ax); yl = ylim(ax);
    ax.Units = 'centimeters'; pos = ax.Position; ax.Units = 'normalized';
    slope = (diff(yl)/pos(4)) / (diff(xl)/pos(3));
    spacing = 0.12 * diff(xl)/pos(3);
    loF = @(xx) interp1(x, lo, xx); hiF = @(xx) interp1(x, hi, xx);
    X = []; Y = [];
    for c0 = (x0 - diff(yl)/slope - spacing) : spacing : max(x)
        xx = linspace(x0, max(x), 300);
        yy = slope*(xx - c0) + yl(1);
        yy(yy < loF(xx) | yy > hiF(xx)) = NaN;
        X = [X xx NaN]; Y = [Y yy NaN]; %#ok<AGROW>
    end
    h = plot(ax, X, Y, '-', 'Color', c, 'LineWidth', 0.4, 'HandleVisibility','off');
end
function S = loadRes(paths, name)
    f = fullfile(paths.simulations, name);
    if ~isfile(f), error('Missing %s', name); end
    S = load(f);
end
