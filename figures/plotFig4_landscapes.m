function plotFig4_landscapes(W, GEO, outDir, tag)
% PLOTFIG4_LANDSCAPES  Figure 4 B-G: landscapes over trip centre x magnitude.
%
%   plotFig4_landscapes(W, GEO, outDir, tag)
%
%   W       the sf struct saved by simulations/fig4BG_phaseMagnitudeSweep.m
%   GEO     MTU geometry (trip-centre offset, MTU peak and trough), F.GEO
%           from simulations/fig4A_simulate.m
%   tag     filename stem; writes <tag>_panelsBG.{pdf,png}
%
%   B  receptor potential, gamma dynamic off     E  fascicle regulation, off
%   C  receptor potential, gamma dynamic on      F  fascicle regulation, on
%   D  receptor potential, on - off              G  fascicle regulation, on - off
%
% One diverging colormap for all six panels, each centred on a meaningful zero:
%   regulation  0% = no better than no feedback (all values here are positive,
%               so these panels use the warm half of the map)
%   delta-r     0 = the trip does not move r from that arm's unperturbed
%               reference; both arms cross zero
%   difference  0 = the two arms are equivalent
% Colour limits are shared within a column (the two arms are directly
% comparable); the difference panels have their own symmetric limits.
%
% x is the trip centre in the cycle (burst offset + 23.25%). Dotted lines mark
% the MTU peak (25%, shortening begins) and trough (75%, lengthening begins).

if ~exist(outDir,'dir'), mkdir(outDir); end

ctr_raw = mod(W.phases + GEO.tripCentreOffsetPct, 100);
[ctr, iS] = sort(ctr_raw);
magPct = W.magnitudes * W.hsL / W.L0 * 100;
Roff = W.Roff(iS,:);  Rpha = W.Rphasic(iS,:);
Doff = W.drOff(iS,:); Dpha = W.drOn(iS,:);
Aoff = W.alphaOff(iS,:); Apha = W.alphaPhasic(iS,:);
if any(Aoff(:)>=0.999) || any(Apha(:)>=0.999)
    warning('Grid contains alpha-saturated cells -- not a clean control result.');
end

fs = 8;
CM = diverging();
% each column shares a symmetric limit across both arms
limR = max(abs([Roff(:);Rpha(:)]));
limD = max(abs([Doff(:);Dpha(:)]));
% {data, colour limit ([] = own symmetric limit), title, colourbar label, colourbar ticks}
PAN = { Doff,      limD, {'B. Receptor potential','\gamma dynamic off'},          'mean \Delta r [a.u.]',               [-0.2 0 0.2]; ...
        Dpha,      limD, {'C. Receptor potential','\gamma dynamic phasic'},       'mean \Delta r [a.u.]',               [-0.2 0 0.2]; ...
        Dpha-Doff, [],   {'D. \Delta Receptor potential','\gamma dynamic phasic - Off'}, '\Delta (mean \Delta r) [a.u.]', [-0.2 0 0.2]; ...
        Roff,      limR, {'E. Fascicle regulation','\gamma dynamic off'},         'rejection [%]',                      [-50 0 50]; ...
        Rpha,      limR, {'F. Fascicle regulation','\gamma dynamic phasic'},      'rejection [%]',                      [-50 0 50]; ...
        Rpha-Roff, [],   {'G. \Delta Fascicle regulation','\gamma dynamic phasic - Off'}, '\Delta rejection [percentage points]', [-30 0 30] };

fig = figure('Color','w','Units','centimeters','Position',[2 2 14.4 17], ...
             'PaperPositionMode','auto','Renderer','painters');
% PAN order B..G: receptor potential down the left column (B-D), fascicle
% regulation down the right (E-G), so each row pairs the same arm
pos = {[0.120 0.700 0.290 0.20],[0.120 0.390 0.290 0.20],[0.120 0.080 0.290 0.20], ...
       [0.560 0.700 0.290 0.20],[0.560 0.390 0.290 0.20],[0.560 0.080 0.290 0.20]};
dy = (magPct(2)-magPct(1))/2;     % half a cell, so the dotted lines span the full image

for k = 1:6
    ax = axes('Position',pos{k}); hold(ax,'on'); %#ok<LAXES>
    Z = PAN{k,1};
    imagesc(ax, ctr, magPct, Z.');
    set(ax,'YDir','normal');
    if isempty(PAN{k,2}), L = max(abs(Z(:))); else, L = PAN{k,2}; end
    caxis(ax,[-L L]); colormap(ax, CM);
    for xv = [GEO.mtuPeakPct GEO.mtuTroughPct]
        plot(ax,[xv xv],[magPct(1)-dy magPct(end)+dy],':','Color',[1 1 1]*0.25,'LineWidth',1.0);
    end
    axis(ax,'tight'); set(ax,'FontSize',fs,'TickDir','out','Layer','top');
    set(ax,'XTick',[20 100],'YTick',magPct([1 end]), ...
        'YTickLabel',arrayfun(@(v) sprintf('%.1f',v), magPct([1 end]),'UniformOutput',false));
    if mod(k,3)~=0, set(ax,'XTickLabel',[]); end
    if k<=3, ylabel(ax,{'perturbation','magnitude [% L_0]'},'FontSize',fs); end
    title(ax,PAN{k,3},'FontSize',fs+1,'FontWeight','normal', ...
        'HorizontalAlignment','left','Units','normalized','Position',[0 1.04+0.08*(k==1||k==4) 0]);
    c = colorbar(ax); c.FontSize = fs-1; c.Ticks = PAN{k,5};
    c.Label.String = PAN{k,4}; c.Label.FontSize = fs-1;
    if k==1 || k==4
        text(ax, mean([GEO.mtuPeakPct GEO.mtuTroughPct]), magPct(end)+dy, 'shortening', 'FontSize',fs-1, ...
            'Color',[1 1 1]*0.35,'HorizontalAlignment','center','VerticalAlignment','bottom');
    end
end
annotation(fig,'textbox',[0.12 0.005 0.73 0.03],'String','location of perturbation center [% gait cycle]', ...
    'HorizontalAlignment','center','EdgeColor','none','FontSize',fs);

fp=get(fig,'Position');
set(fig,'PaperUnits','centimeters','PaperSize',fp(3:4),'PaperPosition',[0 0 fp(3:4)]);
print(fig, fullfile(outDir,[tag '_panelsBG.pdf']),'-dpdf','-vector');
exportgraphics(fig, fullfile(outDir,[tag '_panelsBG.png']), 'Resolution', 300);
fprintf('wrote %s_panelsBG.{pdf,png} to %s\n', tag, outDir);
fprintf('  regulation %.1f to %.1f%% | delta-r %+.3f to %+.3f\n', ...
    min([Roff(:);Rpha(:)]), max([Roff(:);Rpha(:)]), ...
    min([Doff(:);Dpha(:)]), max([Doff(:);Dpha(:)]));
end

function C = diverging()
% blue (worse / negative) - white (zero) - red (better / positive)
    n = 128; b=[0.19 0.35 0.62]; w=[1 1 1]; r=[0.70 0.15 0.15];
    C = [interp1([0 1],[b;w],linspace(0,1,n)); interp1([0 1],[w;r],linspace(0,1,n))];
end
