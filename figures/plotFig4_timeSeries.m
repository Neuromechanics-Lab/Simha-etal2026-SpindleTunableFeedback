function plotFig4_timeSeries(F, outDir, tag)
% PLOTFIG4_TIMESERIES  Figure 4A: trip inside the gamma dynamic burst, time series.
%
%   plotFig4_timeSeries(F, outDir, tag)
%
%   F       the f5 struct saved by simulations/fig4A_simulate.m
%   outDir  output folder
%   tag     filename stem; writes <tag>_panelA.{pdf,png}
%
% Eight rows, 0-150% of the cycle, at F.tsMagnitude: perturbation | MTU length
% | fascicle length | alpha | gamma static | gamma dynamic | receptor
% potential | Ia firing. Unperturbed reference in orange, no feedback dashed
% black, Ia feedback with gamma dynamic off in grey and on in purple, each arm
% at its own refitted gain. Grey bands mark MTU lengthening, computed from the
% MTU trace.

if ~exist(outDir,'dir'), mkdir(outDir); end

col.unpert = [0.95 0.61 0.07];
col.noFb   = [0 0 0];
col.off    = [0.45 0.45 0.45];
col.on     = [0.38 0.16 0.55];
col.gstat  = [0.12 0.47 0.71];
col.gdyn   = [0.17 0.63 0.17];
col.pert   = [0.25 0.25 0.25];
col.band   = [0.90 0.90 0.90];
fs = 8; lw = 1.1; msz = 2.4;

L0 = F.L0; hsL = F.hsL;

%% ================= PANEL A: time series =================
T = F.TS; t = F.t; cp = F.cycle_period;
tsMag = F.tsMagnitude;
pct = @(tv) (tv - t(F.sineStart))/cp*100;
xlm = [0 150];
figA = figure('Color','w','Units','centimeters','Position',[2 2 11 22], ...
              'PaperPositionMode','auto','Renderer','painters');
nR = 8; mL=0.235; mR=0.03; mT=0.10; mB=0.10; hGap=0.012;
ph = (1-mT-mB-(nR-1)*hGap)/nR;
rowLab = {{'Perturbation','[L_0]'},{'MTU Length','[L_0]'},{'Fascicle','Length [L_0]'}, ...
          {'alpha'},{'gamma','static'},{'gamma','dynamic'}, ...
          {'Receptor','potential [a.u.]'},{'Ia firing','[pps]'}};
% MTU-lengthening bands, as in Figures 2, 3 and S3
xL = pct(t); cmd = F.TS.cdl(:).';
rising = [false, diff(cmd)>0] & (xL>=xlm(1) & xL<=xlm(2));
d0 = diff([false, rising, false]); b0 = find(d0==1); b1 = find(d0==-1)-1;
bands = [];
for q = 1:numel(b0), if b1(q)>b0(q), bands(end+1,:) = [xL(b0(q)) xL(b1(q))]; end, end %#ok<AGROW>

for r = 1:nR
    ax = axes('Position',[mL, 1-mT-r*ph-(r-1)*hGap, 1-mL-mR, ph]); hold(ax,'on'); %#ok<LAXES>
    switch r
        case 1, plot(ax,pct(t),(T.cdl_perturbed-T.cdl)/L0,'-','Color',col.pert,'LineWidth',lw);
        case 2
            plot(ax,pct(t),T.cdl_perturbed/L0,'-','Color',col.pert,'LineWidth',lw);
            plot(ax,pct(t),T.cdl/L0,'-','Color',col.unpert,'LineWidth',lw);
        case 3
            plot(ax,pct(t),T.refOff.hs_length/L0,'-','Color',col.unpert,'LineWidth',lw);
            plot(ax,pct(t),T.noFb.hs_length/L0,'--','Color',col.noFb,'LineWidth',lw);
            plot(ax,pct(t),T.off.hs_length/L0,'-','Color',col.off,'LineWidth',lw);
            plot(ax,pct(t),T.on.hs_length/L0,'-','Color',col.on,'LineWidth',lw);
        case 4
            plot(ax,pct(t),T.refOff.act,'-','Color',col.unpert,'LineWidth',lw);
            plot(ax,pct(t),T.off.act,'-','Color',col.off,'LineWidth',lw);
            plot(ax,pct(t),T.on.act,'-','Color',col.on,'LineWidth',lw);
        case 5, plot(ax,pct(t),T.on.gStat,'-','Color',col.gstat,'LineWidth',lw);
        case 6
            plot(ax,pct(t),T.off.gDyn,'-','Color',col.off,'LineWidth',lw);
            plot(ax,pct(t),T.on.gDyn,'-','Color',col.gdyn,'LineWidth',lw);
        case 7
            plot(ax,pct(T.off.r_t),T.off.r,'-','Color',col.off,'LineWidth',lw);
            plot(ax,pct(T.on.r_t),T.on.r,'-','Color',col.on,'LineWidth',lw);
        case 8
            mk(ax,pct(T.off.t_firing),T.off.r_IFR,col.off,msz);
            mk(ax,pct(T.on.t_firing),T.on.r_IFR,col.on,msz);
    end
    box(ax,'off'); set(ax,'FontSize',fs,'TickDir','out','Layer','top');
    xlim(ax,xlm);
    if r==6, ylim(ax,[0 1]); elseif r==4, ylim(ax,[0 1]); elseif r==5, ylim(ax,[0 1]); end
    yl = ylim(ax);
    for q = 1:size(bands,1)
        hb = patch(ax,bands(q,[1 2 2 1]),[yl(1) yl(1) yl(2) yl(2)],col.band, ...
            'EdgeColor','none','HandleVisibility','off');
        uistack(hb,'bottom');
    end
    ylim(ax,yl); xlim(ax,xlm);
    ylabel(ax,rowLab{r},'FontSize',fs);
    if r<nR, set(ax,'XTickLabel',[]); else, xlabel(ax,'% sinusoidal cycle','FontSize',fs); end
    if r==1
        text(ax,0,1.85,{sprintf('A. Trip inside the \\gamma dynamic burst (%.1f-%.1f%% of cycle)', T.bOn, T.bOff), ...
             sprintf('trip %.1f-%.1f%%, %.2f%% L_0, %s', T.pStart, T.pEnd, ...
                     100*tsMag*hsL/L0, 'gain refit per phase')}, ...
             'Units','normalized','FontSize',fs,'FontWeight','bold', ...
             'HorizontalAlignment','left','VerticalAlignment','top');
    end
end
fp=get(figA,'Position');
set(figA,'PaperUnits','centimeters','PaperSize',fp(3:4),'PaperPosition',[0 0 fp(3:4)]);
print(figA, fullfile(outDir,[tag '_panelA.pdf']),'-dpdf','-vector');
exportgraphics(figA, fullfile(outDir,[tag '_panelA.png']), 'Resolution', 300);
end

function mk(ax,x,y,c,sz)
    ok = isfinite(x)&isfinite(y);
    plot(ax,x(ok),y(ok),'o','MarkerSize',sz,'MarkerFaceColor',c,'MarkerEdgeColor','none','LineStyle','none');
end
