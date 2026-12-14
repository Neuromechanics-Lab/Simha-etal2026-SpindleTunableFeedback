% PLOTFIGS2  Figure S2: the Taylor et al. (2006) tibialis anterior data.
%
% Recorded data only, both published datasets, on one 0-150% gait-cycle axis:
%   A angle | B alpha (EMG) | C gamma static | D gamma dynamic | E Ia firing
%
% Each dataset is digitized from three published panels:
%   panel 1   gamma static + EMG + ankle angle     }  same trial, aligned as-is
%   panel 2   ankle angle + Ia firing              }
%   panel 3   EMG + gamma dynamic + ankle angle       a different trial
% Colour carries provenance: the panel 1-2 trial in blues, the panel 3 trial
% in reds, one shade per dataset. Where a channel was digitized more than once
% (the angle appears in all three panels, the EMG in two), every copy is
% plotted. The panel 1 and panel 2 angles agree (r = 0.9997 and 0.9989, RMS
% difference 0.15 and 0.09 deg) and overlie each other in panel A.
%
% Panel 3 is shifted +50% of the cycle, as everywhere in the paper: its x = 0
% is the start of shortening, where panels 1-2 start at stretch. Estimating the
% offset from the shared angle instead gives 29.5-46.0% (mean 37.7%); set
% gdynOffsetPct to [38 35] to see that alternative.
%
% The panel 1 and panel 3 EMG are on unrelated arbitrary scales, so each EMG
% trace is divided by its own peak. No other channel is rescaled.
%
% Input    data/empirical/TaylorTAActivePassive/*.csv
% Output   figures/output/FigS2.{pdf,png}

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
paths = getProjectPaths();

%% ==== Settings (manuscript values) ====
gdynMode      = 'phase';    % 'phase' | 'time' -- see getTaylorGdynPctCorrection
gdynOffsetPct = [50, 50];   % as in the main figures; see the header before changing
xMax          = 150;        % everything on one 0-150% axis
FS            = 8;          % base font size
FN            = 'Arial';    % manuscript font
%% ==============

fp = fullfile(paths.empirical,'TaylorTAActivePassive');
if ~isfolder(fp), error('Cannot find TaylorTAActivePassive'); end

SUF = {'','2'};
% colour = provenance, shade = dataset.
cShared = {[0.12 0.28 0.55], [0.40 0.62 0.85]};   % panels 1-2, same trial
cGdyn   = {[0.62 0.12 0.12], [0.90 0.48 0.40]};   % panel 3, different trial

% Each row lists EVERY digitized source for that channel as {stem, panel}.
% panel 'gdyn' means it came from panel 3: it gets the phase correction AND the
% red colour family. norm=true divides each trace by its own peak (EMG only).
%   {letter, label, units, flipY, kind, norm, sources, label colour, y ticks}
% kind 'pts' = one sample per interspike interval, drawn as markers rather
% than joined.
cLab = {[0.35 0.35 0.35], [0.84 0.15 0.16], [0.12 0.47 0.71], [0.17 0.63 0.17], [0.49 0.18 0.56]};
ROW = { ...
 'A',{'angle'},          '[deg]',      true,  'line', false, ...
    {'Taylor_TA_angle','p12'; 'Taylor_TA_angle_fromIa','p12'; 'Taylor_TA_angle_fromGdyn','gdyn'}, cLab{1}, [85 95]; ...
 'B',{'alpha'},          '[% peak]',   false, 'line', true,  ...
    {'Taylor_TA_EMG','p12'; 'Taylor_TA_EMG_fromGDyn','gdyn'}, cLab{2}, [0 100]; ...
 'C',{'gamma','static'}, '[pps]',      false, 'pts',  false, ...
    {'Taylor_TA_gstat','p12'}, cLab{3}, [20 60]; ...
 'D',{'gamma','dynamic'},'[pps]',      false, 'pts',  false, ...
    {'Taylor_TA_gdyn','gdyn'}, cLab{4}, [0 60]; ...
 'E',{'Ia firing'},      '[pps]',      false, 'pts',  false, ...
    {'Taylor_TA_IaActive','p12'}, cLab{5}, [0 150] };

fig = figure('Color','w','Units','centimeters','Position',[2 2 15 14], ...
             'PaperPositionMode','auto','Renderer','painters');
nR = size(ROW,1); mL=0.20; mR=0.03; mT=0.16; mB=0.09; gap=0.03;
ph = (1-mT-mB-(nR-1)*gap)/nR;
hLeg = gobjects(1,4); legDone = false(1,4);

for r = 1:nR
    ax = axes('Position',[mL, 1-mT-r*ph-(r-1)*gap, 1-mL-mR, ph]); hold(ax,'on'); box(ax,'off'); %#ok<LAXES>
    src = ROW{r,7}; yAll = [];
    for s = 1:size(src,1)
        isG = strcmp(src{s,2},'gdyn');
        C   = ternC(isG, cGdyn, cShared);
        for k = 1:2
            f = resolveCsv(fp, [src{s,1} SUF{k} '.csv']);
            if isempty(f), continue; end
            M = readmatrix(f); x=M(:,1); y=M(:,2);
            ok=~isnan(x)&~isnan(y); x=x(ok); y=y(ok); [x,i]=sort(x); y=y(i);
            if isG, x = getTaylorGdynPctCorrection(x, k, gdynMode, gdynOffsetPct(k)); end
            m = x>=0 & x<=xMax; x=x(m); y=y(m);
            if isempty(y), continue; end
            if ROW{r,6} && max(y)>0, y = 100*y/max(y); end
            if strcmp(ROW{r,5},'pts')
                p = plot(ax, x, y, 'o', 'MarkerSize', 2.2, 'MarkerFaceColor', C{k}, ...
                    'MarkerEdgeColor','none','LineStyle','none');
            else
                p = plot(ax, x, y, '-', 'Color', C{k}, 'LineWidth', 1.1);
            end
            yAll = [yAll; y];  %#ok<AGROW>
            idx = ternN(isG, 2, 0) + k;
            if ~legDone(idx), hLeg(idx)=p; legDone(idx)=true; end
        end
    end
    set(ax,'FontSize',FS,'FontName',FN,'TickDir','out','LineWidth',0.8);
    xlim(ax,[0 xMax]); set(ax,'XTick',0:25:150,'XTickLabel',{'0','','','','','','150'});
    % snap y to the data: on a fixed 0-200 axis the spike-to-spike scatter these
    % recordings actually show would be under a millimetre tall.
    if ~isempty(yAll)
        lo=min(yAll); hi=max(yAll); pad=0.06*(hi-lo);
        if hi>lo, ylim(ax,[lo-pad hi+pad]); end
    end
    if ROW{r,4}, set(ax,'YDir','reverse'); end
    set(ax,'YTick',ROW{r,9});
    ylabel(ax,[ROW{r,2}, {ROW{r,3}}],'FontSize',FS+1,'FontName',FN,'Color',ROW{r,8});
    if r<nR, set(ax,'XTickLabel',[]); else, xlabel(ax,'% gait cycle','FontSize',FS,'FontName',FN); end
    text(ax,-0.20,1.0,ROW{r,1},'Units','normalized','FontSize',11,'FontWeight','bold', ...
         'FontName',FN,'VerticalAlignment','bottom');
end

lg = legend(hLeg, {'dataset 1, step time 640 ms','dataset 2, step time 800 ms', ...
                   'dataset 1, step time 735 ms','dataset 2, step time 740 ms'}, ...
    'Box','off','FontSize',FS,'FontName',FN,'NumColumns',2);
set(lg,'Units','normalized','Position',[mL, 0.89, 0.75, 0.08]);

outDir = paths.results;
if ~exist(outDir,'dir'), mkdir(outDir); end
fp2 = get(fig,'Position');
set(fig,'PaperUnits','centimeters','PaperSize',fp2(3:4),'PaperPosition',[0 0 fp2(3:4)]);
print(fig, fullfile(outDir,'FigS2.pdf'),'-dpdf','-vector');
exportgraphics(fig, fullfile(outDir,'FigS2.png'), 'Resolution', 300);
fprintf('wrote FigS2.{pdf,png} to %s\n', outDir);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function v = ternC(c,a,b), if c, v=a; else, v=b; end, end
function v = ternN(c,a,b), if c, v=a; else, v=b; end, end

function f = resolveCsv(fp, name)
% Case-insensitive lookup. The digitized filenames are inconsistent about it --
% Taylor_TA_angle_fromGdyn.csv but Taylor_TA_angle_fromGDyn2.csv -- and which of
% them resolves must not depend on whether the volume happens to case-fold.
f = fullfile(fp,name);
if isfile(f), return; end
d = dir(fullfile(fp,'*.csv'));
i = find(strcmpi({d.name}, name), 1);
if isempty(i), f = ''; else, f = fullfile(fp, d(i).name); end
end
