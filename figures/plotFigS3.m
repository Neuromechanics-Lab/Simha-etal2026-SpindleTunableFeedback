% PLOTFIGS3  Figure S3: feedforward versus feedback control of alpha.
%
% Four time-series columns (panels B-E), seven rows each:
%   MTU length | fascicle length | total alpha | alpha components
%   (feedforward and feedback, dotted) | gamma static | receptor potential |
%   Ia firing
%
%   B  feedforward only               (condition 1)
%   C  feedback only                  (condition 2)
%   D  mixed feedforward + feedback   (condition 3)
%   E  mixed, gamma static phase shifted (condition 4), with condition 3
%      overlaid in a lighter shade
%
% Grey bands mark MTU lengthening (length trough to length peak), computed
% from the MTU trace. One PDF of painters line art: bands are opaque patches
% behind the traces, and Ia markers have a single fill colour so each exports
% as one path.
%
% Input    data/simulations/IaFbControlTimeSeriesSim{1..4}_20260816.mat (figS3_simulate.m)
% Output   figures/output/FigS3.{pdf,png}

clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
paths = getProjectPaths();

%% ==== Inputs (deposited run; change the date to plot a new run) ====
simDate   = 20260816;      % date on IaFbControlTimeSeriesSim{1..4}_<date>.mat
nCycles   = 1.5;           % gait cycles to show (x axis 0-150%)
showBands = true;          % shade the MTU-lengthening phases
%% ==============

outDir = paths.results;

col.len   = [0.45 0.45 0.45];       % MTU / fascicle
col.alpha = [0.8392 0.1529 0.1569]; % alpha (red)
col.gstat = [0.1216 0.4667 0.7059]; % gamma static (blue)
col.r     = [0.4940 0.1840 0.5560]; % receptor potential / Ia (purple)
col.band  = [0.90 0.90 0.90];
lighten   = @(c) c + 0.55*(1 - c);  % the overlaid comparison condition in E
L0 = 1300;
fs = 8; lw = 1.1; lwLight = 1.0; msz = 2.6;

%% ---------- load ----------
S = cell(1,4);
for i = 1:4
    f = fullfile(paths.simulations, sprintf('IaFbControlTimeSeriesSim%d_%d.mat', i, simDate));
    if ~isfile(f), error('Missing %s -- run figS3_simulate.m first', f); end
    D = load(f); S{i} = D.results;
end
cp = S{1}.cycle_period;
tOff = S{1}.t(S{1}.sineStart) + cp;          % skip one settling cycle
pct = @(tv) (tv - tOff)/cp*100;
xlm = [0 nCycles*100];

% Column titles carry the ACTUAL weights from each saved config. The published
% figure prints them normalised (0/1, 1/0, 0.5/0.5); the stored values are
% 1/0, 0/1.5, 0.5/0.75 -- relabel in Illustrator if the normalised form is
% wanted.
lab = @(i) sprintf('FFW = %g\nFDBK = %g', S{i}.config.feedforwardWeight, S{i}.config.feedbackWeight);
colTitles = {['B. ' lab(1)], ['C. ' lab(2)], ['D. ' lab(3)], ...
             ['E. ' lab(4) newline 'anti-phase gamma static']};
% column -> {main condition, comparison condition drawn lighter behind ([] = none)}
colSpec = {1 [], 2 [], 3 [], 4 3};
colSpec = reshape(colSpec, 2, 4).';

% kept short so they fit the row height without colliding; expand in Illustrator
rowLabels = {'MTU [L_0]','Fascicle [L_0]','Total \alpha','Component \alpha', ...
             '\gamma_{static}','r [a.u.]','Ia [sps]'};

%% ---------- shared y limits ----------
% Rows that are fractions of max are fixed to [0 1]; lengths, r and Ia span
% every condition so the four columns are directly comparable.
% flatten: some traces are stored as columns and some as rows, so a plain
% min/max on the concatenation would return one value per column
lo = @(v) min(v(:)); hi = @(v) max(v(:));
mtuAll = []; fasAll = []; rAll = []; iaAll = [];
for i = 1:4
    R = S{i}; w = pct(R.t) >= xlm(1) & pct(R.t) <= xlm(2);
    d = R.fb_ON_Data;
    a = d.mtData.cmd_length(w); mtuAll = [mtuAll; a(:)/L0];   %#ok<AGROW>
    b = d.mtData.hs_length(w);  fasAll = [fasAll; b(:)/L0];   %#ok<AGROW>
    wr = pct(d.r_t) >= xlm(1) & pct(d.r_t) <= xlm(2);
    e = d.r(wr);                rAll = [rAll; e(:)];          %#ok<AGROW>
    sp = R.spindleResults;
    wf = pct(sp.t_firing) >= xlm(1) & pct(sp.t_firing) <= xlm(2) & isfinite(sp.r_IFR);
    g = sp.r_IFR(wf);           iaAll = [iaAll; g(:)];        %#ok<AGROW>
end
snap = @(a,b,st) [floor(a/st)*st, ceil(b/st)*st];
rowLim = {snap(lo(mtuAll),hi(mtuAll),0.01), snap(lo(fasAll),hi(fasAll),0.01), ...
          [0 1], [0 1], [0 1], snap(0,hi(rAll),0.1), snap(0,hi(iaAll),50)};
rowTick = cellfun(@(v) [v(1) mean(v) v(2)], rowLim, 'UniformOutput', false);
rowTick{3} = [0 0.5 1]; rowTick{4} = [0 0.5 1]; rowTick{5} = [0 0.5 1];

%% ---------- bands ----------
bands = [];
if showBands
    xL = pct(S{1}.t); cmd = S{1}.fb_ON_Data.mtData.cmd_length(:).';
    rising = [false, diff(cmd) > 0] & (xL >= xlm(1) & xL <= xlm(2));
    d0 = diff([false, rising, false]);
    b0 = find(d0 == 1); b1 = find(d0 == -1) - 1;
    for q = 1:numel(b0)
        if b1(q) > b0(q), bands(end+1,:) = [xL(b0(q)), xL(b1(q))]; end %#ok<AGROW>
    end
end

%% ---------- draw ----------
fig = figure('Color','w','Units','centimeters','Position',[2 2 17 17], ...
             'PaperPositionMode','auto','Renderer','painters');
nR = 7; nC = 4;
mL = 0.13; mR = 0.02; mT = 0.10; mB = 0.06; hGap = 0.008; vGap = 0.028;
pw = (1 - mL - mR - (nC-1)*vGap)/nC;
ph = (1 - mT - mB - (nR-1)*hGap)/nR;

for c = 1:nC
    main = colSpec{c,1}; comp = colSpec{c,2};
    for rIdx = 1:nR
        ax = axes('Position',[mL + (c-1)*(pw+vGap), 1 - mT - rIdx*ph - (rIdx-1)*hGap, pw, ph]); %#ok<LAXES>
        hold(ax,'on');
        if ~isempty(comp), drawRow(ax, rIdx, S{comp}, pct, L0, col, lighten, lwLight, msz, true); end
        drawRow(ax, rIdx, S{main}, pct, L0, col, lighten, lw, msz, false);

        box(ax,'off'); set(ax,'FontSize',fs,'TickDir','out','Layer','top');
        yl = rowLim{rIdx}; ylim(ax, yl); xlim(ax, xlm); set(ax,'YTick', rowTick{rIdx});
        for q = 1:size(bands,1)
            hb = patch(ax, bands(q,[1 2 2 1]), [yl(1) yl(1) yl(2) yl(2)], col.band, 'EdgeColor','none');
            uistack(hb,'bottom');
        end
        ylim(ax, yl); xlim(ax, xlm);

        if c == 1, ylabel(ax, rowLabels{rIdx}, 'FontSize', fs); else, set(ax,'YTickLabel',[]); end
        if rIdx < nR, set(ax,'XTickLabel',[]); else, xlabel(ax,'% gait cycle','FontSize',fs); end
        if rIdx == 1
            title(ax, colTitles{c}, 'FontSize', fs, 'FontWeight','normal', ...
                  'HorizontalAlignment','left', 'Units','normalized', 'Position',[0 1.15 0]);
        end
    end
end

print(fig, fullfile(outDir,'FigS3.pdf'), '-dpdf','-vector');
exportgraphics(fig, fullfile(outDir,'FigS3.png'), 'Resolution', 300);
fprintf('wrote FigS3.{pdf,png} to %s\n', outDir);

%% ================= helpers =================
function drawRow(ax, rIdx, R, pct, L0, col, lighten, lw, msz, isComp)
    d = R.fb_ON_Data; sp = R.spindleResults;
    shade = @(c) ternary(isComp, lighten(c), c);
    switch rIdx
        case 1
            plot(ax, pct(R.t), d.mtData.cmd_length/L0, '-', 'Color', shade(col.len), 'LineWidth', lw);
        case 2
            plot(ax, pct(R.t), d.mtData.hs_length/L0,  '-', 'Color', shade(col.len), 'LineWidth', lw);
        case 3
            plot(ax, pct(R.t), d.sarcE.act, '-', 'Color', shade(col.alpha), 'LineWidth', lw);
        case 4
            % feedforward and feedback components, both dotted as in the figure
            if isfield(d,'sarcE_feedforward_component')
                plot(ax, pct(R.t), d.sarcE_feedforward_component, ':', 'Color', shade(col.alpha), 'LineWidth', lw+0.3);
            end
            if isfield(d,'sarcE_feedback_component')
                plot(ax, pct(R.t), d.sarcE_feedback_component, ':', 'Color', shade(col.alpha), 'LineWidth', lw+0.3);
            end
        case 5
            plot(ax, pct(R.t), d.sarcC.act, '-', 'Color', shade(col.gstat), 'LineWidth', lw);
        case 6
            plot(ax, pct(d.r_t), d.r, '-', 'Color', shade(col.r), 'LineWidth', lw);
        case 7
            x = pct(sp.t_firing); y = sp.r_IFR;
            ok = isfinite(x) & isfinite(y);       % r_IFR(1) is Inf by construction
            markers(ax, x(ok), y(ok), shade(col.r), msz, true);
    end
end

function h = markers(ax, x, y, c, sz, filled)
% Single-path circle markers -- see the header note.
    if filled
        h = plot(ax, x, y, 'o', 'MarkerSize', sz, 'MarkerFaceColor', c, ...
            'MarkerEdgeColor', 'none', 'LineStyle', 'none');
    else
        h = plot(ax, x, y, 'o', 'MarkerSize', sz, 'MarkerFaceColor', 'none', ...
            'MarkerEdgeColor', c, 'LineWidth', 0.75, 'LineStyle', 'none');
    end
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
