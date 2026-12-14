% MODEL_ACTIVATIONCURVE  Compute the pCa-to-activation curves of the three fibres.
%
% Every simulation converts between activation (fraction of maximum) and pCa
% using these curves, one per fibre: bag (gamma dynamic), chain (gamma static)
% and extrafusal (alpha). Each fibre is held isometric at 1300 nm for 1 s at
% 42 pCa levels (passive stiffness off); activation is the final fraction of
% bound myosin, normalized to its value at pCa 4.5, with pCa 9 set to 0.
%
% The deposited curve, data/model/ActCurveSim1_20260814.mat, was made by this
% script. getSimulationConfig.m names the curve every other script loads
% (config.ActCurveDate); to use a new one, change that date.
%
% Output   data/regenerated/ActCurveSim1<today>.mat
% Runtime  about 1 min (see README)
% Next     any simulation script

clear;
addpath(fileparts(fileparts(mfilename('fullpath'))));  % repository root first on the path
setupPaths();
paths = getProjectPaths();

time_step = 0.001; n = round(1/time_step);
d = zeros(1, n); t = 0:time_step:(n-1)*time_step;
pCaList = [9, 8.75, 8.5, 8.25, 8, 7.75, 7.5, 7.25 linspace(7,5.5,30), 5.25, 5, 4.75, 4.5];
hsGen = 1300;   % half-sarcomere length for the isometric holds, nm

nP = numel(pCaList);
fracB = nan(1,nP); fracC = nan(1,nP); fracE = nan(1,nP);
for i = 1:nP
    sB = getDefaultSarcB(); sB.hs_length = hsGen; sB.cmd_length = hsGen; sB.k_passive = 0;
    sC = getDefaultSarcC(); sC.hs_length = hsGen; sC.cmd_length = hsGen; sC.k_passive = 0;
    sB.pCa = pCaList(i)*ones(size(t)); sC.pCa = pCaList(i)*ones(size(t));
    [~, dataB, ~, dataC] = sarcSimDriverIntrafusal20250627(t, d, sB, sC);
    fracB(i) = dataB.f_bound(end); fracC(i) = dataC.f_bound(end);

    sE = getDefaultSarcE(); sE.hs_length = hsGen; sE.cmd_length = hsGen; sE.k_passive = 0;
    sE.isTendon = 0; sE.passive_force_mode = 'linear';
    sE.pCa = pCaList(i)*ones(size(t));
    [~, mtData] = musTenDriver20250627(t, d, sE);
    fracE(i) = mtData.f_bound(end);
    if mod(i, 10) == 0, fprintf('%d/%d pCa levels done\n', i, nP); end
end

fracBoundNormB = fracB / max(fracB); fracBoundNormB(1) = 0;
fracBoundNormC = fracC / max(fracC); fracBoundNormC(1) = 0;
fracBoundNormE = fracE / max(fracE); fracBoundNormE(1) = 0;

outDir = paths.regenerated;
if ~exist(outDir, 'dir'), mkdir(outDir); end
dateStr = datestr(now, 'yyyymmdd');
outFile = fullfile(outDir, sprintf('ActCurveSim1%s.mat', dateStr));
save(outFile, 'fracBoundNormC', 'fracBoundNormB', 'fracBoundNormE', 'pCaList');
fprintf('saved %s\nto use it, set config.ActCurveDate in functions/getSimulationConfig.m\n', outFile);
