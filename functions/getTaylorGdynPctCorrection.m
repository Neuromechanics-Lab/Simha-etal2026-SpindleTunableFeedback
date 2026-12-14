function [pctMain, info] = getTaylorGdynPctCorrection(pctRaw, datasetNo, mode, offsetPctOverride)
% Put a Taylor gamma-dynamic x-coordinate onto the MAIN panels' cycle axis.
%
%   [pctMain, info] = getTaylorGdynPctCorrection(pctRaw, datasetNo)
%   [pctMain, info] = getTaylorGdynPctCorrection(pctRaw, datasetNo, mode)
%   [pctMain, info] = getTaylorGdynPctCorrection(pctRaw, datasetNo, mode, offsetPct)
%
% WHY THIS EXISTS
% ---------------
% Each Taylor dataset is digitized from THREE published panels:
%   panel 1  gamma static + EMG + ankle angle
%   panel 2  ankle angle + Ia firing
%   panel 3  EMG + GAMMA DYNAMIC + ankle angle
%
% Panels 1 and 2 are the SAME trial, so their channels overlay directly.
% Panel 3 is a DIFFERENT trial, so gamma dynamic needs placing on the others'
% axis. Only two things are needed, and only one of them is certain.
%
% THE OFFSET (established)
% ------------------------
% The panels use different x = 0 conventions:
%   panels 1-2   x = 0 is the start of ANGLE INCREASE  (stretch)
%   panel 3      x = 0 is the start of ANGLE DECREASE  (shortening)
% Those are half a cycle apart, so the offset is +50% of cycle. Verified
% against the digitized main-panel angle in BOTH datasets: at x = 0 the angle
% rises (84.2 -> 90.2 for dataset 1, 89.5 -> 92.8 for dataset 2) and at x = 50%
% it falls (95.7 -> 90.2, 91.1 -> 90.3). This is why the original scripts
% carried a hardcoded +50, and it applies to BOTH datasets, not just the first.
%
% THE RESCALE (⚠ UNRESOLVED -- see mode)
% --------------------------------------
% Panel 3's trial ran at a different gait-cycle duration from panels 1-2:
%
%     dataset   panels 1-2 (T_main)   panel 3 (T_gdyn)
%        1           640 ms               735 ms
%        2           800 ms               740 ms
%
% Whether that matters depends on something the data cannot tell us:
%
%   mode = 'phase'  (DEFAULT, and what the manuscript uses)
%       Each panel's x axis is already "% of THAT trial's own cycle", so phase
%       is normalised on both and a feature at 57% of one is at 57% of the
%       other. No rescale. This is right if the gamma-dynamic burst is
%       PHASE-LOCKED to the step cycle -- i.e. it occupies the same fraction of
%       the cycle however fast the animal walks.
%
%   mode = 'time'
%       pctMain = pctRaw * (T_gdyn / T_main) + offset. This is right if the
%       burst has a fixed ABSOLUTE duration -- e.g. set by a fixed neural
%       delay -- so that it occupies a smaller fraction of a longer cycle.
%
% ⚠ WE DO NOT KNOW WHICH IS CORRECT. Distinguishing phase-locking from
% time-locking needs the same drive observed across several cycle durations,
% and there are only these two trials. 'phase' is the default because
% phase-locking is the conventional assumption for locomotor fusimotor drive
% and because it leaves the digitized phase untouched -- not because it has
% been demonstrated. Anything downstream that depends on gamma-dynamic timing
% inherits this assumption and should say so.


    P = struct('mainPeriod_ms', {640, 800}, ...
               'gdynPeriod_ms', {735, 740}, ...
               'offsetPct',     {50, 50});
    if ~ismember(datasetNo,[1 2]), error('datasetNo must be 1 or 2'); end
    if nargin < 3 || isempty(mode), mode = 'phase'; end
    if ~ismember(mode,{'phase','time'})
        error('mode must be ''phase'' (no rescale) or ''time'' (period rescale)');
    end

    info = P(datasetNo);
    info.mode = mode;
    switch mode
        case 'phase', info.scale = 1;
        case 'time',  info.scale = info.gdynPeriod_ms / info.mainPeriod_ms;
    end
    info.offsetSource = ['panel x=0 conventions differ by half a cycle ' ...
                         '(main = start of stretch, gdyn = start of shortening)'];
    if nargin >= 4 && ~isempty(offsetPctOverride)
        info.offsetPct = offsetPctOverride;
        info.offsetSource = 'supplied by caller';
    end
    pctMain = pctRaw * info.scale + info.offsetPct;
end
