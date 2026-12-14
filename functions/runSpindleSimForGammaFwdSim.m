function [r_t, hsL, mL, r, rs, rd, hsB, dataB, hsC, dataC] = runSpindleSimForGammaFwdSim(t, sarcC, sarcB, mtData, syncStartLength)
% RUNSPINDLESIMFORGAMMAFWDSIM  Run the spindle (bag + chain) for a given fascicle length trace.
%
%   [r_t, hsL, mL, r, rs, rd, hsB, dataB, hsC, dataC] = ...
%       runSpindleSimForGammaFwdSim(t, sarcC, sarcB, mtData)
%
% The intrafusal fibres follow the extrafusal half-sarcomere length in mtData,
% driven by the gamma static (sarcC, chain) and gamma dynamic (sarcB, bag)
% pCa traces. Returns the receptor potential r (with its static rs and dynamic
% rd parts) and the fibre simulation outputs.
%
% syncStartLength (optional, default true): start the intrafusal fibres at the
% extrafusal length (syncIntrafusalStartLength). false starts them at the
% model's default 1250 nm instead; that is only used to reproduce the Figure 2
% D-E sweep exactly as published (see simulations/fig2DE_gammaStaticSweep.m).

if nargin < 5 || syncStartLength
    [sarcB, sarcC] = syncIntrafusalStartLength(sarcB, sarcC, mtData);
end

delta_cdlI = [0 diff(mtData.hs_length)];
[hsB, dataB, hsC, dataC] = sarcSimDriverIntrafusal20250627(t, delta_cdlI(1,:), sarcB, sarcC);
[r_t, hsL, mL, r, rs, rd] = sarc2spindle_20240310(dataB, dataC, 0.6, 1.1, 0.1, 0, 0);
end
