function [STAall, isValid] = getSTAkeep(lcs, offset, contData)
% getSTAkeep - spike-triggered data extraction without averaging
% Keeps all triggers, inserts NaNs if window exceeds data boundaries.
%
% INPUTS:
%   lcs      : vector of event/spike locations (in samples)
%   offset   : number of samples before and after each event
%   contData : continuous data (1D vector)
%
% OUTPUT:
%   STAall   : [nTriggers x (2*offset+1)] matrix of aligned segments
%              NaNs are inserted where the window exceeds data boundaries
%   isValid  : logical [nTriggers x 1], true if the entire window was valid
%
% Patrick Jendritza Sep 2025

nTrig = numel(lcs);
win   = -offset:offset;
nWin  = numel(win);

STAall = nan(nTrig, nWin, 'single'); % preallocate with NaNs
isValid = true(nTrig,1);

for i = 1:nTrig
    idx = lcs(i) + win;
    validMask = idx >= 1 & idx <= numel(contData);
    if all(validMask)
        STAall(i,:) = contData(idx);
    else
        STAall(i,validMask) = contData(idx(validMask));
        isValid(i) = false; % mark as invalid if any sample was out of range
    end
end

end
