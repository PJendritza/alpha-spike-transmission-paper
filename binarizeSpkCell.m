function [spkBinary] = binarizeSpkCell(spkCell, startBinT, endBinT)
%binarizeSpkCell Function to create a binary matrix from spike time cell data


nTr = size(spkCell,1);
nTimesteps = round((endBinT-startBinT)*1000+1); % in ms

% preallocate binary array
spkBinary = false(nTr, nTimesteps);

for iTr = 1:nTr % convert to ms, rounded for indexing
isInRange = spkCell{iTr} > startBinT+0.001 & spkCell{iTr} < endBinT; % only the spikes in the range, plus 1ms safety margin to inclde spikes at the edge
spkCell{iTr} = round((spkCell{iTr}(isInRange)-startBinT)*1000);
spkBinary(iTr, spkCell{iTr}) = true;
end


end
