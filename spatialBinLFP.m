function lfp_binned = spatialBinLFP(lfpdata, binSize)
% lfpdata: [nChannels x nTimePoints]
% binSize: how many channels to average (e.g., 2 for 40 µm if 20 µm spacing)

[nCh, nT] = size(lfpdata);
nBins = floor(nCh / binSize);

lfp_binned = zeros(nBins, nT);

for i = 1:nBins
    chIdx = (i-1)*binSize + (1:binSize);
    lfp_binned(i, :) = mean(lfpdata(chIdx, :), 1);
end