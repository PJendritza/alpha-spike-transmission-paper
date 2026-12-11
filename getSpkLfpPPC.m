function getSpkLfpPPC(sessID)
% analysis for spike field phase locking calculation 
% the initial LFP code is identical to getFLIPlfp.m
% P. Jendritza July 2025


rndSessNum = str2double(strjoin(regexp(sessID, '\d', 'match'), ''));
rng(rndSessNum); % for reproducibility 

% load the spike data
[cfg, clu, spkMeta, nidaq, bhv, tr] = loadSession(sessID, 'CSDflashTask_01'); 

% selection of good clusters
cluSel = clu.n_spikes>1000 & clu.pctRefr<2  & clu.ch<cfg.topChanM & clu.ch>cfg.botChanM & ~clu.isDoublCountedUnit; % & clu.Amplitude>0
    selCluIDs = clu.cluster_id(cluSel)';
    selCluInds = find(cluSel)';
    nSelClu = numel(selCluIDs);

% Get the name of the lf.meta file in the folder
metafileList = dir(fullfile(cfg.datapathRaw, '*.lf.meta'));

[lfMeta] = SGLX_readMeta.ReadMeta(metafileList.name, cfg.datapathRaw); % load ap meta data

lfGain          = str2double(lfMeta.imChan0lfGain);   % Gain applied to LF signal
adcRangeVolts   = str2double(lfMeta.imAiRangeMax);    % Max input range of ADC in volts
adcMaxInt       = str2double(lfMeta.imMaxInt);        % Max integer value of ADC (typically 512)

% Compute scale factor (from raw int16 to microvolts)
scaleFactor_uV = (adcRangeVolts / adcMaxInt) / lfGain * 1e6;  % µV per bit, % coversion: voltData_uV = rawData * scaleFactor_uV;

% load lfp data via memory mapping
fparams.dataDirProcessed = cfg.datapath;
fparams.dataDirRaw = cfg.datapathRaw;
fparams.fileName = ['session01_g0_tcat.' cfg.probeNr_imec '.lf.bin'];

fparams.dataType = 'int16';            % Data type of .dat file
fparams.nCh = 385;

fileName = fullfile(fparams.dataDirRaw, fparams.fileName);
filenamestruct = dir(fileName);


dataTypeNBytes = numel(typecast(cast(0, fparams.dataType), 'uint8')); % determine number of bytes per sample
nSamp = filenamestruct.bytes/(fparams.nCh*dataTypeNBytes);  % Number of samples per channel
mmf = memmapfile(fileName, 'Format', {fparams.dataType, [fparams.nCh nSamp], 'x'});
chMap = double(readNPY(fullfile(fparams.dataDirProcessed, 'channel_map.npy'))+1);               % Order in which data was streamed to disk; must be 1-indexed for Matlab

channel_positions = readNPY(fullfile(fparams.dataDirProcessed, 'channel_positions.npy'));
channel_depth = channel_positions(:,2);

fsLFP = 2500; % Hz
stLPF = 1/fsLFP;

nCh = fparams.nCh;
allChns = 1:nCh;

nonConnected_channels = allChns(~ismember(allChns, chMap)); % find missing channels

timeXlfp_full = stLPF:stLPF:stLPF*nSamp;

%% first, identify top most good channel (same as in getFLIPlfp.m)

toT   = timeXlfp_full(end); % to this time
fromT =  toT-60; % from from this time, in seconds

fromS = find(timeXlfp_full>=fromT,1,'first');
toS = find(timeXlfp_full<=toT,1,'last');

lfpdataL = single(mmf.Data.x(1:nCh, fromS:toS)); % Extract all channels at once

lfpdataL = lfpdataL-median(lfpdataL,2); % subtract median for offset correction

for il = 1:size(lfpdataL,1)-1
    corrlf(il) = corr(lfpdataL(il,:)',lfpdataL(il+1,:)'); % Statistics and Machine Learning Toolbox
end

topGoodCh = find(corrlf>0.98, 1, 'last');

if isempty(topGoodCh) || topGoodCh<350
    error('top channel detection problem')
end

ltime = timeXlfp_full(fromS:toS);


%% load short epochs of the lfp via mem map

epochDur = 2;  % duration of one epoch in seconds

toT_total   = timeXlfp_full(end);        % to this time
fromT_total = toT_total - 60*10;         % from this time, in seconds (last 10 mins of data is resting data, gray screen)

all_toTs   = fromT_total + epochDur : epochDur : toT_total;  % all end load times (epochs end)
all_fromTs = all_toTs - epochDur;                            % all start load times (epochs start)

nEpochs = numel(all_toTs);
figure
for iEp = 1:nEpochs

    disp(['epoch ' num2str(iEp) ' of ' num2str(nEpochs)]);

    toT    =  all_toTs(iEp); % to this time
    fromT  =  all_fromTs(iEp); % from from this time, in seconds

    fromS = find(timeXlfp_full>=fromT,1,'first');
    toS = find(timeXlfp_full<=toT,1,'last');

    nSampLoad = numel(fromS:toS);

    xtime = timeXlfp_full(fromS:toS);

    lfpdata = nan(nCh, nSampLoad, 'double'); % preallocate

    % Vectorized loading of LFP data
    lfpdata = mmf.Data.x(1:nCh, fromS:toS); % Extract all channels at once
    lfpdata = double(lfpdata); % convert to double
    lfpdata = lfpdata * scaleFactor_uV; % convert to microvolts
    lfpdata = lfpdata-median(lfpdata,2); % subtract median for offset correction

    lfpdata = interp1(chMap, lfpdata(chMap,:), 1:nCh, 'linear', 'extrap');

    lfpdata = lfpdata - lfpdata(topGoodCh,:);


    % temporal downsampling
    temporal_decimation_factor = 2.5;   % 2.5x downsampling (from 2.5kHz to 1kHz)
    [p, q] = rat(1 / temporal_decimation_factor);  % resample(x, p, q) = downsample by (q/p) = factor
    lfpdata = resample(lfpdata', p, q)'; % resample along time dim
    fsLFPd = fsLFP/temporal_decimation_factor;

    % detect and interpolate bad channels? (currently not implemented)

    % average the two horizontal pairs (optional)
    spatial_decimation_factor = 1;
    lfpdata = spatialBinLFP(lfpdata, spatial_decimation_factor);  % average every 2 channels → 40 µm
    nChd = size(lfpdata,1); % new channel number after downsampling

    chMapD = 1:nChd;

    if spatial_decimation_factor == 2
    channelDepth_d = linspace(20, 20*nChd, nChd)'; % new channel depth vector
    elseif spatial_decimation_factor == 1
        channelDepth_d = channel_depth;
    else

        error('choose a different spatial decimation factor (1 or 2)')
    end

    % padd lfp for spatial smoothing
    padSize = 100;  % number of rows to pad (same as filter size ideally)
    lfp_padded = padarray(lfpdata, [padSize 0] , 'replicate', 'both');

    % Create Gaussian filter
    sigma_um_smooth = 200; % one sigma in microns
    sigma_nCh_smooth = sigma_um_smooth/20; % one sigma in channels

    SF = fspecial('gaussian', [padSize 1], sigma_nCh_smooth);  % spatial filter

    % Apply spatial smoothing
    lfpdata_smooth = conv2(lfp_padded, SF, 'same');

    % Remove the padded rows to return to original size
    lfpdata = lfpdata_smooth(padSize+1:end-padSize, :);

    % get spikes here for spike field locking
    spikesBinary = binarizeSpkCell(clu.spkTU(selCluInds,:), fromT, toT); % zeros and ones, clusters x time

    if iEp == 1 % preallocate
        lfpdata_all = nan(size(lfpdata,1), size(lfpdata,2), nEpochs, 'double');
        spikesBinary_all = false(size(spikesBinary,1), size(spikesBinary,2), nEpochs);
    end

    lfpdata_all(:,:,iEp) = lfpdata;
    spikesBinary_all(:,:,iEp) = spikesBinary;


do_plot = false; % optionl plot for data visual of each epoch

if do_plot == true

% phase spiking analysis

% Step 1: average LFP across all channels
lfpAvg = mean(lfpdata, 1);  % [1 x time]

% Step 2: narrow bandpass filter around 11 Hz with antisymmetric padding
filtBand = [11-5 11+5];  % Hz
[b,a] = butter(4, filtBand / (fsLFPd/2), 'bandpass');

lfpMean = lfpAvg(:);  % ensure column

% Antisymmetric padding
padLen = 500;  % samples to pad on each side (e.g. 500 ms if fs = 1000)
pre  = 2*lfpMean(1) - lfpMean((padLen+1):-1:2);
post = 2*lfpMean(end) - lfpMean(end-1:-1:end-padLen);
padded = [pre; lfpMean; post];

% Filter
filtPadded = filtfilt(b, a, padded);

% Remove padding
lfpFilt = filtPadded(padLen+1:end-padLen);


% Step 3: compute Hilbert phase
lfpPhase = angle(hilbert(lfpFilt));  % phase in radians [–π, π]

% Step 4: collect all spike time indices (pooled over units)
pooledSpikes = sum(spikesBinary, 1);         % [1 x time], spike count per ms across all units
spikeTimes = find(pooledSpikes);             % indices of spikes
spikePhases = lfpPhase(spikeTimes);          % phase at spike times

% Step 5: bin phases
nBins = 18;
binEdges = linspace(-pi, pi, nBins+1);
[spikeCounts, ~, binIDs] = histcounts(spikePhases, binEdges);

% Step 6: normalize to get spike rate per bin
phaseRates = spikeCounts / (sum(pooledSpikes)/fsLFPd);  % spikes per second per bin (approx)

% Step 7: plot
binCenters = (binEdges(1:end-1) + binEdges(2:end))/2;

subplot(2,3,1)
polarplot([binCenters binCenters(1)], [phaseRates phaseRates(1)], 'k-', 'LineWidth', 1.5)
title('Spike rate vs. 11 Hz phase')

% plot to show lfp and spikes for each epoch
subplot(2,3,[2 3 5 6])
cluChs = clu.ch(selCluInds);
imagesc(xtime,allChns, lfpdata)
[unitIdx, timeIdx] = find(spikesBinary);     % get spike coordinates
times = fromT + (timeIdx - 1) / 1000;          % convert to seconds
hold on;
plot(times, cluChs(unitIdx), '.w', 'MarkerSize', 6);  % use channel as y-axis
set(gca, 'YDir','normal')
colormap(crameri('berlin'))
ylabel('Channel Nr.')
xlabel('Recording time (s)')
set(gcf,'Color','w')
set(gca, 'TickDir', 'out');
box off
title(cfg.sessionID, 'Interpreter', 'none');

% Compute total firing rate across all units (pooled spikes)
fs = 1000;  % original spike binary sampling rate (Hz)
rate = sum(spikesBinary, 1);  % total spike count per ms across units

% Smooth the firing rate
rateSmooth = gaussSmooth(rate, fs, 5);  % 100 ms sigma smoothing

% Rescale to match channel axis for overlay
rateScaled = rescale(rateSmooth, 0, 1);
lfpfiltScaled = rescale(lfpFilt, -1, 1);

% Generate time vector for x-axis
rateTime = fromT + (0:numel(rateSmooth)-1)/fs;

plot(rateTime, 80*rateScaled+10, 'w-', 'LineWidth', 1.2);
plot(rateTime, 25*lfpfiltScaled+350, 'w-', 'LineWidth', 1.2);
 
% Compute cross-correlation
[maxLag_ms] = 500;  % max lag in milliseconds
maxLag_samples = round(maxLag_ms * fs / 1000);

[xc, lags] = xcorr(rateScaled, lfpfiltScaled, maxLag_samples, 'coeff');

% Plot
subplot(2,3,[4])

plot(lags, xc, 'k', 'LineWidth', 1.5);
xlabel('Lag (ms)');
ylabel('Cross-correlation');
title('Spike rate vs. LFP phase signal (11 Hz)');
grid on

pause
clf
end % plot case end

    % do FFT

    fpass = [1 250];          % Frequency range of interest
    nChans = size(lfpdata, 1);
    nSamples = size(lfpdata, 2);

    % FFT setup

    nFFT = fsLFPd;  % gives 1 Hz resolution if data is 1 second long

    powfreqs = fsLFPd*(0:(nFFT/2))/nFFT;   % Frequency vector
    fIdx = (powfreqs >= fpass(1)) & (powfreqs <= fpass(2));

    % Compute FFT for all channels at once
    fftVals = fft(lfpdata, nFFT, 2);                  % [nChans x nFFT]
    psd = abs(fftVals(:,1:nFFT/2+1)).^2;              % [nChans x freqs]

    % Setup storage on first loop
    if iEp == 1
        nFreqs = sum(fIdx);
        pow.data = zeros(nChans, nFreqs, nEpochs);  % [ch × freq × epoch]
        pow.freqs = powfreqs(fIdx);
    end

    % Compute FFT for this epoch
    fftVals = fft(lfpdata, nFFT, 2);                     % [nChans x nFFT]
    psd = abs(fftVals(:,1:nFFT/2+1)).^2;                 % Power spectrum

    % Store selected band into output
    pow.data(:, :, iEp) = psd(:, fIdx);                  % [nChans x freqs]


end % end lfp processing and epoching loop

pow.data_mean = mean(pow.data, 3);
pow.data_std = std(pow.data, 0, 3);

nBoot = 200;
[pow.data_booCI_low, pow.data_booCI_up] = getPOWbootCI(pow.data, nBoot, [1 99]); % get 99th %tile boot CIs


%%


ppc = [];
% now calc ppc per unit with the lfp  epoched and cleand in chunks.

    % Loop over selected clusters to calc ppc
for iClu = 1:nSelClu

% === Track and estimate runtime ===
if iClu == 1
    tic;  % start global timer
    tStart = tic;  % time for this iteration
else
    tElapsed = toc(tStart);  % time for last iteration
    meanTime = toc / (iClu - 1);  % average time per iteration
    remaining = (nSelClu - iClu + 1) * meanTime;
    fprintf('Estimated remaining time: %.1f minutes (%.1f sec per unit)\n', remaining/60, meanTime);
    tStart = tic;  % restart for current iteration
end


    thisCluID = selCluIDs(iClu); 
    thisCluInd = find(clu.cluster_id == thisCluID);

     thisCluLFPCh = clu.ch(thisCluInd); % lfp channel at the location of this unit
     theseCluLFPChForPPC = [-3 +3] + thisCluLFPCh; % lfp chnannels top and bootom of the unit (sparing the central ones to reduce spike components)
     theseCluLFPChForPPC = max(1, min(theseCluLFPChForPPC, size(lfpdata_all,1))); % cap between 1 and 385

    fprintf('PPC cluster %d of %d (ID: %d)\n', iClu, nSelClu, thisCluID);

ppc.thisCluID(iClu) = thisCluID; 
ppc.thisCluInd(iClu) = thisCluInd; 
ppc.thisCluLFPCh(iClu) = thisCluLFPCh; 
ppc.theseCluLFPChForPPC{iClu} = theseCluLFPChForPPC; 

ppc.uniqueUID{iClu} = [sessID '_' num2str(thisCluID)]; % construct the full unique ID 


% Define parameters
Params.nLags = 0;
Params.LFPwin = 500;
Params.Method = 0;
Params.nCycle = 6;
Params.errorType = 'CI95';
Params.ploterror = 1;
Params.shuffleMethod = 'circshift';
Params.nShuffle = 200; 
Params.nBoot = 200;
Params.Fs = fsLFPd;
Params.nfft = 512*2;
Params.SkipPeriod = 0;
Params.fpass = [0.5 85];

% Run PPC calculation
% Input:
% spks = trials x times array of spikes (0 or 1)
% lfp  = trials x times array of lpf

spks = squeeze(spikesBinary_all(iClu,:,:))';
lfp = squeeze(mean(lfpdata_all(theseCluLFPChForPPC,:,:)))'; % use mean, sparing the center one

nspks = sum(spks(:));
if nspks<10
    disp('Not enough spikes (<10)')

ppc.data{iClu, :} = NaN; 
ppc.err{iClu, :} = NaN;
ppc.nspks(iClu) = nspks;
ppc.enoughSpks(iClu) = false;
else


[PPC, PPCSE, PPCfreqs, PPCnull] = fastPPCshuffle(spks, lfp, Params);

% Compute shuffle mean and CI
shufMean = mean(PPCnull, 1);
switch lower(Params.errorType)
    case 'ci95'
        shufCI = prctile(PPCnull, [2.5 97.5]);
    case 'ci99'
        shufCI = prctile(PPCnull, [0.5 99.5]);
end

% Compute empirical p-values per frequency
pvals = mean(bsxfun(@ge, PPCnull, PPC), 1);  % PPCnull > PPC

% FDR correction (Benjamini-Hochberg)
[~, ~, ~, adj_p] = fdr_bh(pvals, 0.05);  

% Get significant freqs
sigFreqs = PPCfreqs(adj_p < 0.05);

% Save threshold and shuffled PPC


ppc.data{iClu, :} = PPC;
ppc.err{iClu, :} = PPCSE;
ppc.shufMean{iClu, :} = shufMean;
ppc.shufCI{iClu, :} = shufCI;
ppc.nspks(iClu) = nspks;
ppc.enoughSpks(iClu) = true;
ppc.pvals(iClu, :) = pvals(:);
ppc.adj_p(iClu, :) = adj_p(:);

plotEnabled = false;

if plotEnabled == true
 figure('Color','w','Position',[200, 200, 400, 400]);
% Subplot 1: PSD with Bootstrap CI
subplot(2,1,1)
h1 = shadedErrorBar(pow.freqs, squeeze(pow.data_mean(thisCluLFPCh,:)), ...
    [squeeze(pow.data_booCI_up(thisCluLFPCh,:) - pow.data_mean(thisCluLFPCh,:))', ...
     squeeze(pow.data_mean(thisCluLFPCh,:) - pow.data_booCI_low(thisCluLFPCh,:))'], ...
    'lineProps', {'Color', [0 0.2 0.2], 'LineWidth', 1.5}, ...
    'patchSaturation', 0.3); % Adjust patch transparency

axis padded
xlim([0 80])
xlabel('Frequency (Hz)');
ylabel('PSD');
set(gca, 'TickDir', 'out');
box off

% Custom legend for PSD
hLine1 = h1.mainLine; % The main line (mean)
hPatch1 = h1.patch;   % The shaded area (CI)
legend([hLine1, hPatch1], {'PSD ± boot CI'}, 'Location', 'northeast');

title([cfg.sessionID  ' cluID ' num2str(thisCluID) ], 'Interpreter', 'none');

% Subplot 2: PPC with Bootstrap SE and Shuffled CI
subplot(2,1,2)

% Real PPC ± SE
if strcmpi(Params.errorType, 'ci95') || strcmpi(Params.errorType, 'ci99')
    % PPCSE is 2xN: [lower; upper]
    errLow = PPC - PPCSE(1,:);
    errHigh = PPCSE(2,:) - PPC;
    PPCerrAsym = [errHigh; errLow];  % must be 2xN for shadedErrorBar
else
    PPCerrAsym = PPCSE;  % symmetric SE case
end

h2 = shadedErrorBar(PPCfreqs, PPC, PPCerrAsym, ...
    'lineProps', {'Color', [0 0.4 0.8], 'LineWidth', 1.5}, ...
    'patchSaturation', 0.3);


hold on;

% Plot shuffle ± CI band
h3 = shadedErrorBar(PPCfreqs, shufMean, ...
    [shufCI(2,:) - shufMean; shufMean - shufCI(1,:)], ...
    'lineProps', {'Color', [0.5 0.1 0.1], 'LineStyle', '--'}, ...
    'patchSaturation', 0.2);

xlabel('Frequency (Hz)');
ylabel('PPC');
set(gca, 'TickDir', 'out');
box off
axis padded
xlim([0 80])

% Determine PPC label based on error type
switch lower(Params.errorType)
    case 'se'
        ppcLabel = 'PPC ± SE';
        shufLabel = 'Shuffled ± 2×SD';
    case 'ci95'
        ppcLabel = 'PPC ± 95% CI';
        shufLabel = 'Shuffled ± 95% CI';
    case 'ci99'
        ppcLabel = 'PPC ± 99% CI';
        shufLabel = 'Shuffled ± 99% CI';
    otherwise
        ppcLabel = 'PPC ± SE';
        shufLabel = 'Shuffled ± CI';
end

yyy = ylim;

if ~isempty(sigFreqs)
plot(sigFreqs, yyy(2), '*k' ,'markersize', 2)
end

legend([h2.mainLine, h2.patch, h3.mainLine, h3.patch], ...
    {'PPC mean', ppcLabel, 'Shuffled mean', shufLabel}, ...
    'Location', 'northeast');


 drawnow
 % pause
end
 
end

end


ppc.freqs = PPCfreqs; % store frequencies


%% save relevant data

ppc.cfg = cfg;
ppc.sessID = sessID;
ppc.Params = Params; 
ppc.topGoodCh = topGoodCh;
ppc.nEpochs = nEpochs;
ppc.epochDur = epochDur; 

ppc.pow.data_mean = pow.data_mean;
ppc.pow.data_std = pow.data_std;

ppc.pow.freqs = pow.freqs;

ppc.pow.data_booCI_nBoot = nBoot;
ppc.pow.data_booCI_low = pow.data_booCI_low;
ppc.pow.data_booCI_up  = pow.data_booCI_up;


saveDataOpt = true;

        fileName =   [cfg.sessionID  '_PPCStruct'  '.mat'];
        baseDir = fullfile( cfg.codeDir, 'statistics', 'output');
        folderName = cfg.sessionID;  
        targetDirStats = fullfile(baseDir, folderName);

    if  saveDataOpt
        % Check if the folder exists
        if ~exist(targetDirStats, 'dir')
            % If the folder does not exist, create it
            mkdir(targetDirStats);
            disp('Created session folder in statistics\output')
        end
        save(fullfile(targetDirStats, fileName), 'ppc')
    end


    % 
    % 
    % 
    % 
    % 
    % 


end
