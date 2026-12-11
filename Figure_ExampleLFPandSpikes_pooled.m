% Example LFP and spike traces from one penetration.
% analysis for spike field phase locking calculation 
% the initial LFP code is identical to getFLIPlfp.m
% P. Jendritza July 2025

sessID = 'Coal_250110_imec0';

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

topChanM = cfg.topChanM;
botChanM = cfg.botChanM;

epochDur = 2;  % duration of one epoch in seconds

toT_total   = timeXlfp_full(end);        % to this time
fromT_total = toT_total - 60*10;         % from this time, in seconds (last 10 mins of data is resting data, gray screen)

all_toTs   = fromT_total + epochDur : epochDur : toT_total;  % all end load times (epochs end)
all_fromTs = all_toTs - epochDur;                            % all start load times (epochs start)

nEpochs = numel(all_toTs);

figure('Color','w','Position',[100 100 1200 400]); hold on;

for iEp = 27 %1:nEpochs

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


do_plot = true; % optionl plot for data visual of each epoch

if do_plot == true

% phase spiking analysis

% Purpose: choose LFP preprocessing mode manually.

preprocMode = 'detrend';   % 'filter', 'detrend', or 'none'

lfpAvg  = mean(lfpdata, 1, 'omitnan');
lfpMean = lfpAvg(:);

switch lower(preprocMode)

    case 'filter'
        filtBand = [11-5 11+5];  % Hz
        [b,a] = butter(4, filtBand / (fsLFPd/2), 'bandpass');

        padLen = 500;
        padLen = min(padLen, numel(lfpMean)-2);

        pre  = 2*lfpMean(1)   - lfpMean((padLen+1):-1:2);
        post = 2*lfpMean(end) - lfpMean(end-1:-1:end-padLen);

        padded = [pre; lfpMean; post];
        filtPadded = filtfilt(b, a, padded);
        lfpProc = filtPadded(padLen+1:end-padLen);

    case 'detrend'
        lfpProc = detrend(lfpMean);

    case 'none'
        lfpProc = lfpMean;

    otherwise
        error('Unknown preprocMode: %s. Use filter, detrend, or none.', preprocMode)
end

lfpFilt = lfpProc; % Processed LFP used below.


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


% Add LFP colorbar in microvolts
cb = colorbar;
cb.Label.String = 'LFP (\muV)';
cb.Label.Interpreter = 'tex';
cb.TickDirection = 'out';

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


ylim([100 386])

plot(rateTime, 40*rateScaled+340, 'w-', 'LineWidth', 1.2);
plot(rateTime, 20*lfpfiltScaled+125, 'w-', 'LineWidth', 1.2);
 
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


end % plot case end


end % end lfp processing and epoching loop


%%
subplot(2,3,[2 3 5 6])
% Purpose: add time and depth scale bars.

ax = gca;

x0 = fromT + 0.05;      % scale bar x-position in seconds
y0 = 115;               % scale bar y-position in channel units

timeBar_s = 0.2;        % 0.2 s
depthBar_mm = 0.5;      % 0.5 mm

chPer100um = 10;        % 10 channels = 100 µm
chPerMm = chPer100um * 10;
depthBar_ch = depthBar_mm * chPerMm;   % 0.5 mm = 50 channels

plot([x0 x0+timeBar_s], [y0 y0], 'w-', 'LineWidth', 3)
plot([x0 x0], [y0 y0+depthBar_ch], 'w-', 'LineWidth', 3)

text(x0+timeBar_s/2, y0-8, '0.2 s', ...
    'Color','w', 'HorizontalAlignment','center', 'VerticalAlignment','top')

text(x0-0.02, y0+depthBar_ch/2, '0.5 mm', ...
    'Color','w', 'HorizontalAlignment','right', 'VerticalAlignment','middle', ...
    'Rotation',90)


%%

%% save POW and PPC figure  

% save figure as true vector PDF

figPath = 'figures';  % Figure PDF output directory.

fullFigname = ['Figure_ExampleLFPandSpikes' '.pdf'];
set(gcf,'Color','w')   % ensure white background

exportgraphics(gcf, fullfile(figPath,fullFigname), ...
    'ContentType','vector', ...
    'BackgroundColor','white')
