function getCleanLFP(sessID)

% process LFP dat batch wise
% - downsample to 1kHz
% - rereferencing
% - spatial smoothing
% - currently only storing the mean LFP accross all channels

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

% identify top most good channel (same as in getFLIPlfp.m)
toT   = timeXlfp_full(end); % to this time
fromT =  toT-60; % from from this time, in seconds

fromS = find(timeXlfp_full>=fromT,1,'first');
toS = find(timeXlfp_full<=toT,1,'last');

lfpdataL = single(mmf.Data.x(1:nCh, fromS:toS)); % Extract all channels at once

lfpdataL = lfpdataL-median(lfpdataL,2); % subtract median for offset correction

for il = 1:size(lfpdataL,1)-1
    corrlf(il) = corr(lfpdataL(il,:)',lfpdataL(il+1,:)');
end

topGoodCh = find(corrlf>0.98, 1, 'last');

if isempty(topGoodCh) || topGoodCh<350
    error('top channel detection problem')
end

ltime = timeXlfp_full(fromS:toS);


%% Estimate voltage offsets for all channels

sizeMin = 2; % take the first and last 5 mins of the full recording
winSamp = sizeMin * 60 * fsLFP;  % samples in 2 minutes
nSamp = size(mmf.Data.x, 2);  % total number of samples

% Read first and last 2 minutes
seg1 = single(mmf.Data.x(:, 1:winSamp)) * scaleFactor_uV;
seg2 = single(mmf.Data.x(:, end - winSamp + 1:end)) * scaleFactor_uV;

% Combine and compute median across time (dim 2)
combined_seg = [seg1, seg2];

chMedians = median(double(combined_seg), 2);  % 1 value per channel
clear seg1 seg2 combined_seg


%% process lfp with overlapping and padded epochs

% Temporal downsampling factor
temporal_decimation_factor = 2.5;   % 2.5x downsampling (from 2.5kHz to 1kHz)

% Bandpass filter
frq1 = 1; frq2 = 120;
filterOrder = 4;
[b, a] = butter(filterOrder, [frq1 frq2]/(fsLFP/2), 'bandpass');


epochDur = 100; % in seconds

overlapSec = 10; % overlap between epochs, in seconds
overlapLen = round(overlapSec * fsLFP);

padSec = ceil(5/frq1);
padSamp = padSec * fsLFP;

startEpochEdges = [];
endEpochEdges = [];

% Resampling ratio
[p, q] = rat(1 / temporal_decimation_factor);
fsLFPd = fsLFP / temporal_decimation_factor;

% --- Must define this early ---
epochLen_raw = epochDur * fsLFP;
epochLen = q * floor(epochLen_raw / q);  % ensure divisible by q

% Time window for processing (in seconds)
startT = 0;
endT   = inf;

% Compute sample indices
startSamp = round(startT * fsLFP) + 1;
if isinf(endT)
    endSamp = nSamp;
else
    endSamp = min(round(endT * fsLFP), nSamp);
end

% Epochs to cover this time range
epochStart = floor(startSamp / epochLen) + 1;
epochEnd   = ceil(endSamp / epochLen);
nEpochs    = epochEnd - epochStart + 1;

% --- Preallocate output ---
nSampWin  = endSamp - startSamp + 1;                     % total raw samples in window
nSampDown = ceil(nSampWin / temporal_decimation_factor); % downsampled samples
lfp_processed = nan(1, nSampDown);                       % final output (mean across chans)


startEpochEdges = nan(1, nEpochs);
endEpochEdges   = nan(1, nEpochs);

startTime = tic;

% --- Loop over epochs ---
for iep = epochStart:epochEnd

    i1 = (iep-1)*epochLen + 1;
    i2 = min(iep * epochLen, nSamp);

    % Clamp to analysis window
    out1 = max(i1, startSamp);
    out2 = min(i2, endSamp);

    % Pick indices with overlap (clamped to file)
    if iep == 1
        fromIdx = i1;
        toIdx   = min(i2 + overlapLen, nSamp);

    elseif iep == epochEnd
        fromIdx = max(i1 - overlapLen, 1);
        toIdx   = i2;

    else
        fromIdx = max(i1 - overlapLen, 1);
        toIdx   = min(i2 + overlapLen, nSamp);
    end

    % --- Load segment ---
    lfpseg  = double(mmf.Data.x(1:nCh, fromIdx:toIdx)) * scaleFactor_uV;
    lfpseg  = lfpseg - chMedians;

    % --- Padding + resampling + filtering ---
    if iep == 1
        lfpseg = padarray(lfpseg, [0 padSamp], 'pre', 'symmetric');
        lfpseg = resample(lfpseg', p, q)';  
        rsPadSamp = round(padSamp * p/q);
        segFilt = filtfilt(b, a, lfpseg')';
        segUnpadded = segFilt(:, rsPadSamp+1:end);
        len = round((i2 - i1 + 1) * p/q);
        lfpseg = segUnpadded(:, 1:len);

    elseif iep == epochEnd
        lfpseg = padarray(lfpseg, [0 padSamp], 'post', 'symmetric');
        lfpseg = resample(lfpseg', p, q)';  
        rsPadSamp = round(padSamp * p/q);
        segFilt = filtfilt(b, a, lfpseg')';
        segUnpadded = segFilt(:, 1:end-rsPadSamp);
        len = round((i2 - i1 + 1) * p/q);
        lfpseg = segUnpadded(:, end-len+1:end);

    else
        lfpseg = resample(lfpseg', p, q)';  
        rsOverlap = round(overlapLen * p/q);
        rsEpochLen = round(epochLen * p/q);
        segFilt = filtfilt(b, a, lfpseg')';
        lfpseg  = segFilt(:, rsOverlap+1 : rsOverlap+rsEpochLen);
    end

    % --- Trim to exact window ---
    rsOffset1 = max(1, round((out1 - i1) * p/q) + 1);
    rsOffset2 = min(round((out2 - i1) * p/q) + 1, size(lfpseg, 2));
    lfpseg    = lfpseg(:, rsOffset1:rsOffset2);

    % --- Spatial ops ---
    lfpseg = interp1(chMap, lfpseg(chMap,:), 1:nCh, 'linear', 'extrap'); % fill holes
    lfpseg = lfpseg - lfpseg(topGoodCh,:);                               % reref

    spatial_padSize = 100;
    sigma_um_smooth = 200;
    sigma_nCh_smooth = sigma_um_smooth / 20;
    SF = fspecial('gaussian', [spatial_padSize 1], sigma_nCh_smooth);
    lfp_padded = padarray(lfpseg, [spatial_padSize 0], 'replicate', 'both');
    lfpseg = conv2(lfp_padded, SF, 'same');
    lfpseg = lfpseg(spatial_padSize+1:end-spatial_padSize, :);

    % --- Write into output ---
    out1_down = round((out1 - startSamp)/temporal_decimation_factor) + 1;
    out2_down = out1_down + size(lfpseg,2) - 1;
    out2_down = min(out2_down, nSampDown); % Limit the endpoint to the preallocated array.

    lfp_processed(1, out1_down:out2_down) = mean(lfpseg);

    startEpochEdges(iep) = out1_down;
    endEpochEdges(iep)   = out2_down;

    % --- Progress ---
    elapsed = toc(startTime);
    avgPerEpoch = elapsed / iep;
    etaSec = round((epochEnd - iep) * avgPerEpoch);
    fprintf('Epoch %d/%d complete | ETA: %d min %02d sec\n\n', ...
        iep, epochEnd, floor(etaSec/60), mod(etaSec,60));
end


lfps.lfp_processed = lfp_processed;
lfps.scaleFactor_uV = scaleFactor_uV;
lfps.fs = fsLFPd;
lfps.temporal_decimation_factor = temporal_decimation_factor;
lfps.epochDur  = epochDur;
lfps.bandPass_frq1 = frq1;
lfps.bandPass_frq2 = frq2;
lfps.bandPass_order = filterOrder;
lfps.chMedians = chMedians; 
lfps.sigma_um_smooth = sigma_um_smooth;  
lfps.startEpochEdges = startEpochEdges;
lfps.endEpochEdges = endEpochEdges;


saveDataOpt = true;

        fileName =   [cfg.sessionID  '_LFPstruct'  '.mat'];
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
        save(fullfile(targetDirStats, fileName), 'lfps')
    end
