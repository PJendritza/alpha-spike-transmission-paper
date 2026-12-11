function acg = getSpkACG(sessID)
% Calculate single-unit autocorrelograms for the same units and time window
% used by getSpkLfpPPC.m.
%
% Unit selection:
%   1) clu.n_spikes > 1000
%   2) clu.pctRefr < 2
%   3) cfg.botChanM < clu.ch < cfg.topChanM
%   4) not marked as a double-counted unit
%   5) at least 10 spikes in the final 10 minutes
%
% The ACG is calculated from a 1 ms binary spike train. The saved data
% contain positive lags from 1 to 150 ms; the zero-lag peak is excluded.
%
% The result is saved as:
%   statistics/output/<sessID>/<sessID>_ACGStruct.mat
%
% Example parallel call:
%   parfor iSess = 1:numel(sessIDlist)
%       getSpkACG(sessIDlist{iSess});
%   end
%
% P. Jendritza / July 2026

taskName = 'CSDflashTask_01';

Params.analysisDuration_s = 10 * 60;
Params.epochDur_s = 2;
Params.binWidth_s = 0.001;
Params.fsSpikes = 1 / Params.binWidth_s;
Params.maxLags_ms = 150;

[cfg, clu] = loadSession(sessID, taskName);

% Identical initial cluster selection to getSpkLfpPPC.m
cluSel = ...
    clu.n_spikes > 1000 & ...
    clu.pctRefr < 2 & ...
    clu.ch < cfg.topChanM & ...
    clu.ch > cfg.botChanM & ...
    ~clu.isDoublCountedUnit;

selCluIDs = clu.cluster_id(cluSel)';
selCluInds = find(cluSel)';
nSelClu = numel(selCluIDs);

% Recover the exact final 10-minute window from the LF binary length,
% as in getSpkLfpPPC.m.
fsLFP = 2500;
nChLF = 385;
dataType = 'int16';

lfFileName = ['session01_g0_tcat.' cfg.probeNr_imec '.lf.bin'];
lfFile = fullfile(cfg.datapathRaw, lfFileName);

if ~isfile(lfFile)
    error('LF binary not found: %s', lfFile);
end

fileInfo = dir(lfFile);
bytesPerSample = numel(typecast(cast(0, dataType), 'uint8'));
nSamp = fileInfo.bytes / (nChLF * bytesPerSample);

if abs(nSamp - round(nSamp)) > 1e-6
    error('LF file size does not correspond to an integer sample count: %s', ...
        lfFile);
end

nSamp = round(nSamp);
toT_total = nSamp / fsLFP;
fromT_total = toT_total - Params.analysisDuration_s;

if fromT_total < 0
    error('Recording is shorter than the requested %.1f s window.', ...
        Params.analysisDuration_s);
end

all_toTs = ...
    fromT_total + Params.epochDur_s : ...
    Params.epochDur_s : ...
    toT_total;

all_fromTs = all_toTs - Params.epochDur_s;
nEpochs = numel(all_toTs);

expectedEpochs = Params.analysisDuration_s / Params.epochDur_s;

if nEpochs ~= expectedEpochs
    error('Expected %d epochs, but generated %d.', expectedEpochs, nEpochs);
end

% Reproduce the spike binning used by getSpkLfpPPC.m.
if nSelClu > 0
    for iEp = 1:nEpochs

        fprintf('%s: epoch %d of %d\n', sessID, iEp, nEpochs);

        spikesBinary = binarizeSpkCell( ...
            clu.spkTU(selCluInds,:), ...
            all_fromTs(iEp), ...
            all_toTs(iEp));

        if iEp == 1
            nBinsPerEpoch = size(spikesBinary, 2);

            spikesBinary_all = false( ...
                nSelClu, ...
                nBinsPerEpoch, ...
                nEpochs);
        elseif size(spikesBinary, 2) ~= nBinsPerEpoch
            error('Spike-bin count changed between epochs.');
        end

        spikesBinary_all(:,:,iEp) = logical(spikesBinary);
    end
else
    spikesBinary_all = false(0, 0, nEpochs);
end

maxlags = round( ...
    Params.maxLags_ms / ...
    (Params.binWidth_s * 1000));

lags_ms = ...
    (1:maxlags) * Params.binWidth_s * 1000;

% Preallocate session output.
acg = struct;

acg.thisCluID = selCluIDs;
acg.thisCluInd = selCluInds;
acg.uniqueUID = cell(1, nSelClu);

acg.thisCluCh = nan(1, nSelClu);
acg.nSpikesFullSession = nan(1, nSelClu);
acg.pctRefr = nan(1, nSelClu);
acg.isDoublCountedUnit = false(1, nSelClu);

acg.nspks = nan(1, nSelClu);
acg.enoughSpks = false(1, nSelClu);
acg.data = cell(nSelClu, 1);

acg.lags_ms = lags_ms;
acg.Params = Params;
acg.cfg = cfg;
acg.sessID = sessID;
acg.fromT_total = fromT_total;
acg.toT_total = toT_total;
acg.nEpochs = nEpochs;
acg.epochDur = Params.epochDur_s;

for iClu = 1:nSelClu

    thisCluID = selCluIDs(iClu);
    thisCluInd = selCluInds(iClu);

    fprintf('ACG cluster %d of %d (ID: %d)\n', ...
        iClu, nSelClu, thisCluID);

    acg.uniqueUID{iClu} = [sessID '_' num2str(thisCluID)];

    acg.thisCluCh(iClu) = clu.ch(thisCluInd);
    acg.nSpikesFullSession(iClu) = clu.n_spikes(thisCluInd);
    acg.pctRefr(iClu) = clu.pctRefr(thisCluInd);
    acg.isDoublCountedUnit(iClu) = ...
        clu.isDoublCountedUnit(thisCluInd);

    % Keep this exactly equivalent to getSpkLfpPPC.m.
    spks = squeeze(spikesBinary_all(iClu,:,:))';
    nspks = sum(spks(:));

    acg.nspks(iClu) = nspks;

    if nspks < 10
        fprintf('  Not enough spikes (<10)\n');

        acg.data{iClu} = nan(1, maxlags);
        acg.enoughSpks(iClu) = false;
        continue
    end

    acg.enoughSpks(iClu) = true;

    % Chronological concatenation of the 2 s epochs.
    % squeeze gives [time x epoch], so linear indexing joins epochs in order.
    spkBin = squeeze(spikesBinary_all(iClu,:,:));
    spkBin = logical(spkBin(:)');

    spikeIndices = find(spkBin);

    if numel(spikeIndices) < 2
        error(['Internal inconsistency for %s, cluster %d: ' ...
               'nspks >= 10 but fewer than two occupied bins.'], ...
            sessID, thisCluID);
    end

    autocorrFull = getSTAmulti(spikeIndices, maxlags, spkBin);
    autocorrFull = autocorrFull(:)';

    expectedLength = 2 * maxlags + 1;

    if numel(autocorrFull) ~= expectedLength
        error(['Unexpected ACG length for %s, cluster %d: ' ...
               'expected %d, obtained %d.'], ...
            sessID, thisCluID, expectedLength, numel(autocorrFull));
    end

    autocorrFull(maxlags + 1) = NaN;
    acg.data{iClu} = autocorrFull(maxlags + 2:end);
end

% Session-level bookkeeping.
acg.cluSel = logical(cluSel(:)');
acg.allCluIDs = clu.cluster_id(:)';
acg.qualityExcludedCluIDs = clu.cluster_id(~cluSel)';
acg.lowSpikeExcludedCluIDs = ...
    acg.thisCluID(~acg.enoughSpks);

acg.nUnitsAll = numel(clu.cluster_id);
acg.nUnitsQualitySelected = nSelClu;
acg.nUnitsExcludedQuality = sum(~cluSel);
acg.nUnitsIncluded = sum(acg.enoughSpks);
acg.nUnitsExcludedLowSpikes = sum(~acg.enoughSpks);
acg.nUnitsExcludedTotal = ...
    acg.nUnitsAll - acg.nUnitsIncluded;

acg.selectionDescription = { ...
    'clu.n_spikes > 1000', ...
    'clu.pctRefr < 2', ...
    'clu.ch < cfg.topChanM', ...
    'clu.ch > cfg.botChanM', ...
    '~clu.isDoublCountedUnit', ...
    'nspks in final 10 min >= 10'};

% Save one independent output file per session, suitable for parallel runs.
fileName = [cfg.sessionID '_ACGStruct.mat'];
targetDirStats = fullfile( ...
    cfg.codeDir, ...
    'statistics', ...
    'output', ...
    cfg.sessionID);

if ~exist(targetDirStats, 'dir')
    mkdir(targetDirStats);
end

outputFile = fullfile(targetDirStats, fileName);
save(outputFile, 'acg', '-v7.3');

fprintf(['Saved %d included units and %d excluded units:\n%s\n'], ...
    acg.nUnitsIncluded, ...
    acg.nUnitsExcludedTotal, ...
    outputFile);

end
