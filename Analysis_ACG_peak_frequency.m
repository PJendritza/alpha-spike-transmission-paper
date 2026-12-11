%% Recompute the 500 ms spike autocorrelograms for the paper
% Companion to Figure_ACG_pooled.m (Fig. 1F). Run from the paper checkout
% with the recording metadata and sorted spikes available. Each run starts
% from sorted spikes and saves the result in the paper data directory.

% Folder containing getSessionList and the legacy per-penetration ACG files.
salkCodeDir = getenv('ALPHA_LAB_CODE_DIR');
assert(isfolder(salkCodeDir), 'Set ALPHA_LAB_CODE_DIR to the lab code folder.');

scriptPath = mfilename('fullpath');
if isempty(scriptPath) && usejava('desktop')
    scriptPath = matlab.desktop.editor.getActiveFilename;
end
assert(~isempty(scriptPath), 'Save the script before running it.');
paperDir = fileparts(scriptPath);
dataDir = fullfile(paperDir, 'data');
resultFile = fullfile(dataDir, 'poolData_acg_500ms.mat');
addpath(paperDir, salkCodeDir, '-end');

% Use the same session metadata that getConfig reads for Fig. 1F.
sessIDs = getSessionListPaper();
sessIDs = sessIDs(:);
sessions = getSessionList();
metadataIDs = cellfun(@(session) session.sessionID, sessions, 'UniformOutput', false);
nSessions = numel(sessIDs);
dayBySession = regexprep(sessIDs, '_imec\d+$', '');
lagsMs = 1:500;
oldLags = 1:150;
windowSeconds = 600;
epochSeconds = 2;
lfSampleRate = 2500;
lfChannelCount = 385;
triggerBlockSize = 1024;
assert(exist('findpeaks', 'file') ~= 0, 'Signal Processing Toolbox (findpeaks) is required.');

acgSessions = cell(nSessions, 1);
shortMatched = false(nSessions, 1);
for iSession = 1:nSessions
    thisID = sessIDs{iSession};
    iMetadata = find(strcmp(metadataIDs, thisID));
    assert(isscalar(iMetadata), 'Expected one session metadata entry for %s.', thisID);
    session = sessions{iMetadata};
    sortedDir = session.datapaths{1, 1};
    clusterFile = fullfile(sortedDir, 'clu.mat');
    lfFile = fullfile(fileparts(sortedDir), ...
        ['session01_g0_tcat.' session.probeID '.lf.bin']);
    fprintf('%s (%d/%d)\n', thisID, iSession, nSessions);
    lfInfo = dir(lfFile);
    assert(isfile(clusterFile), 'Sorted spikes missing: %s', clusterFile);
    assert(isscalar(lfInfo) && ~lfInfo.isdir, 'LFP binary missing: %s', lfFile);
    src = load(clusterFile, 'clu');
    clu = src.clu;
    clear src

    % Fig. 1F uses the final 10 min. Only the byte count is read from the LF file.
    nLFSamples = lfInfo.bytes / (2 * lfChannelCount);
    assert(nLFSamples == fix(nLFSamples), 'Invalid LF byte count: %s', lfFile);
    endSeconds = nLFSamples / lfSampleRate;
    startSeconds = endSeconds - windowSeconds;
    assert(startSeconds >= 0, 'Recording shorter than 10 min: %s.', thisID);
    epochEnd = startSeconds + epochSeconds : epochSeconds : endSeconds;
    epochStart = epochEnd - epochSeconds;
    assert(numel(epochEnd) == windowSeconds / epochSeconds, 'Unexpected epoch count: %s.', thisID);
    epochEdges = [startSeconds, epochEnd];
    binsPerEpoch = round(epochSeconds * 1000 + 1);
    nBins = binsPerEpoch * numel(epochEnd);

    qualityMask = clu.n_spikes(:) > 1000 & clu.pctRefr(:) < 2 & ...
        clu.ch(:) > session.botChanM & clu.ch(:) < session.topChanM & ...
        ~clu.isDoublCountedUnit(:);
    selectedRows = find(qualityMask);
    clusterIDs = clu.cluster_id(selectedRows);
    nSelected = numel(selectedRows);
    thisACG = nan(nSelected, numel(lagsMs));
    shortACG = nan(nSelected, numel(oldLags));
    binnedSpikeCount = zeros(nSelected, 1);
    for iUnit = 1:nSelected
        % Match binarizeSpkCell: strict cutoffs and 1 ms binary bins,
        % retaining 2001 bins per 2 s epoch when concatenating.
        spikeTimes = clu.spkTU{selectedRows(iUnit), 1};
        spikeTimes = double(spikeTimes(:));
        spikeTimes = spikeTimes(spikeTimes > startSeconds & spikeTimes < endSeconds);
        epochIndex = discretize(spikeTimes, epochEdges);
        inWindow = isfinite(epochIndex);
        spikeTimes = spikeTimes(inWindow);
        epochIndex = epochIndex(inWindow);
        thisStart = reshape(epochStart(epochIndex), [], 1);
        thisEnd = reshape(epochEnd(epochIndex), [], 1);
        inEpoch = spikeTimes > thisStart + 0.001 & spikeTimes < thisEnd;
        binIndex = round((spikeTimes(inEpoch) - thisStart(inEpoch)) * 1000);
        spikeBins = unique(binIndex + (epochIndex(inEpoch) - 1) * binsPerEpoch);
        binnedSpikeCount(iUnit) = numel(spikeBins);
        if binnedSpikeCount(iUnit) < 10
            continue
        end

        % Match getSTAmulti trigger trimming for each lag limit separately.
        occupied = false(1, nBins);
        occupied(spikeBins) = true;
        longEligible = spikeBins > lagsMs(end) & spikeBins + lagsMs(end) < nBins;
        shortEligible = spikeBins > oldLags(end) & spikeBins + oldLags(end) < nBins;
        longTriggers = spikeBins(longEligible);
        extraShortTriggers = spikeBins(shortEligible & ~longEligible);
        longCounts = zeros(size(lagsMs));
        for firstTrigger = 1:triggerBlockSize:numel(longTriggers)
            block = firstTrigger:min(firstTrigger + triggerBlockSize - 1, numel(longTriggers));
            lookup = longTriggers(block) + lagsMs;
            longCounts = longCounts + sum(reshape(occupied(lookup), size(lookup)), 1);
        end
        if ~isempty(longTriggers)
            thisACG(iUnit, :) = longCounts / numel(longTriggers);
        end
        if any(shortEligible)
            shortCounts = longCounts(oldLags);
            for firstTrigger = 1:triggerBlockSize:numel(extraShortTriggers)
                block = firstTrigger:min(firstTrigger + triggerBlockSize - 1, numel(extraShortTriggers));
                lookup = extraShortTriggers(block) + oldLags;
                shortCounts = shortCounts + sum(reshape(occupied(lookup), size(lookup)), 1);
            end
            shortACG(iUnit, :) = shortCounts / nnz(shortEligible);
        end
    end

    enoughSpks = binnedSpikeCount >= 10;
    acg = struct;
    acg.sessID = thisID;
    acg.thisCluID = clusterIDs(:);
    acg.nspks = binnedSpikeCount;
    acg.enoughSpks = enoughSpks;
    acg.data = thisACG;
    acg.shortData = shortACG;
    acg.sourceCluFile = clusterFile;
    acg.fromT_total = startSeconds;
    acg.toT_total = endSeconds;
    acgSessions{iSession} = acg;

    % Use an existing Fig. 1F file as a read-only regression check when available.
    legacyFile = fullfile(salkCodeDir, 'statistics', 'output', thisID, [thisID '_ACGStruct.mat']);
    if isfile(legacyFile)
        old = load(legacyFile, 'acg');
        legacy = old.acg;
        [matchedIDs, legacyOrder] = ismember(clusterIDs(:), legacy.thisCluID(:));
        assert(all(matchedIDs) && numel(legacy.thisCluID) == nSelected && ...
            abs(legacy.fromT_total - startSeconds) < 1e-6 && ...
            abs(legacy.toT_total - endSeconds) < 1e-6 && ...
            numel(legacy.lags_ms) == numel(oldLags) && ...
            all(abs(legacy.lags_ms(:) - oldLags(:)) < 1e-7), ...
            'Legacy ACG selection, window or lag grid differs for %s.', thisID);
        assert(isequal(reshape(double(legacy.nspks(legacyOrder)), [], 1), binnedSpikeCount) && ...
            isequal(reshape(logical(legacy.enoughSpks(legacyOrder)), [], 1), enoughSpks), ...
            'Legacy ACG spike counts or eligibility differ for %s.', thisID);
        legacyRows = legacyOrder(enoughSpks);
        if iscell(legacy.data)
            oldData = zeros(0, numel(oldLags));
            if ~isempty(legacyRows)
                oldData = vertcat(legacy.data{legacyRows});
            end
        else
            oldData = legacy.data(legacyRows, :);
        end
        newData = shortACG(enoughSpks, :);
        assert(isequal(size(oldData), size(newData)) && ...
            isequal(isnan(oldData), isnan(newData)) && ...
            max([0; abs(oldData(:) - newData(:))], [], 'omitnan') <= 1e-7, ...
            'Recomputed 150 ms ACG differs from the Fig. 1F input for %s.', thisID);
        shortMatched(iSession) = true;
        clear old legacy oldData newData
    end
    clear clu thisACG shortACG acg
end
fprintf('Matched saved 150 ms ACGs for %d/%d penetrations.\n', nnz(shortMatched), nSessions);

%% Pool the ACGs and bootstrap the mean by recording day and unit
rawData = cellfun(@(s) s.data, acgSessions, 'UniformOutput', false);
rawData = vertcat(rawData{:});
shortData = cellfun(@(s) s.shortData, acgSessions, 'UniformOutput', false);
shortData = vertcat(shortData{:});
enoughSpks = cellfun(@(s) s.enoughSpks, acgSessions, 'UniformOutput', false);
enoughSpks = vertcat(enoughSpks{:});
unitSession = repelem((1:nSessions).', cellfun(@(s) numel(s.enoughSpks), acgSessions));

% Normalize each long ACG with its Fig. 1F (1-150 ms) minimum and range.
shortMin = min(shortData, [], 2);
shortRange = max(shortData, [], 2) - shortMin;
validUnit = enoughSpks & shortRange > 0 & all(isfinite(shortData), 2) & ...
    all(isfinite(rawData), 2);
assert(any(validUnit), 'No eligible units with finite, nonflat short ACGs.');
dataNorm = (rawData(validUnit, :) - shortMin(validUnit)) ./ shortRange(validUnit);
meanNormACG = mean(dataNorm, 1);
nUnits = nnz(validUnit);
fprintf('Pooled %d/%d eligible units across %d penetrations.\n', nUnits, nnz(enoughSpks), nSessions);

[days, ~, unitDay] = unique(dayBySession(unitSession(validUnit)), 'stable');
[animals, ~, dayAnimal] = unique(regexprep(days, '_\d+$', ''), 'stable');
nDays = numel(days);
nAnimals = numel(animals);
unitsInDay = cell(nDays, 1);
daysInAnimal = cell(nAnimals, 1);
for iDay = 1:nDays
    unitsInDay{iDay} = find(unitDay == iDay);
end
for iAnimal = 1:nAnimals
    daysInAnimal{iAnimal} = find(dayAnimal == iAnimal);
end

nBootstrap = 2000;
bootstrapSeed = 1;
bootstrapRng = RandStream('mt19937ar', 'Seed', bootstrapSeed);
bootMeans = nan(nBootstrap, numel(lagsMs));
batchSize = 48;
normSingle = single(dataNorm);
for firstDraw = 1:batchSize:nBootstrap
    drawRows = firstDraw:min(firstDraw + batchSize - 1, nBootstrap);
    nBatch = numel(drawRows);
    weights = zeros(nUnits, nBatch, 'single');
    for iDraw = 1:nBatch
        chosenDays = zeros(nDays, 1);
        for iAnimal = 1:nAnimals
            animalDays = daysInAnimal{iAnimal};
            chosenDays(animalDays) = animalDays(randi(bootstrapRng, numel(animalDays), numel(animalDays), 1));
        end
        sampledUnits = cell(nDays, 1);
        for iDayDraw = 1:nDays
            eligibleRows = unitsInDay{chosenDays(iDayDraw)};
            sampledUnits{iDayDraw} = eligibleRows(randi(bootstrapRng, numel(eligibleRows), numel(eligibleRows), 1));
        end
        weights(:, iDraw) = accumarray(vertcat(sampledUnits{:}), 1, [nUnits, 1]);
    end
    bootMeans(drawRows, :) = double((weights ./ sum(weights, 1))' * normSingle);
end

%% Estimate the alpha-band spectral peak and save the completed result
tailStartMs = 400;
peakBandHz = [5 20];
nFFT = 2^nextpow2(max(2 * numel(lagsMs) + 1, ceil(1000 / 0.1)));
fftFreqs = 1000 * (0:nFFT/2) / nFFT;
halfHann = 0.5 + 0.5 * cos(pi * (0:lagsMs(end)) / lagsMs(end));
curves = [meanNormACG; bootMeans];
peakHz = nan(size(curves, 1), 1);
for iCurve = 1:size(curves, 1)
    y = curves(iCurve, :);
    residual = y - mean(y(lagsMs >= tailStartMs));
    % Supply the zero-lag sample, mirror, taper and zero-pad.
    taperHalf = [residual(1), residual] .* halfHann;
    paddedACG = [taperHalf, zeros(1, nFFT - 2*numel(lagsMs) - 1), fliplr(taperHalf(2:end))];
    signedSpectrum = real(fft(paddedACG));
    magnitude = abs(signedSpectrum(1:numel(fftFreqs)));
    [height, loc] = findpeaks(magnitude, 'MinPeakDistance', 2);
    candidates = find(fftFreqs(loc) >= peakBandHz(1) & fftFreqs(loc) <= peakBandHz(2) & ...
        signedSpectrum(loc) > 0);
    if ~isempty(candidates)
        [~, best] = max(height(candidates));
        peakHz(iCurve) = fftFreqs(loc(candidates(best)));
    end
    if iCurve == 1
        observedSpectrum = magnitude;
    end
end

bootPeakHz = peakHz(2:end);
nValidDraws = nnz(isfinite(bootPeakHz));
intervalHz = [NaN NaN];
if isfinite(peakHz(1)) && nValidDraws == nBootstrap
    % Match the original analysis's interpolation of ordered draws.
    sortedPeaks = sort(bootPeakHz);
    positions = 1 + (nBootstrap - 1) * [0.025 0.975];
    low = floor(positions);
    high = ceil(positions);
    frac = positions - low;
    intervalHz = (1 - frac) .* reshape(sortedPeaks(low), 1, []) + ...
        frac .* reshape(sortedPeaks(high), 1, []);
else
    warning('ACGPeak:Undefined', ...
        'CI unavailable if the observed peak or any bootstrap peak is undefined (%d/%d valid draws).', ...
        nValidDraws, nBootstrap);
end

poolACG = struct('lags_ms', lagsMs, 'shortLags_ms', oldLags, ...
    'sessID', {sessIDs(unitSession)}, 'validUnit', validUnit, 'meanNormACG', meanNormACG, ...
    'nEligibleUnits', nnz(enoughSpks), 'nAnalyzedUnits', nUnits, 'shortMatched', shortMatched);
acgFreq = struct('peakHz', peakHz(1), 'ci95Hz', intervalHz, 'bootstrapHz', bootPeakHz, ...
    'frequencyHz', fftFreqs, 'spectrumMagnitude', observedSpectrum, 'peakBandHz', peakBandHz, ...
    'tailStartMs', tailStartMs, 'nFFT', nFFT, 'bootstrapSeed', bootstrapSeed, ...
    'recordingDays', {days}, 'nValidDraws', nValidDraws);
if ~isfolder(dataDir)
    [madeDir, message] = mkdir(dataDir);
    assert(madeDir, '%s', message);
end
tempMat = [tempname(dataDir) '.mat'];
save(tempMat, 'acgSessions', 'poolACG', 'acgFreq', '-v7');
[moved, message] = movefile(tempMat, resultFile, 'f');
assert(moved, 'Could not save the result: %s', message);
fprintf('ACG spectral peak: %.3f Hz (95%% bootstrap CI %.3f-%.3f Hz, %d/%d draws, %d days).\n', ...
    acgFreq.peakHz, intervalHz(1), intervalHz(2), nValidDraws, nBootstrap, nDays);
fprintf('Saved %s\n', resultFile);
