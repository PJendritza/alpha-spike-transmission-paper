% Generates the pooled LFP power and spike–LFP PPC spectra across recording
% sessions. Neurons with sufficient spike counts are classified as
% phase-locking when at least two adjacent frequency bins between 0 and
% 40 Hz are significant relative to shuffled data after within-neuron FDR
% correction. The PPC panel shows the mean and median spectra of these
% neurons, while the color strip indicates the fraction significant at
% each frequency.

% P. Jendritza July 2026

% Optional folder containing the upstream getConfig function.
labCodeDir = getenv('ALPHA_LAB_CODE_DIR');
if ~isempty(labCodeDir)
    addpath(labCodeDir)
end

sessIDlist = getSessionListPaper(); % get the sessions included in the paper

%% load the data from the session files

poolPPC = [];

 poolPPC.iSess = [];
 poolPPC.thisCluID     = [];
 poolPPC.thisCluInd    = [];
 poolPPC.thisCluLFPCh  = [];
 poolPPC.uniqueUID     = [];
 poolPPC.data          = [];
 poolPPC.err           = [];
 poolPPC.nspks         = [];
 poolPPC.enoughSpks    = [];
 poolPPC.shufMean      = [];
 poolPPC.shufCI        = [];
 poolPPC.pvals         = [];
 poolPPC.adj_p         = [];
 poolPPC.nUnitsAllPerSess = []; % number of neurons in session, including the ones not used for PPC because of low spike count in the analysis period
 poolPPC.nUnitsExcludedPerSess = [];

for iSess = 1:numel(sessIDlist)

    thisSessID = sessIDlist{iSess};
    strprts = strsplit(thisSessID, '_');
    sessionDate = strprts{2};

    cfg = getConfig(thisSessID, 'CSDflashTask_01');

    fileNamecsdlfpStruct =             [thisSessID  '_PPCStruct'  '.mat'];
    

    baseDir = fullfile(cfg.codeDir, 'statistics', 'output');
    targetDirStats = fullfile(baseDir, thisSessID);
    fulfFileName = fullfile(targetDirStats, fileNamecsdlfpStruct);
    
 if exist(fulfFileName, "file")

    load(fulfFileName, 'ppc')


    disp(thisSessID)

 selV = ppc.enoughSpks; % selection vector. only take the ones with large enough spikes

 poolPPC.iSess         = [poolPPC.iSess; repmat(iSess, numel(ppc.thisCluID(selV)), 1)];
 poolPPC.thisCluID     = [poolPPC.thisCluID ppc.thisCluID(selV)];
 poolPPC.thisCluInd    = [poolPPC.thisCluInd ppc.thisCluInd(selV)];
 poolPPC.nUnitsAllPerSess = [poolPPC.nUnitsAllPerSess; numel(ppc.thisCluID)]; % Count every available neuron before the spike-count exclusion
 poolPPC.nUnitsExcludedPerSess =  [poolPPC.nUnitsExcludedPerSess; sum(~ppc.enoughSpks)];
 poolPPC.thisCluLFPCh  = [poolPPC.thisCluLFPCh ppc.thisCluLFPCh(selV)];
 poolPPC.uniqueUID     = [poolPPC.uniqueUID ppc.uniqueUID(selV)];
 poolPPC.data          = [poolPPC.data; ppc.data(selV)];
 poolPPC.err           = [poolPPC.err; ppc.err(selV)];

 poolPPC.shufMean          = [poolPPC.shufMean; ppc.shufMean(selV)];
 poolPPC.shufCI           = [poolPPC.shufCI; ppc.shufCI(selV)];

 poolPPC.pvals           = [poolPPC.pvals; ppc.pvals(selV, :)];
 poolPPC.adj_p           = [poolPPC.adj_p; ppc.adj_p(selV, :)];

 poolPPC.nspks         = [poolPPC.nspks ppc.nspks(selV)];
 poolPPC.enoughSpks    = [poolPPC.enoughSpks ppc.enoughSpks(selV)];

 poolPPC.cfg{iSess}         =  ppc.cfg;
 poolPPC.Params{iSess}      =  ppc.Params;
 poolPPC.sessID{iSess}      =  ppc.sessID;
 poolPPC.pow{iSess}         =  ppc.pow;
 poolPPC.topGoodCh(iSess)   =  ppc.topGoodCh;
 poolPPC.nEpochs(iSess)     =  ppc.nEpochs;
 poolPPC.epochDur(iSess)    =  ppc.epochDur;

 else
 disp(['Could not find session _PPCStruct.mat data for ' thisSessID])
 end


end

 poolPPC.freqs  =  ppc.freqs;


%% optional saving
tic
save(fullfile('data', 'poolData_ppc.mat'), 'poolPPC')
toc

%% optional loading from file
tic
load(fullfile('data', 'poolData_ppc.mat'), 'poolPPC')
toc

%% calc some stats and other things
nUnitsPooled = numel(poolPPC.thisCluID);

% Initialize flag and peak vector
isSigUnit = false(nUnitsPooled, 1);
peakDeltaPPC = nan(nUnitsPooled, 1);  % for storing PPC - shuffled PPC peak in 6–16 Hz

% Frequency axis
f = poolPPC.freqs;

freqMask =  f >= 0 & f <= 40;  % use the whole data until 40 hz

for iu = 1:nUnitsPooled
    % Get adjusted p-values for this unit
    adjP = poolPPC.adj_p(iu, :);

    % Select only frequencies in 6–16 Hz range
    p_in_band = adjP(freqMask);

    % Threshold at 0.05
    sigBins = p_in_band < 0.05;

    % Check for at least 2 consecutive significant bins
    if any(conv(double(sigBins), [1 1], 'valid') == 2)
        isSigUnit(iu) = true;
    end

    % Get PPC and shuffled
    thisppc = poolPPC.data{iu};
    thisshuf = poolPPC.shufMean{iu};

    if ~isempty(thisppc) && ~isempty(thisshuf)
        delta = thisppc - thisshuf;
        deltaBand = delta(freqMask);
        peakDeltaPPC(iu) = max(deltaBand);
    end
end

poolPPC.isSigUnit = isSigUnit;
poolPPC.peakDeltaPPC_6to16 = peakDeltaPPC;

%% optional saving
tic
save(fullfile('data', 'poolData_ppc.mat'), 'poolPPC')
toc

%%  Optional Plot for manual inspection - Loop through each unit in the pooled PPC data

nUnitsPooled = numel(poolPPC.thisCluID);
for iu = 1:nUnitsPooled

    % Metadata
    thisCluID     = poolPPC.thisCluID(iu);
    thisuniqueUID = poolPPC.uniqueUID{iu};
    thisCluLFPCh  = poolPPC.thisCluLFPCh(iu);
    iSess         = poolPPC.iSess(iu);

    % PSD data
    pow   = poolPPC.pow{iSess};
    f_psd = pow.freqs;
    muPSD = squeeze(pow.data_mean(thisCluLFPCh,:));
    upCI  = squeeze(pow.data_booCI_up(thisCluLFPCh,:));
    loCI  = squeeze(pow.data_booCI_low(thisCluLFPCh,:));

    % PPC data
    f_ppc            = poolPPC.freqs;
    PPC              = poolPPC.data{iu};
    PPCerr           = poolPPC.err{iu};
    PPC_shuffled     = poolPPC.shufMean{iu};
    PPCerr_shuffled  = poolPPC.shufCI{iu};

    % if poolPPC.isSigUnit(iu)

    % Plot
    figure('Color','w','Position',[200 200 400 400]);

    % --- Subplot 1: PSD with boot CI
    subplot(2,1,1)
    errPSD = [upCI - muPSD; muPSD - loCI];  % 2xN: [upper; lower]
    shadedErrorBar(f_psd, muPSD, errPSD, ...
        'lineProps', {'Color', [0 0.2 0.2], 'LineWidth', 1.5}, ...
        'patchSaturation', 0.3);
    xlim([0 80])
    ylabel('PSD'); xlabel('Frequency (Hz)');
    title('LFP Power')
    box off; set(gca, 'TickDir', 'out');
   ylim padded
    % --- Subplot 2: PPC with CI/SE and shuffled control
    subplot(2,1,2)

    % Real PPC ± error
    if size(PPCerr,1) == 2  % asymmetric CI
        errPPC = [PPCerr(2,:) - PPC; PPC - PPCerr(1,:)];
    else  % symmetric SE
        errPPC = PPCerr;
    end
    h1 = shadedErrorBar(f_ppc, PPC, errPPC, ...
        'lineProps', {'Color', [0 0.4 0.8], 'LineWidth', 1.5}, ...
        'patchSaturation', 0.3);
    hold on;

    % Shuffled PPC ± CI
    if size(PPCerr_shuffled,1) == 2
        errShuf = [PPCerr_shuffled(2,:) - PPC_shuffled; ...
                   PPC_shuffled - PPCerr_shuffled(1,:)];
    else
        errShuf = PPCerr_shuffled;  % symmetric fallback
    end
    h2 = shadedErrorBar(f_ppc, PPC_shuffled, errShuf, ...
        'lineProps', {'Color', [0.5 0.1 0.1], 'LineStyle', '--'}, ...
        'patchSaturation', 0.2);

    xlim([0 80])
    ylabel('PPC'); xlabel('Frequency (Hz)');
    title('Spike-LFP Phase Locking')
    box off; set(gca, 'TickDir', 'out');
    ylim padded

     pvals = poolPPC.adj_p(iu, :);
        sigFreqs = f_ppc(pvals < 0.05);
        if ~isempty(sigFreqs)
            yval = max(PPC + errPPC(1,:)) * 1.05;
            plot(sigFreqs, repmat(yval, size(sigFreqs)), '*k', 'MarkerSize', 3)
        end

    % Legend
    legend([h1.mainLine, h1.patch, h2.mainLine, h2.patch], ...
        {'PPC mean', 'PPC CI/SE', 'Shuffled mean', 'Shuffled CI'}, ...
        'Location', 'northeast');
    legend boxoff

    % Optional    
    pause
    close(gcf)

end


%% Fraction of significant frequency bins across neurons

selUnits = poolPPC.isSigUnit(:); %  use only neurons passing the 2-consecutive-bin criterion


selIdx    = find(selUnits);
nSelUnits = numel(selIdx);
nFreqs    = numel(poolPPC.freqs);

sigPerNeuronFreq = poolPPC.adj_p(selUnits,:) < 0.05;
realAboveShuffle = false(nSelUnits,nFreqs);

for ii = 1:nSelUnits
    iu = selIdx(ii);

    realAboveShuffle(ii,:) = ...
        poolPPC.data{iu}(:)' > poolPPC.shufMean{iu}(:)';
end

% A bin counts only when it is significant and real PPC exceeds shuffle
sigPerNeuronFreq = sigPerNeuronFreq & realAboveShuffle;

% Fraction across the selected neurons
fractionSigPerFreq = mean(sigPerNeuronFreq,1);

poolPPC.fractionSigPerFreq = fractionSigPerFreq;


%% Count alpha-band phase locking for the Fig. 1G Results

freqHz = poolPPC.freqs(:).';
inAlpha = freqHz >= 7 & freqHz <= 15;
assert(nnz(inAlpha) >= 2, 'Need at least two frequency bins in 7–15 Hz.');

nEligible = numel(poolPPC.thisCluID);
isAlphaLocked = false(nEligible, 1);

for iUnit = 1:nEligible
    measured = poolPPC.data{iUnit}(:).';
    shuffled = poolPPC.shufMean{iUnit}(:).';
    passes = inAlpha & poolPPC.adj_p(iUnit, :) < 0.05 & measured > shuffled;
    isAlphaLocked(iUnit) = any(passes(1:end-1) & passes(2:end));
end

nAlphaLocked = nnz(isAlphaLocked);
fprintf('Alpha-band phase locking (7–15 Hz): %d/%d eligible units (%.1f%%)\n', ...
    nAlphaLocked, nEligible, 100 * nAlphaLocked / nEligible);

%% Recording power spectrum LFP plot

% Plot session spectra as PSD in uV^2/Hz

validSess = find(~cellfun(@isempty, poolPPC.pow));
freqsPow = poolPPC.pow{validSess(1)}.freqs;

nSess = numel(poolPPC.pow);
sessPSDMean = nan(nSess, numel(freqsPow));
sessNChan   = nan(nSess,1);

for iSess = 1:nSess

    if isempty(poolPPC.pow{iSess}) || isempty(poolPPC.cfg{iSess})
        continue
    end

    thisPowStruct = poolPPC.pow{iSess};
    thisCfgStruct = poolPPC.cfg{iSess};

    goodCh = thisCfgStruct.botChanM:thisCfgStruct.topChanM;
    goodCh = goodCh(goodCh >= 1 & goodCh <= size(thisPowStruct.data_mean,1));

    Fs = 2 * max(thisPowStruct.freqs);   % should recover fsLFPd if freqs go to Nyquist
    N  = Fs;                             % because original code used nFFT = fsLFPd

    thisPSD = thisPowStruct.data_mean ./ (Fs * N);

    if thisPowStruct.freqs(1) > 0
        thisPSD(:,1:end-1) = 2 * thisPSD(:,1:end-1);
    else
        thisPSD(:,2:end-1) = 2 * thisPSD(:,2:end-1);
    end

    sessPSDMean(iSess,:) = mean(thisPSD(goodCh,:), 1, 'omitnan');
    sessNChan(iSess) = numel(goodCh);
end

grandPSDMean = mean(sessPSDMean, 1, 'omitnan');

figPowerPPC = figure('Color','w','Position',[100 100 735 310]);

subplot(1,2,1); hold on

hSess = plot(freqsPow, sessPSDMean', ...
    'Color', [0.7 0.7 0.7], ...
    'LineWidth', 0.75);

hAvg = plot(freqsPow, grandPSDMean, ...
    'Color', 'k', ...
    'LineWidth', 2);

xlim([0 40])
xlabel('Frequency (Hz)')
ylabel('LFP power spectral density (\muV^2/Hz)')
box off
set(gca, 'TickDir', 'out', 'LineWidth', 1.2)

yl = ylim;
ylim([yl(1) max(grandPSDMean)])

legend([hSess(1), hAvg], ...
    {sprintf('Individual recordings (n = %d)', nSess), 'Average'}, ...
    'Location', 'northeast')

legend boxoff
set(gca, 'LineWidth', 1.2, 'Box', 'off','FontSize', 11,'FontName', 'Helvetica');
%% Plot measured LFP peaks and aperiodic fits for all penetrations

f = freqsPow(:);
plotBand = f >= 3 & f <= 40;
searchBand = f >= 5 & f <= 40;
fitBand = plotBand & (f < 6 | f > 16);
nPen = size(sessPSDMean, 1);

rawPeakHz = nan(nPen, 1);
peakAboveFitDB = nan(nPen, 1);

mainFig = get(groot, 'CurrentFigure');
fitFig = figure('Color','w', 'Name','Measured LFP peaks and background fits', ...
    'Units','normalized', 'Position',[0.02 0.05 0.96 0.90]);
layout = tiledlayout(fitFig, ceil(nPen / 6), 6, ...
    'TileSpacing','compact', 'Padding','compact');
title(layout, 'Black = measured PSD | Blue dashed = background fit | Red = measured peak');
xlabel(layout, 'Frequency (Hz)');
ylabel(layout, 'LFP power spectral density (\muV^2/Hz)');

for iPen = 1:nPen
    ax = nexttile(layout);
    penLabel = sprintf('Penetration %d', iPen);
    if exist('poolPPC', 'var') && isfield(poolPPC, 'sessID') ...
            && numel(poolPPC.sessID) >= iPen && ~isempty(poolPPC.sessID{iPen})
        penLabel = poolPPC.sessID{iPen};
    end

    psd = sessPSDMean(iPen, :).';
    psd(~isfinite(psd) | psd <= 0) = NaN;

    loglog(ax, f(plotBand), psd(plotBand), 'k-', 'LineWidth',1.2);
    hold(ax, 'on');
    xline(ax, 6, ':', 'Color',[0.5 0.5 0.5]);
    xline(ax, 16, ':', 'Color',[0.5 0.5 0.5]);

    fitBins = fitBand & isfinite(psd);
    hasFit = nnz(fitBins & f < 6) >= 2 && nnz(fitBins & f > 16) >= 2;
    if hasFit
        coeffs = polyfit(log10(f(fitBins)), log10(psd(fitBins)), 1);
        backgroundPSD = 10 .^ polyval(coeffs, log10(f(plotBand)));
        loglog(ax, f(plotBand), backgroundPSD, 'b--', 'LineWidth',1.2);
    end

    candidates = find(searchBand & islocalmax(psd));
    peakLabel = 'No measured peak';
    if ~isempty(candidates)
        [~, strongest] = max(psd(candidates));
        peakBin = candidates(strongest);
        peakFreq = f(peakBin);
        rawPeakHz(iPen) = peakFreq;
        peakLabel = sprintf('%g Hz', peakFreq);

        if hasFit
            logBackgroundAtPeak = polyval(coeffs, log10(peakFreq));
            peakAboveFitDB(iPen) = 10 * (log10(psd(peakBin)) - logBackgroundAtPeak);
            plot(ax, [peakFreq peakFreq], [10^logBackgroundAtPeak, psd(peakBin)], ...
                'r-', 'LineWidth',0.9);
            peakLabel = sprintf('%g Hz | %+.1f dB', peakFreq, peakAboveFitDB(iPen));
        end
        plot(ax, peakFreq, psd(peakBin), 'ro', 'MarkerFaceColor','r', 'MarkerSize',4);
    end

    title(ax, {penLabel, peakLabel}, 'Interpreter','none', 'FontSize',8);
    set(ax, 'XLim',[3 40], 'XTick',[3 6 10 16 40], 'XMinorTick','off', ...
        'Box','off', 'FontSize',8, 'LineWidth',1.2);
    drawnow
end

found = isfinite(rawPeakHz);
assessed = isfinite(peakAboveFitDB);
fprintf('Measured peak in 5–40 Hz: %d/%d penetrations\n', nnz(found), nPen);
fprintf('Measured peak above fitted background: %d/%d assessed (%d total)\n', ...
    nnz(peakAboveFitDB > 0), nnz(assessed), nPen);

if any(found)
    peaks = rawPeakHz(found);
    fprintf('Peak frequency: %.2f +/- %.2f Hz (mean +/- SD), range %g–%g Hz\n', ...
        mean(peaks), std(peaks), min(peaks), max(peaks));
end
if any(assessed)
    gaps = peakAboveFitDB(assessed);
    fprintf('Peak minus background: median %.2f dB, range %+.2f to %+.2f dB\n', ...
        median(gaps), min(gaps), max(gaps));
end

if isgraphics(mainFig, 'figure')
    set(groot, 'CurrentFigure', mainFig);
end

%% %%% Average PPC across only significant units with shuffled comparison

% Prepare data
f = poolPPC.freqs;
isSig = poolPPC.isSigUnit;
nUnits = sum(isSig);
nFreqs = numel(f);

% Collect PPC values
allPPC       = nan(nUnits, nFreqs);
allShuffled  = nan(nUnits, nFreqs);
sigIdx = find(isSig);
for i = 1:nUnits
    allPPC(i,:)      = poolPPC.data{sigIdx(i)};
    allShuffled(i,:) = poolPPC.shufMean{sigIdx(i)};
end

% Compute mean/median PPC and shuffled
muPPC     = mean(allPPC, 1, 'omitnan');
medPPC    = median(allPPC, 1, 'omitnan');
muShuf    = mean(allShuffled, 1, 'omitnan');

% Bootstrap 99% CI
nBoot = 200;
bootMeanCI = nan(2, nFreqs);
bootMedCI  = nan(2, nFreqs);
bootShufCI = nan(2, nFreqs);

for fi = 1:nFreqs
    x_real = allPPC(:,fi);      x_real = x_real(~isnan(x_real));
    x_shuf = allShuffled(:,fi); x_shuf = x_shuf(~isnan(x_shuf));
    
    if numel(x_real) > 5
        bootMeanCI(:,fi) = prctile(bootstrp(nBoot, @mean, x_real), [1 99]);
        bootMedCI(:,fi)  = prctile(bootstrp(nBoot, @median, x_real), [1 99]);
    end
    if numel(x_shuf) > 5
        bootShufCI(:,fi) = prctile(bootstrp(nBoot, @mean, x_shuf), [1 99]);
    end
end

% Error bars
meanErr  = [bootMeanCI(2,:) - muPPC; muPPC - bootMeanCI(1,:)];
medErr   = [bootMedCI(2,:)  - medPPC; medPPC - bootMedCI(1,:)];
shufErr  = [bootShufCI(2,:) - muShuf; muShuf - bootShufCI(1,:)];

%% Bootstrap the Fig. 1G alpha-band peak frequency

% Run after 'Average PPC across only significant units'. Use the same units
% and curves as the figure. Fit five bins around each resampled peak.
ppcPeakBandHz = [7 15];
nPpcPeakBoot = 2000;
ppcPeakFreqHz = f(:).';
ppcAlphaBins = find(ppcPeakFreqHz >= ppcPeakBandHz(1) & ppcPeakFreqHz <= ppcPeakBandHz(2));
assert(numel(ppcAlphaBins) >= 2 && ppcAlphaBins(1) > 2 && ...
    ppcAlphaBins(end) <= numel(ppcPeakFreqHz) - 2, ...
    'Need alpha-band bins and two flanking bins on each side.');
assert(~isempty(sigIdx) && size(allPPC, 1) == numel(sigIdx), ...
    'Run the Fig. 1G average-spectrum section to populate the selected units.');

% Include the neighbors needed to fit peaks at the edges of the alpha band.
ppcPeakCols = (ppcAlphaBins(1) - 2):(ppcAlphaBins(end) + 2);
ppcPeakFreqHz = ppcPeakFreqHz(ppcPeakCols);
ppcPeakUnitSpectra = allPPC(:, ppcPeakCols);
ppcPeakObserved = [reshape(muPPC(ppcPeakCols), 1, []); reshape(medPPC(ppcPeakCols), 1, [])];

% Both probes on the same date are one recording day. Sample days within
% animal, then sample units within each drawn day, retaining whole spectra.
ppcPeakSessions = poolPPC.sessID(poolPPC.iSess(sigIdx));
assert(all(cellfun(@(s) ischar(s) && ~isempty(regexp(s, '_\d{6}_imec\d+$', 'once')), ...
    ppcPeakSessions)), 'Expected session IDs ending in _YYMMDD_imecN.');
[ppcPeakDays, ~, ppcPeakDayOfUnit] = unique(regexprep(ppcPeakSessions(:), '_imec\d+$', ''), 'stable');
[ppcPeakAnimals, ~, ppcPeakAnimalOfDay] = unique(regexprep(ppcPeakDays, '_\d{6}$', ''), 'stable');
ppcPeakUnitsByDay = arrayfun(@(d) find(ppcPeakDayOfUnit == d), ...
    (1:numel(ppcPeakDays)).', 'UniformOutput', false);
ppcPeakDaysByAnimal = arrayfun(@(a) find(ppcPeakAnimalOfDay == a), ...
    (1:numel(ppcPeakAnimals)).', 'UniformOutput', false);

ppcPeakRng = RandStream('mt19937ar', 'Seed', 1);
ppcPeakHz = nan(nPpcPeakBoot + 1, 2); % First row is the observed mean and median.
for ppcPeakDraw = 1:(nPpcPeakBoot + 1)
    if ppcPeakDraw == 1
        ppcPeakCurves = ppcPeakObserved;
    else
        ppcPeakSampledUnits = cell(numel(ppcPeakDays), 1);
        for ppcPeakAnimal = 1:numel(ppcPeakAnimals)
            ppcPeakAnimalDays = ppcPeakDaysByAnimal{ppcPeakAnimal};
            ppcPeakSampledDays = ppcPeakAnimalDays(randi(ppcPeakRng, ...
                numel(ppcPeakAnimalDays), numel(ppcPeakAnimalDays), 1));
            for ppcPeakDayDraw = 1:numel(ppcPeakAnimalDays)
                ppcPeakDayUnits = ppcPeakUnitsByDay{ppcPeakSampledDays(ppcPeakDayDraw)};
                ppcPeakSampledUnits{ppcPeakAnimalDays(ppcPeakDayDraw)} = ppcPeakDayUnits( ...
                    randi(ppcPeakRng, numel(ppcPeakDayUnits), numel(ppcPeakDayUnits), 1));
            end
        end
        ppcPeakSample = ppcPeakUnitSpectra(vertcat(ppcPeakSampledUnits{:}), :);
        ppcPeakCurves = [mean(ppcPeakSample, 1, 'omitnan'); median(ppcPeakSample, 1, 'omitnan')];
    end
    for ppcPeakSpectrum = 1:2
        ppcPeakCurve = ppcPeakCurves(ppcPeakSpectrum, :);
        if any(~isfinite(ppcPeakCurve))
            continue
        end
        [~, ppcPeakLocations] = findpeaks(ppcPeakCurve);
        ppcPeakCandidates = ppcPeakLocations(ppcPeakFreqHz(ppcPeakLocations) >= ppcPeakBandHz(1) & ...
            ppcPeakFreqHz(ppcPeakLocations) <= ppcPeakBandHz(2));
        if isempty(ppcPeakCandidates)
            continue
        end
        [~, ppcPeakBest] = max(ppcPeakCurve(ppcPeakCandidates));
        ppcPeakBin = ppcPeakCandidates(ppcPeakBest);
        ppcPeakNeighbors = ppcPeakBin + (-2:2);
        ppcPeakCenterHz = ppcPeakFreqHz(ppcPeakBin);
        ppcPeakFit = polyfit(ppcPeakFreqHz(ppcPeakNeighbors) - ppcPeakCenterHz, ...
            ppcPeakCurve(ppcPeakNeighbors), 2);
        if ppcPeakFit(1) >= 0
            continue
        end
        % Accept a vertex only near the observed crest and inside the alpha band.
        ppcPeakVertexHz = ppcPeakCenterHz - ppcPeakFit(2) / (2*ppcPeakFit(1));
        if ppcPeakVertexHz >= max(ppcPeakBandHz(1), ppcPeakFreqHz(ppcPeakBin - 1)) && ...
                ppcPeakVertexHz <= min(ppcPeakBandHz(2), ppcPeakFreqHz(ppcPeakBin + 1))
            ppcPeakHz(ppcPeakDraw, ppcPeakSpectrum) = ppcPeakVertexHz;
        end
    end
end

ppcPeakBootstrapHz = ppcPeakHz(2:end, :);
ppcPeakValidDraws = sum(isfinite(ppcPeakBootstrapHz), 1);
ppcPeakCI95 = nan(2, 2);
ppcPeakLabels = {'Mean'; 'Median'};
for ppcPeakSpectrum = 1:2
    if isfinite(ppcPeakHz(1, ppcPeakSpectrum)) && ppcPeakValidDraws(ppcPeakSpectrum) == nPpcPeakBoot
        ppcPeakCI95(:, ppcPeakSpectrum) = reshape( ...
            prctile(ppcPeakBootstrapHz(:, ppcPeakSpectrum), [2.5 97.5]), [], 1);
    else
        warning('PPCPeak:Undefined', ...
            '%s PPC spectrum: %d/%d valid fits. CI unavailable if any fit is undefined.', ...
            ppcPeakLabels{ppcPeakSpectrum}, ppcPeakValidDraws(ppcPeakSpectrum), nPpcPeakBoot);
    end
end
ppcPeakFrequency = table(ppcPeakLabels, ppcPeakHz(1,:).', ppcPeakCI95(1,:).', ...
    ppcPeakCI95(2,:).', ppcPeakValidDraws.', ...
    'VariableNames', {'Spectrum','PeakHz','CI95LowHz','CI95HighHz','ValidDraws'});
fprintf('\nFig. 1G PPC peak frequency (5-bin parabolic fit, 7-15 Hz), %d draws across %d recording days:\n', ...
    nPpcPeakBoot, numel(ppcPeakDays));
disp(ppcPeakFrequency)

%% Plot PPC spectrum

axPPC = subplot(1,2,2);
hold(axPPC,'on')

% Real PPC: mean ± CI
hMean = shadedErrorBar(f, muPPC, meanErr, ...
    'lineProps', {'Color', [0 0.4 0.8], 'LineWidth', 1.5}, ...
    'patchSaturation', 0.25);

% Real PPC: median ± CI
hMed = shadedErrorBar(f, medPPC, medErr, ...
    'lineProps', {'--', 'Color', [0.2 0.2 0.2], 'LineWidth', 1.2}, ...
    'patchSaturation', 0.2);

% Shuffled PPC: mean ± CI
hShuf = shadedErrorBar(f, muShuf, shufErr, ...
    'lineProps', {'--', 'Color', [0.5 0.1 0.1], 'LineWidth', 1.0}, ...
    'patchSaturation', 0.15);


% Horizontal color strip: fraction significant per frequency

% Truncated hot colormap: black -> red -> orange -> some yellow
hotFull = hot(256);
cmap = hotFull(1:185,:);
nColors = size(cmap,1);

fracMin = min(fractionSigPerFreq, [], 'omitnan');
fracMax = max(fractionSigPerFreq, [], 'omitnan');

if fracMax == fracMin
    fracMax = fracMin + eps;
end

% Set basic axis limits first
xlim(axPPC,[0 40])
ylim(axPPC,'padded')


% Put the colored strip exactly at the lower y-limit

yl = ylim(axPPC);
sigY = yl(1);

% Only use frequency bins that are plotted
plotFreqMask = f <= 40;

fStrip    = f(plotFreqMask);
fracStrip = fractionSigPerFreq(plotFreqMask);

% Bin edges halfway between neighboring frequency samples
freqEdges = nan(1,numel(fStrip)+1);

freqEdges(2:end-1) = ...
    (fStrip(1:end-1) + fStrip(2:end)) / 2;

% Extrapolate first and last edge by half a bin
freqEdges(1) = ...
    fStrip(1) - (fStrip(2)-fStrip(1))/2;

freqEdges(end) = ...
    fStrip(end) + (fStrip(end)-fStrip(end-1))/2;

for iF = 1:numel(fStrip)
    frac = fracStrip(iF);

    fracScaled = (frac-fracMin)/(fracMax-fracMin);
    colorIdx = round(fracScaled*(nColors-1))+1;
    colorIdx = max(1,min(nColors,colorIdx));

    plot(axPPC, ...
        freqEdges(iF:iF+1), ...
        [sigY sigY], ...
        'Color',cmap(colorIdx,:), ...
        'LineWidth',5, ...
        'Clipping','off');
end

% Keep the lower axis boundary exactly at the strip
yl = ylim(axPPC);
ylim(axPPC,[sigY-0.001 yl(2)]);
xlim(axPPC,[0 40]);

colormap(axPPC,cmap)
clim(axPPC,[fracMin fracMax])

% Formatting

xlabel(axPPC,'Frequency (Hz)')
ylabel(axPPC,'Spike-LFP coherence (PPC)')

box(axPPC,'off')
set(axPPC, ...
    'TickDir','out', ...
    'LineWidth',1.2, ...
    'FontSize',10)

% Legend in upper-right corner

lgd = legend(axPPC, ...
    [hMean.mainLine, hMed.mainLine, hShuf.mainLine], ...
    {'Mean','Median','Shuffled'}, ...
    'Location','northeast');

legend boxoff

% Small vertical colorbar below the legend

drawnow
axPos = get(axPPC,'Position');

cb = colorbar(axPPC,'eastoutside');

% Restore subplot size
set(axPPC,'Position',axPos);

cb.Label.String = {'Fraction', 'significant'};
cb.Label.FontSize = 8;
cb.Label.Rotation = 0;
cb.Label.HorizontalAlignment = 'center';
cb.Label.VerticalAlignment = 'middle';

drawnow
cb.Label.Position(1) = cb.Label.Position(1) + 4;

cb.FontSize = 8;
cb.TickDirection = 'out';

% Tick positions and labels rounded to two decimals
cbTicks = [fracMin mean([fracMin fracMax]) fracMax];
cb.Ticks = cbTicks;
cb.TickLabels = compose('%.2f',cbTicks);
cb.Box = 'off';
drawnow

% Small vertical bar inside the upper-right region, below the legend
cbWidth  = 0.015;
cbHeight = 0.15;

axPos = get(axPPC,'Position');

cbLeft   = axPos(1) + axPos(3) - 0.13;
cbBottom = axPos(2) + axPos(4) - 0.4;

set(cb,'Position',[cbLeft cbBottom cbWidth cbHeight]);

% Number of significant neurons

nTotal = numel(poolPPC.thisCluID);
percSig = 100 * nUnits / nTotal;

peakPPC = max([muPPC(:); medPPC(:); muShuf(:)], [], 'omitnan');

yl = ylim(axPPC);
textY = peakPPC + 0.06 * range(yl);

% Expand upper limit if needed
if textY >= yl(2)
    ylim(axPPC, [yl(1), textY + 0.06 * range(yl)]);
end

text(axPPC, ...
    mean(xlim(axPPC)), ...
    textY, ...
    sprintf('n = %d / %d neurons (%.1f%%)', ...
        nUnits, nTotal, percSig), ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 10);


set(gca, 'LineWidth', 1.2, 'Box', 'off','FontSize', 11,'FontName', 'Helvetica');


%% save POW and PPC figure  

% save figure as true vector PDF

figPath = 'figures';  % Figure PDF output directory.

fullFigname = ['Figure_POW_PPC_spectrum' '.pdf'];
set(figPowerPPC,'Color','w')   % ensure white background

exportgraphics(figPowerPPC, fullfile(figPath,fullFigname), ...
    'ContentType','vector', ...
    'BackgroundColor','white')
