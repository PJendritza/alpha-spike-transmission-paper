%% CCG peak lag versus neuron distance
% Exploratory analysis of full-session cross-correlogram (CCG) peak lags.
% Inputs in dataDir: poolData_con.mat (poolcon), and, in Fig. 3 mode,
% poolData_CONDIFF_struct.mat (poolConDiff). Use pools from the same run.
% getSessionListPaper defines the 58 penetrations. Statistics and Machine
% Learning Toolbox is required for the pointwise t intervals.
%
% With useFig3Pairs = true, the script selects the 8,044 pairs in Fig. 3I-K
% and joins them to poolcon by penetration, source ID, and target ID.
% Set it to false to plot all excitatory CCG candidates in the paper cohort
% that meet the lag (>=1 ms) and baseline coincidence (>=1e-4) thresholds.
%
% The first figure shows percentile bin means, individual pairs, and
% pair density. The pointwise t intervals for the bin means treat pairs
% as independent and ignore shared neurons and recording penetrations.
% Apparent speed is the inverse slope of lag versus measured separation.
% The second figure shows sensitivity to the number of percentile bins.
%
% The colored envelope is an exploratory model: lag = offset + distance/speed.
% Its speed and offset bounds are motivated by local cortical conduction
% and EPSP onset measurements, not calibrated on this marmoset dataset.
% See Shlosberg et al. (2008), doi:10.1016/j.neuroscience.2008.06.003,
% Davis et al. (2012), PMCID:PMC3521049, and paired human cortical recordings,
% doi:10.1093/cercor/bhac246. Counts outside the envelope quantify
% disagreement with these assumptions. They do not estimate a false-positive rate.

dataDir = fullfile('data', 'prepared', 'statistics', 'pooldata');  % Prepared connectivity and CONDIFF MAT files.
useFig3Pairs = true;

scriptDir = fileparts(mfilename('fullpath'));
repoRoot = fileparts(scriptDir);
if isfile(fullfile(repoRoot, 'getSessionListPaper.m'))
    addpath(repoRoot);
end
paperIDs = string(getSessionListPaper());
S = load(fullfile(dataDir, 'poolData_con.mat'), 'poolcon');
C = S.poolcon;

ccgKeep = ismember(string(C.sessID(:)), paperIDs) ...
    & C.isExcitatoryCon(:) == 1 ...
    & C.delay(:) >= 1 ...
    & C.ndbl_mean_rawprob(:) >= 1e-4;

ccgRows = find(ccgKeep);

if useFig3Pairs
    S = load(fullfile(dataDir, 'poolData_CONDIFF_struct.mat'), 'poolConDiff');
    P = S.poolConDiff;

    badFR = P.fr_source_high(:) < 0 | P.fr_source_low(:) < 0 ...
         | P.fr_target_high(:) < 0 | P.fr_target_low(:) < 0;

    fig3Keep = ismember(string(P.sessID(:)), paperIDs) ...
        & P.isExcitatoryCon(:) == 1 ...
        & ~isnan(P.peakXcorr_low_mediPred_c(:)) ...
        & ~isnan(P.peakXcorr_high_mediPred_c(:)) ...
        & ~badFR ...
        & ~(P.nSpks_source_low(:) < 10 | P.nSpks_source_high(:) < 10);

    assert(nnz(fig3Keep) == 8044, 'Expected 8,044 pairs in the Fig. 3 pool.');

    % Cluster IDs are local to a penetration. Match directed pairs.
    ccgKey = strcat(string(C.sessID(:)), '|', ...
        string(C.sourceNeuronID(:)), '|', string(C.targetNeuronID(:)));
    fig3Key = strcat(string(P.sessID(:)), '|', ...
        string(P.thisUID_source(:)), '|', string(P.thisUID_target(:)));
    wanted = fig3Key(fig3Keep);

    [found, loc] = ismember(wanted, ccgKey(ccgRows));
    assert(all(found), 'Some Fig. 3 pairs are missing from the CCG pool.');
    assert(numel(unique(wanted)) == numel(wanted) ...
        && nnz(ismember(ccgKey(ccgRows), wanted)) == numel(wanted), ...
        'Expected one CCG row per selected directed pair.');

    ccgRows = ccgRows(loc);
    ccgLag = C.delay(ccgRows);
    fig3Lag = P.thisPk_ms(fig3Keep);
    assert(all(abs(ccgLag(:) - fig3Lag(:)) < 1e-9), ...
        'Stored peak lags differ between the two pools.');
end

distance = C.neuronDistance(ccgRows);
lag = C.delay(ccgRows);
distance = distance(:);
lag = lag(:);
assert(~isempty(distance), 'No CCG pairs passed the selected filters.');
assert(all(isfinite(distance) & distance >= 0 & isfinite(lag)), ...
    'Some selected pairs are missing a valid distance or peak lag.');

%% CCG peak lag versus distance: binned, unbinned, and density

numBins = 10;         % Number of percentile bins in the left panel
distanceBinUm = 50;   % Density cell width, in microns
lagBinMs = 0.5;       % Density cell height, in milliseconds

% Literature-informed distance-lag envelope parameters
speedRange = [0.15 0.60];    % Effective velocity (m/s)
offsetRange = [0.5 3.0];     % Zero-distance delay (ms)

% Percentile-bin means and pointwise 95% t intervals
edges = unique(prctile(distance, linspace(0, 100, numBins + 1)));
assert(numel(edges) >= 3, 'Need at least two distinct distance bins.');

[~, ~, bin] = histcounts(distance, edges);
binSize = [numel(edges) - 1, 1];
pairCount = accumarray(bin, 1, binSize);
meanDistance = accumarray(bin, distance, binSize, @mean);
meanLag = accumarray(bin, lag, binSize, @mean);
sdLag = accumarray(bin, lag, binSize, @std);

nonempty = pairCount > 0;
assert(nnz(nonempty) >= 2, 'Need at least two occupied bins to fit a line.');

ci95 = nan(binSize);
hasCI = pairCount > 1;
ci95(hasCI) = tinv(0.975, pairCount(hasCI) - 1) ...
    .* sdLag(hasCI) ./ sqrt(pairCount(hasCI));

% Linear fits and 95% confidence bands of the mean regression line
[fitBin, SBin] = polyfit(meanDistance(nonempty), meanLag(nonempty), 1);
xFit = linspace(min(meanDistance(nonempty)), max(meanDistance(nonempty)), 100);
yFit = polyval(fitBin, xFit);
RinvBin = inv(SBin.R);
covBin = (RinvBin * RinvBin.') * (SBin.normr^2 / SBin.df);
XGridBin = [xFit(:), ones(numel(xFit), 1)];
ciFitBin = tinv(0.975, SBin.df) * sqrt(sum((XGridBin * covBin) .* XGridBin, 2)).';

[fitRaw, SRaw] = polyfit(distance, lag, 1);
xRaw = linspace(min(distance), max(distance), 100);
yRaw = polyval(fitRaw, xRaw);
RinvRaw = inv(SRaw.R);
covRaw = (RinvRaw * RinvRaw.') * (SRaw.normr^2 / SRaw.df);
XGridRaw = [xRaw(:), ones(numel(xRaw), 1)];
ciFitRaw = tinv(0.975, SRaw.df) * sqrt(sum((XGridRaw * covRaw) .* XGridRaw, 2)).';

% Pair counts for the density panel
distanceEdges = 0:distanceBinUm: ...
    ceil(max(distance) / distanceBinUm) * distanceBinUm;
lagEdges = (1 - lagBinMs/2):lagBinMs:(max(lag) + lagBinMs);

pairDensity = histcounts2(distance, lag, distanceEdges, lagEdges);
distanceCenters = distanceEdges(1:end-1) + distanceBinUm/2;
lagCenters = lagEdges(1:end-1) + lagBinMs/2;

% Envelope classification counts
lowerSlope = 1 / (1000 * speedRange(2));  % ms per micron
upperSlope = 1 / (1000 * speedRange(1));

lagMs = lag(:);
lowerLag = offsetRange(1) + lowerSlope * distance(:);
upperLag = offsetRange(2) + upperSlope * distance(:);

belowBand = lagMs < lowerLag;
aboveBand = lagMs > upperLag;
insideBand = lagMs >= lowerLag & lagMs <= upperLag;

totalPairs = numel(lagMs);
counts = [nnz(belowBand); nnz(insideBand); nnz(aboveBand)];
pct = 100 * counts / totalPairs;

% Create a fresh three-panel layout
fig = figure('Color', 'w', 'Position', [100 100 736 389]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
fitColor = [0.22 0.22 0.22];
ciColor = [0.55 0.55 0.55];

% Panel 1: Percentile-bin means
ax1 = nexttile(tl, 1);
hold(ax1, 'on');
patch(ax1, [xFit, fliplr(xFit)], [yFit - ciFitBin, fliplr(yFit + ciFitBin)], ...
    ciColor, 'EdgeColor', 'none', 'FaceAlpha', 0.30);
plot(ax1, xFit, yFit, '-', 'Color', fitColor, 'LineWidth', 1.8);
errorbar(ax1, meanDistance(nonempty), meanLag(nonempty), ci95(nonempty), ...
    'ko', 'LineStyle', 'none', 'MarkerFaceColor', 'w', ...
    'MarkerSize', 6, 'CapSize', 0, 'LineWidth', 1.2);
title(ax1, sprintf('Percentile-bin means (%d bins)', nnz(nonempty)), ...
    'FontWeight', 'normal');

% Panel 2: Individual pairs
ax2 = nexttile(tl, 2);
hold(ax2, 'on');
scatter(ax2, distance, lag, 9, [0.20 0.22 0.24], 'filled', ...
    'MarkerFaceAlpha', 0.12, 'MarkerEdgeColor', 'none');
patch(ax2, [xRaw, fliplr(xRaw)], [yRaw - ciFitRaw, fliplr(yRaw + ciFitRaw)], ...
    ciColor, 'EdgeColor', 'none', 'FaceAlpha', 0.30);
plot(ax2, xRaw, yRaw, '-', 'Color', fitColor, 'LineWidth', 1.8);
title(ax2, sprintf('Within envelope: %d/%d pairs (%.1f%%)', ...
    counts(2), totalPairs, pct(2)), 'FontWeight', 'normal');

% Panel 3: Pair density with the same unbinned fit
ax3 = nexttile(tl, 3);
hDensity = imagesc(ax3, distanceCenters, lagCenters, pairDensity.');
hDensity.AlphaData = pairDensity.' > 0;
hold(ax3, 'on');

shades = linspace(0.85, 0.05, 256).';
colormap(ax3, repmat(shades, 1, 3));
set(ax3, 'YDir', 'normal', 'ColorScale', 'log', 'Color', 'w');
clim(ax3, [1, max(2, max(pairDensity(:)))]);

patch(ax3, [xRaw, fliplr(xRaw)], [yRaw - ciFitRaw, fliplr(yRaw + ciFitRaw)], ...
    ciColor, 'EdgeColor', 'none', 'FaceAlpha', 0.30);
plot(ax3, xRaw, yRaw, '-', 'Color', fitColor, 'LineWidth', 1.8);
title(ax3, 'Pair density', 'FontWeight', 'normal');

cb = colorbar(ax3);
cb.Label.String = 'Pairs per cell';

% Keep ax1 on auto; match scatter and density axes and mark threshold
xMaxBin = ceil(max(meanDistance(nonempty)) * 1.005 / 50) * 50;
xMaxRaw = ceil(max(distance) * 1.03 / 100) * 100;

xlim(ax1, [0, xMaxBin]);
ylim(ax1, 'auto');
xlim(ax2, [0, xMaxRaw]);
ylim(ax2, [0.8, max(lag) + 0.5]);
xlim(ax3, [0, xMaxRaw]);
ylim(ax3, ylim(ax2));

ylabel(ax1, 'Mean delay (ms)');
ylabel(ax2, 'Delay (ms)');
ylabel(ax3, 'Delay (ms)');

yline(ax2, 1, ':', 'Color', [0.5 0.5 0.5]);
yline(ax3, 1, ':', 'Color', [0.5 0.5 0.5]);

% Format axes and fit labels
axs = [ax1 ax2 ax3];
slopes = [fitBin(1), fitRaw(1), fitRaw(1)];

for k = 1:numel(axs)
    velocityLabel = '\it v\rm unavailable';
    if slopes(k) > 0
        velocityLabel = sprintf('\\it v\\rm = %.2f m/s', 1e-3 / slopes(k));
    end

    text(axs(k), 0.05, 0.95, ...
        {sprintf('n = %d pairs', numel(lag)), velocityLabel}, ...
        'Units', 'normalized', 'VerticalAlignment', 'top', ...
        'FontSize', 11, 'Interpreter', 'tex');
    xlabel(axs(k), 'Neuron distance (\mum)');
    set(axs(k), 'FontSize', 11, 'LineWidth', 1.2, ...
        'TickDir', 'out', 'Box', 'off', 'Layer', 'top');
end

% Add literature-informed distance-lag envelope shading behind all plots
drawnow
shade = [0.70 0.83 0.98;
         0.73 0.90 0.75;
         0.98 0.80 0.65];

for k = 1:numel(axs)
    ax = axs(k);
    delete(findobj(ax, 'Type', 'patch', 'Tag', 'LagResidualBand'));
    hold(ax, 'on');

    xLimits = xlim(ax);
    yLimits = ylim(ax);
    xBand = linspace(xLimits(1), xLimits(2), 200);
    xPolygon = [xBand, fliplr(xBand)];

    lower = offsetRange(1) + lowerSlope * xBand;
    upper = offsetRange(2) + upperSlope * xBand;
    bottom = repmat(yLimits(1), size(xBand));
    top = repmat(yLimits(2), size(xBand));
    lower = min(max(lower, bottom), top);
    upper = min(max(upper, bottom), top);

    regionY = [bottom, fliplr(lower);
               lower,  fliplr(upper);
               upper,  fliplr(top)];

    hPatch = gobjects(3, 1);
    for r = 1:3
        hPatch(r) = patch(ax, xPolygon, regionY(r, :), shade(r, :), ...
            'EdgeColor', 'none', 'FaceAlpha', 0.55, 'Tag', 'LagResidualBand');
    end
    set(ax, 'SortMethod', 'childorder');
    uistack(hPatch, 'bottom');

    xlim(ax, xLimits);
    ylim(ax, yLimits);
end

% Summary printout
lastBin = find(nonempty, 1, 'last');
lastDistances = distance(bin == lastBin);
fprintf('Pairs: %d across %d penetrations\n', ...
    numel(distance), numel(unique(C.sessID(ccgRows))));
fprintf('Farthest bin: mean %.1f um, range %.1f-%.1f um (n = %d)\n', ...
    mean(lastDistances), min(lastDistances), max(lastDistances), numel(lastDistances));
fprintf('Maximum distance: %.1f um. Pairs over 1 mm: %d/%d\n', ...
    max(distance), nnz(distance > 1000), numel(distance));
fprintf('Binned fit (%d bins): slope %.3f ms/mm, intercept %.3f ms\n', ...
    nnz(nonempty), 1000 * fitBin(1), fitBin(2));
fprintf('Unbinned fit: slope %.3f ms/mm, intercept %.3f ms\n', ...
    1000 * fitRaw(1), fitRaw(2));

region = {'Below (blue)'; 'Within (green)'; 'Above (orange)'};
disp(table(region, counts, pct, ...
    'VariableNames', {'Region', 'Pairs', 'Percent'}));
fprintf('Outside envelope: %d/%d pairs (%.1f%%)\n', ...
    counts(1) + counts(3), totalPairs, pct(1) + pct(3));

%% save fig

figPath = 'figures';  % Figure PDF output directory.

fullFigname = ['Delay_vs_Distance' '.pdf'];
set(gcf,'Color','w')   % ensure white background

exportgraphics(gcf, fullfile(figPath,fullFigname), ...
    'ContentType','vector', ...
    'BackgroundColor','white')


%% Sensitivity of the CCG lag-distance slope to percentile binning

requestedBins = (4:40).';
actualBins = zeros(size(requestedBins));
slopeMsPerMm = nan(size(requestedBins));

for k = 1:numel(requestedBins)
    edges = unique(prctile(distance, linspace(0, 100, requestedBins(k) + 1)));
    if numel(edges) < 3
        continue
    end
    [~, ~, bin] = histcounts(distance, edges);

    assigned = bin > 0;
    if ~any(assigned)
        continue
    end

    nBins = numel(edges) - 1;
    counts = accumarray(bin(assigned), 1, [nBins, 1]);
    binDistance = accumarray(bin(assigned), distance(assigned), [nBins, 1], @mean);
    binLag = accumarray(bin(assigned), lag(assigned), [nBins, 1], @mean);

    occupied = counts > 0;
    actualBins(k) = nnz(occupied);
    if actualBins(k) >= 2
        coefficients = polyfit(binDistance(occupied) / 1000, binLag(occupied), 1);
        slopeMsPerMm(k) = coefficients(1);
    end
end

unbinnedFit = polyfit(distance / 1000, lag, 1);
isTen = requestedBins == 10;
validFit = isfinite(slopeMsPerMm);

figure('Color', 'w', 'Position', [100 100 736 389]);
hold on
hSweep = plot(requestedBins, slopeMsPerMm, 'o-', ...
    'Color', [0.12 0.36 0.58], 'MarkerSize', 4, 'LineWidth', 1.2);
hTen = plot(10, slopeMsPerMm(isTen), 'o', ...
    'Color', [0.12 0.36 0.58], 'MarkerFaceColor', [0.12 0.36 0.58], ...
    'MarkerSize', 8);
hRaw = yline(unbinnedFit(1), '--k', 'LineWidth', 1.2);

xlabel('Requested number of percentile bins');
ylabel('Slope (ms/mm)');
legend([hSweep hTen hRaw], {'Fit to bin means', 'Original 10 bins', 'Unbinned fit'}, ...
    'Location', 'best', 'Box', 'off');
set(gca, 'FontSize', 11, 'LineWidth', 1.2, 'TickDir', 'out', 'Box', 'off');

positiveSlope = slopeMsPerMm;
positiveSlope(positiveSlope <= 0) = NaN;
apparentSpeed = 1 ./ positiveSlope;  % mm/ms equals m/s

sweepResults = table(requestedBins, actualBins, slopeMsPerMm, apparentSpeed);
disp(sweepResults)
fprintf('Binned slope range: %.3f to %.3f ms/mm\n', ...
    min(slopeMsPerMm(validFit)), max(slopeMsPerMm(validFit)));
fprintf('10-bin slope: %.3f ms/mm | unbinned slope: %.3f ms/mm\n', ...
    slopeMsPerMm(isTen), unbinnedFit(1));


%%

%% Fig. 3G binned fit: penetration-bootstrap statistics

xUm = distance(:);
yMs = lag(:);
pairPenetrations = C.sessID(ccgRows);
if ~iscell(pairPenetrations)
    pairPenetrations = cellstr(pairPenetrations);
end
[penetrations, ~, penIdx] = unique(pairPenetrations(:), 'stable');
nPen = numel(penetrations);
rowsByPen = arrayfun(@(k) find(penIdx == k), (1:nPen).', ...
    'UniformOutput', false);

nBoot = 10000;
bootStream = RandStream('mt19937ar', 'Seed', 1);
bootSlope = nan(nBoot, 1);
for iBoot = 1:nBoot
    sampledPen = randi(bootStream, nPen, nPen, 1);
    rows = vertcat(rowsByPen{sampledPen});
    xb = xUm(rows);
    yb = yMs(rows);

    bootEdges = unique(prctile(xb, linspace(0, 100, numBins + 1)));
    if numel(bootEdges) < 3
        continue
    end
    [~, ~, bootBin] = histcounts(xb, bootEdges);
    binSize = [numel(bootEdges) - 1, 1];
    occupied = accumarray(bootBin, 1, binSize) > 0;
    if nnz(occupied) < 2
        continue
    end
    binX = accumarray(bootBin, xb, binSize, @mean);
    binY = accumarray(bootBin, yb, binSize, @mean);
    coeff = polyfit(binX(occupied), binY(occupied), 1);
    bootSlope(iBoot) = 1000 * coeff(1);  % ms/mm
end

bootSlope = bootSlope(isfinite(bootSlope));
nValid = numel(bootSlope);
assert(nValid > 0, 'No valid bootstrap slopes.');

slope = 1000 * fitBin(1);
slopeCI = prctile(bootSlope, [2.5 97.5]);

% Same two-sided percentile-bootstrap test as the Fig. 4 phase offset.
nZero = nnz(bootSlope == 0);
pBoot = 2 * min(nnz(bootSlope > 0) + 0.5*nZero, ...
                nnz(bootSlope < 0) + 0.5*nZero) / nValid;

fprintf('Binned fit: %d pairs, %d penetrations, %d/%d valid draws\n', ...
    numel(yMs), nPen, nValid, nBoot);
fprintf('Slope: %.2f ms/mm (95%% CI %.2f to %.2f)\n', slope, slopeCI);
if pBoot == 0
    fprintf('Two-sided bootstrap P < %.4g (bootstrap resolution)\n', 2/nValid);
else
    fprintf('Two-sided bootstrap P = %.4g\n', pBoot);
end

if slope > 0 && all(slopeCI > 0)
    velocityCI = 1 ./ slopeCI([2 1]);
    fprintf('Apparent velocity: %.2f m/s (95%% CI %.2f to %.2f)\n', ...
        1/slope, velocityCI);
end
