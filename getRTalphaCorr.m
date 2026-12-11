function getRTalphaCorr(sessID)

% Extract reaction times from target fixations and align the prestimulus alpha envelope.
% P. Jendritza Sep. 2025


addpath(genpath('ext'))
addpath analysis_connectivity


rndSessNum = str2double(strjoin(regexp(sessID, '\d', 'match'), ''));
rng(rndSessNum); % for reproducibility 

% load the spike data
[cfg, clu, spkMeta, nidaq, bhv, tr] = loadSession(sessID, 'RFbarMapTask'); 

nTrls = numel(tr.trNr);


%% get RT data from eye trace for each trial


for itr = 1:nTrls

thisFixP_x = tr.fixPosXY(1,itr); 
thisFixP_y = tr.fixPosXY(2,itr);

thisEye_x = tr.eyeData{itr}(:,1);
thisEye_y = tr.eyeData{itr}(:,2);


[thisEye_x, thisEye_y, blinkMask] = removeBlinksFromEye(thisEye_x, thisEye_y); % overwrite blinks with NaN

rewartT = bhv(itr).BehavioralCodes.CodeTimes(find(bhv(itr).BehavioralCodes.CodeNumbers==1));
if isempty(rewartT)
    rewartT = NaN;
end

mk10T = tr.mk10T(itr);
eyeStartT = tr.eyeStartT(itr);      
thisFixPtOnT = mk10T - eyeStartT;
thisFixPtOn_index = round(thisFixPtOnT * 1000);

thisRewardT = rewartT - eyeStartT;
% --- Parameters ---
thresholdDeg = 0.5;
trt.thresholdDeg = thresholdDeg;
minDurationSamples = 50;
trt.minDurationSamples = minDurationSamples;
minFixStart = round(thisFixPtOnT * 1000) + 50;  % enforce start after fix onset + 50 ms

% --- Compute deviation from fixation ---
xDist = abs(thisEye_x - thisFixP_x);
yDist = abs(thisEye_y - thisFixP_y);
isInFixWindow = (xDist < thresholdDeg) & (yDist < thresholdDeg);

% --- Find runs of fixation ---
isInFixWindow = isInFixWindow(:)';  % row vector for strfind
starts = strfind([0 isInFixWindow], [0 1]);
ends   = strfind([isInFixWindow 0], [1 0]);
durations = ends - starts + 1;

% --- Find first run after threshold time ---
validRunIdx = find(durations >= minDurationSamples & starts > minFixStart, 1, 'first');

if any(starts <= minFixStart)
    trt.eyeWasOnFixP_already_preStim(itr) = true;
else
    trt.eyeWasOnFixP_already_preStim(itr) = false;
end

% --- Return result ---
if ~isempty(validRunIdx)
    firstFixIdx = starts(validRunIdx);

    % Reject fixations preceded by or coinciding with a blink.
    if any(blinkMask(1:firstFixIdx))
        firstFixIdx = NaN;
    end

else
    firstFixIdx = NaN;
end


% Compute prestimulus eye position relative to the target.


this_medXeyepreStim = median(thisEye_x(1:thisFixPtOn_index)); % median eye position before the stim onset
this_medYeyepreStim = median(thisEye_y(1:thisFixPtOn_index)); % median eye position before the stim onset

this_medXeyepreStim_rel = this_medXeyepreStim-thisFixP_x; % median eye position before the stim onset relative to stim location 
this_medYeyepreStim_rel = this_medYeyepreStim-thisFixP_y; % median eye position before the stim onset relative to stim location 


% --- Plot relative to fixation onset ---
plotOpt = true;
if plotOpt

    % time axis in seconds, relative to fix onset
    t_sec = ((1:numel(thisEye_x))/1000) - thisFixPtOnT;  % assuming eyeData is at 1 kHz

    % convert important times into same scale
    rewartT_rel   = (rewartT/1000) - thisFixPtOnT;   % reward time [s]
    firstFix_rel  = (firstFixIdx/1000) - thisFixPtOnT;  % detected fixation [s]

    hold off
    plot(t_sec, thisEye_x, 'b')
    hold on
    plot(t_sec, thisEye_y, 'g')

    % fixation window shading (±fllim around fixation point position)
    fllim = 0.5;
    fill([t_sec(1) t_sec(end) t_sec(end) t_sec(1)], ...
         thisFixP_y + [-fllim -fllim fllim fllim], ...
         [0 1 0], 'FaceAlpha', 0.1, 'EdgeColor', 'none');
    fill([t_sec(1) t_sec(end) t_sec(end) t_sec(1)], ...
         thisFixP_x + [-fllim -fllim fllim fllim], ...
         [0 0 1], 'FaceAlpha', 0.1, 'EdgeColor', 'none');

    % add text labels to the fixation windows (on left side of plot)
    xLeft = min(t_sec) + 0.02*range(t_sec);  % a bit right of axis
    text(xLeft, thisFixP_y, sprintf('Fix window Y ±%.1f°', fllim), ...
         'Color',[0 0.6 0], 'FontSize',8, 'HorizontalAlignment','left', 'VerticalAlignment','bottom');
    text(xLeft, thisFixP_x, sprintf('Fix window X ±%.1f°', fllim), ...
         'Color',[0 0 0.8], 'FontSize',8, 'HorizontalAlignment','left', 'VerticalAlignment','top');

    % vertical markers
    xline(0, '--k', 'Fix Point On');          % fixation onset = reference time
    if ~isnan(rewartT_rel),  xline(rewartT_rel, 'm--', 'Reward'); end
    if ~isnan(firstFix_rel), xline(firstFix_rel, 'b--', 'First Fix'); end

    % --- set symmetric y limits based on largest excursion ---
    maxAbsEye = max([abs(thisEye_x(:)); abs(thisEye_y(:))]);  % largest abs value
    ylim([-maxAbsEye-2, maxAbsEye+2]);  % add ±4° margin

    xlabel('Time relative to fix point onset (s)')
    ylabel('Eye position (deg)')
    title(['Trial ' num2str(itr)])
    legend({'Eye X','Eye Y'}, 'Location', 'best')
    xlim tight
    set(gcf,'Color','w');
    box off

    
    drawnow
    pause
end

% 
% if firstFixIdx>20000 % inspect long trials
%     pause


trt.rt_fix(itr) = firstFixIdx - thisFixPtOnT*1000;
trt.fixPtOnT_abs(itr) = mk10T; 
trt.fixPtOnT_tr(itr) = thisFixPtOnT;

trt.medXeyepreStim_rel(itr) = this_medXeyepreStim_rel;
trt.medYeyepreStim_rel(itr) = this_medYeyepreStim_rel;

trt.medXeyepreStim(itr) = this_medXeyepreStim;
trt.medYeyepreStim(itr) = this_medYeyepreStim;

trt.thisFixP_x(itr) = thisFixP_x;
trt.thisFixP_y(itr) = thisFixP_y;


% pause

end

%% plot the RT histogram 

figure('Name', [cfg.sessionID ' - Fix On RT'], 'Position', [100 100 400 400])

% define bin width in ms
binWidth_ms = 50;  % e.g., 50 ms bins
edges_ms = 0:binWidth_ms:max(trt.rt_fix(~isnan(trt.rt_fix))); 

h = histogram(trt.rt_fix/1000, edges_ms/1000, ...
    'FaceColor', [0.2 0.4 0.8], 'EdgeColor', 'none');

xlabel('Reaction time (s)')
ylabel('Count')
title([cfg.sessionID ' - fixation RTs'], 'Interpreter','none')
box off
set(gcf,'Color','w');

% --- add n = text ---
nTrials = sum(~isnan(trt.rt_fix));
xPos = max(edges_ms)/1000 * 0.95;   % near right edge
yPos = max(h.Values) * 0.95;        % near top
text(xPos, yPos, sprintf('n = %d', nTrials), ...
    'HorizontalAlignment','right', 'VerticalAlignment','top', 'FontSize',10)


%% load and process the full lfp

% load the processed mean lfp (mean accross channels)
fileName =   [cfg.sessionID  '_LFPstruct'  '.mat'];
baseDir = fullfile( cfg.codeDir, 'statistics', 'output');
folderName = cfg.sessionID;
targetDirStats = fullfile(baseDir, folderName);


% Check if the folder exists
if ~exist(targetDirStats, 'dir')
    % If the folder does not exist, create it
    mkdir(targetDirStats);
    disp('Created session folder in statistics\output')
end
load(fullfile(targetDirStats, fileName), 'lfps')


% get lfp data and info
lfp = lfps.lfp_processed;
fs = lfps.fs;

% Interpolate NaNs in single-channel lfp
if any(isnan(lfp))
    if sum(isnan(lfp))>5
        error('too many nans! >5')
    end
    warning('lfp contains NaNs — interpolating linearly.');
    t = 1:numel(lfp);
    lfp = interp1(t(~isnan(lfp)), lfp(~isnan(lfp)), t, 'linear', 'extrap');
end

nLfp = numel(lfp);

% Start LFP time axis at eye.t(1) so it shares the same reference
tLfp = (0:nLfp-1)'/fs;


% get 
f0 = 11;    % center frequency
bw = 4;     % +/- Hz around f0
[b, a] = butter(4, [(f0-bw) (f0+bw)]/(fs/2), 'bandpass');

padLen = 2 * fs;  % 2 seconds of padding on each side
lfp_padded = padarray(lfp, [0 padLen], 'symmetric', 'both');

lfp_filt = filtfilt(b, a, lfp_padded);
lfp_hilbert = hilbert(lfp_filt')';

% Now remove padding
lfp_filt     = lfp_filt(:, padLen+1:end-padLen);
lfp_hilbert  = lfp_hilbert(:, padLen+1:end-padLen);

% Compute phase and envelope from unpadded Hilbert signal
lfp_phase    = angle(lfp_hilbert);
lfp_envelope = abs(lfp_hilbert);

%% get mua and process

cluSel =     clu.ch<cfg.topChanM & clu.ch>cfg.botChanM; % select all clusters in teh cortex


selCluIds = clu.cluster_id(cluSel);

% find all spikes that are in the cortex
idxIn = ismember(clu.spike_clusters, selCluIds);

samplRate = 30000;
muaSpkTs = double(clu.spike_times(idxIn))/samplRate;

s_lfp = size(lfp,2)/1000; % size of lfp in seconds
startBinT = 0;
endBinT = s_lfp;
binWidth = 0.001; % ms resulition

mua = double(discretizeSpkT(muaSpkTs, startBinT, endBinT, binWidth));
mua_smooth = gaussSmooth(mua, 1000, 50);

% filter for alpha power
f0 = 11;    % center frequency
bw = 4;     % +/- Hz around f0
[b, a] = butter(4, [(f0-bw) (f0+bw)]/(fs/2), 'bandpass');

padLen = 2 * fs;  % 2 seconds of padding on each side
mua_padded = padarray(mua_smooth, [0 padLen], 'symmetric', 'both');

mua_filt = filtfilt(b, a, mua_padded);
mua_hilbert = hilbert(mua_filt')';

% Now remove padding
mua_filt     = mua_filt(:, padLen+1:end-padLen);
mua_hilbert  = mua_hilbert(:, padLen+1:end-padLen);

% Compute phase and envelope from unpadded Hilbert signal
mua_phase    = angle(mua_hilbert);
mua_envelope = abs(mua_hilbert);


%% Build photodione trace from trial chunks

n_ms_full = size(lfp, 2); % number of samples of full data (ms)

Pd_trtrace = false(1, n_ms_full);

ntr = size(tr.pd,2);
for itr = 1:ntr
    pdOns = tr.pdOn_fixed{itr};
    pdOffs = tr.pdOff_fixed{itr};

    aStartT = round(tr.eyeStartT(itr)*1000); % absolute tr start time in ms
    nOns = size(pdOns, 2);
    nOffs = size(pdOns, 2);

    if nOffs~=nOns
        error('number of pd on an offs do not matche')
    end
    for ion = 1:nOns
    onAbs =  pdOns(ion) +  aStartT;
    offAbs =  pdOffs(ion) +  aStartT;
    Pd_trtrace(onAbs:offAbs)  =  true;
    end
end


%%  load saccade on and offset times
fileName =   [cfg.sessionID  '_SACCSESSstruct'  '.mat'];
baseDir = fullfile( cfg.codeDir, 'statistics', 'output');
targetDirStats = fullfile(baseDir, cfg.sessionID);
load(fullfile(targetDirStats, fileName), 'saccSess')


%% Build the full saccade indicator trace

n_ms_full = size(lfp, 2); % number of samples of full data (ms)
fullSC = false(1, n_ms_full);
saccSel = saccSess.saccAmpl>0.5 & saccSess.saccAmpl<inf; % selection

saccOnsT = saccSess.saccOnsetT(saccSel);
saccOffT = saccSess.saccOffsetT(saccSel);

nsc = sum(saccSel);

for isc = 1:nsc
    fullSC(saccOnsT(isc):saccOffT(isc))  =  true;
end

%% Extract target-aligned photodiode and LFP traces


offset_ms = 3000; %  
offset = round(offset_ms * fs / 1000);

% all fixation onset times
lcs_all= round(trt.fixPtOnT_abs*1000);


% STA for all trials

[trt.Pd_trace,  trt.isValid_lcs]  = getSTAkeep(lcs_all, offset, Pd_trtrace(:).');
[trt.lfp_envelope,           ~ ]  = getSTAkeep(lcs_all, offset, lfp_envelope(:).');
[trt.mua_envelope,           ~ ]  = getSTAkeep(lcs_all, offset, mua_envelope(:).');
[trt.lfp_filt,               ~ ]  = getSTAkeep(lcs_all, offset, lfp_filt(:).');
[trt.lfp_phase,              ~ ]  = getSTAkeep(lcs_all, offset, lfp_phase(:).');
[trt.mua_smooth,             ~ ]  = getSTAkeep(lcs_all, offset, mua_smooth(:).');
[trt.fullSC,                 ~ ]  = getSTAkeep(lcs_all, offset, fullSC(:).');

% store
trt.offset_ms = offset_ms; 
trt.offset = offset;
trt.sta_t   = (-offset:offset) / fs;

%% Plot stimulus occurrence around target onset


rtfix_raw  = trt.rt_fix;

nTrials = sum(~isnan(rtfix_raw));

offset_ms = 3000; %  
offset = round(offset_ms * fs / 1000);

% all fixation onset times
lcs_all= round(trt.fixPtOnT_abs*1000);

% all valid fixation onset times
isValidTr = ~isnan(rtfix_raw);

% STA for all trials

[trt.Pd_trace, isValid] = getSTAkeep(lcs_all, offset, Pd_trtrace(:).');

STA_all = mean(trt.Pd_trace(isValidTr, :), 'omitnan');

sta_t   = (-offset:offset) / fs;

figure('Name', [cfg.sessionID], 'Position', [100 100 1100 400]); clf; hold on
plot(sta_t, STA_all, 'k', 'LineWidth', 1.5)

xlabel('Time around fixP on (s)')
ylabel('Stimulus presence')
legend({sprintf('All RTs (n=%d)', nTrials)}, 'Location','best')

grid on
set(gcf,'Color','w')

xlim([-3 1])


title(sprintf('%s\nFixation point onset aligned – stimulus presence from photodiode', cfg.sessionID), ...
    'Interpreter','none')

% save figure
if true
    fileName = [cfg.sessionID '_stimPresencePD.png'];
    targetDir = fullfile(cfg.codeDir, 'figures', 'RTalphaCorr');
    if ~exist(targetDir, 'dir'), mkdir(targetDir); end
    saveas(gcf, fullfile(targetDir, fileName));
    disp(['Figure saved: ' fullfile(targetDir, fileName)])
end

%% Split RTs into N percentile bins (equal size), compute fixation-aligned STA and correlation at fixed timepoint

rtfix_raw  = trt.rt_fix;

nBins = 12;  % <-- choose arbitrary number of bins

% ---- RT range selection (set limits here) ----
rtMin = 0;    % ms
rtMax = 1500;   % ms (was 3000 but Coal seems shorter
rtSel = rtfix_raw >= rtMin & rtfix_raw <= rtMax;
% ---------------------------------------------

% define percentiles for binning (only from selected RTs)
prcEdges = prctile(rtfix_raw(rtSel), linspace(0,100,nBins+1));
binCenters = (prcEdges(1:end-1) + prcEdges(2:end)) / 2;

% assign each trial to a bin
[~,~,binIdx] = histcounts(rtfix_raw, prcEdges);

offset_ms = 5000;
offset = round(offset_ms * fs / 1000);
sta_t   = (-offset:offset) / fs;

colors = cool(nBins);


figure('Name', [cfg.sessionID], 'Position', [100 100 1700 400])

clf; 
subplot(1,3,1:2)

hold on


STA_bins = nan(numel(sta_t),nBins);
legStr = cell(1,nBins);

fromTCol = -0.35;
toTCol = -0.25;
fromICol = find(sta_t>=fromTCol, 1, 'first');
toICol = find(sta_t<toTCol, 1, 'last');
binSTAVal = [];

for b = 1:nBins
    % apply both RT selection and bin selection
    trSel = rtSel & (binIdx==b);
    nTrials = sum(trSel);
    if nTrials==0, continue; end

    lcs   = round(trt.fixPtOnT_abs(trSel)*1000);
    STA_bins(:,b) = getSTA(lcs, offset, lfp_envelope(:).');
    plot(sta_t, STA_bins(:,b), 'Color', colors(b,:), 'LineWidth', 1.5)

    legStr{b} = sprintf('Bin %d (%.0f–%.0f ms, n=%d)', ...
        b, prcEdges(b), prcEdges(b+1), nTrials);

    binSTAVal(b,:) = mean(STA_bins(fromICol:toICol, b));
end

xlabel('Time around fixP on (s)')
ylabel('Alpha amplitude (μV)')
legend(legStr(~cellfun(@isempty,legStr)), 'Location','west')


grid on
set(gcf,'Color','w')


yl = ylim; % current y-limits
x_patch = [fromTCol toTCol toTCol fromTCol];
y_patch = [yl(1) yl(1) yl(2) yl(2)];

hold on
hPatch = patch(x_patch, y_patch, [0.7 0.7 0.7], ...
    'FaceAlpha', 0.3, 'EdgeColor', 'none'); % shaded area

% Exclude patch from legend
set(get(get(hPatch,'Annotation'),'LegendInformation'), ...
    'IconDisplayStyle','off');

uistack(hPatch,'bottom'); % send patch to background

title('Fixation-aligned alpha amplitude by RT bin')

xlim([-3 1])

% correlation between pre fix alopha amp and RT

subplot(1,3,3)
hold on

% linear regression
x = binCenters(:)/1000; % in seconds
y = binSTAVal(:);

% OLS fit
X = [ones(size(x)) x];
beta = X\y;                     % [intercept; slope]
yFit_full = X*beta;

% regression line
xFit = linspace(min(x), max(x), 200)';
Xfit = [ones(size(xFit)) xFit];
yFit = Xfit*beta;

% CI for regression line (95%)
n = numel(x);
yhat = yFit_full;
resid = y - yhat;
s2 = sum(resid.^2)/(n-2);
C = inv(X'*X);
se_fit = sqrt(diag(Xfit*C*Xfit')*s2);
tval = tinv(0.975, n-2);
yCI = [yFit - tval*se_fit, yFit + tval*se_fit];

plot(xFit, yFit, 'r-', 'LineWidth', 1.5)
fill([xFit; flipud(xFit)], [yCI(:,1); flipud(yCI(:,2))], ...
    'r', 'FaceAlpha',0.2, 'EdgeColor','none')

scatter(binCenters/1000, binSTAVal, ...
    40, ...
    'o', ...
    'MarkerFaceColor', 'k', ...
    'MarkerEdgeColor', [0 0 0 ]);

% stats
SSres = sum(resid.^2);
SStot = sum((y-mean(y)).^2);
R2 = 1 - SSres/SStot;
r  = corr(x,y,'rows','complete'); % Pearson's r

% p-value for slope
se_slope = sqrt(s2 / sum((x-mean(x)).^2));
t_slope = beta(2)/se_slope;
p = 2*tcdf(-abs(t_slope), n-2);

% annotation text (lower right)
xPos = max(x);
yPos = min(y);
txt = {sprintf('r = %.2f', r), ...
       sprintf('R^2 = %.2f', R2), ...
       sprintf('p = %.3g', p)};
text(xPos, yPos, txt, 'HorizontalAlignment','right', ...
     'VerticalAlignment','bottom','FontSize',8)

grid off
box off
set(gcf,'Color','w')

xlabel('Reaction time (s)')
ylabel('Alpha amplitude (μV)')
axis padded

title(sprintf('Correlation of RT with pre-fixation alpha amplitude\nAnalysis window: %.2f to %.2f s', ...
    fromTCol, toTCol), 'Interpreter','none')

sgtitle([cfg.sessionID], 'interpreter', 'none', 'fontsize', 14)


% save figure
if true
    fileName = [cfg.sessionID '_RTalphaCorr.png'];
    targetDir = fullfile(cfg.codeDir, 'figures', 'RTalphaCorr');
    if ~exist(targetDir, 'dir'), mkdir(targetDir); end
    saveas(gcf, fullfile(targetDir, fileName));
    disp(['Figure saved: ' fullfile(targetDir, fileName)])
end


%% Sliding window correlation analysis (overlapping , sliding windows)

winSize = 0.05; step = 0.02;
winStarts = -5:step:(5-winSize);
nWins = numel(winStarts);

rVals  = nan(1,nWins);
R2Vals = nan(1,nWins);
pVals  = nan(1,nWins);

for w = 1:nWins
    fromT = winStarts(w); toT = fromT + winSize;
    fromI = find(sta_t>=fromT, 1, 'first');
    toI   = find(sta_t<toT, 1, 'last');
    if isempty(fromI) || isempty(toI), continue; end

    % average STA in this window
    binSTAVal_win = squeeze(mean(STA_bins(fromI:toI,:),1));
    x = binCenters(:)/1000; y = binSTAVal_win(:);
    if all(isnan(y)), continue; end

    % OLS regression
    X = [ones(size(x)) x]; beta = X\y;
    yhat = X*beta; resid = y - yhat;
    SSres = sum(resid.^2); SStot = sum((y-mean(y)).^2);
    R2Vals(w) = 1 - SSres/SStot;
    rVals(w)  = corr(x,y,'rows','complete');

    % slope p-value
    n = numel(x); df = n-2; s2 = SSres/df;
    se_slope = sqrt(s2 / sum((x-mean(x)).^2));
    t_slope = beta(2)/se_slope;
    pVals(w) = 2*tcdf(-abs(t_slope), df);
end


% --- Plot results ---
figure('Name', [cfg.sessionID], 'Position', [100 100 400 400]);
clf
subplot(3,1,1)
plot(winStarts+winSize/2, rVals, 'k.-')
ylabel('r')
grid on; xlim([min(winStarts) max(winStarts)])
xlim([-0.5 0.1])
ylim padded
box off

subplot(3,1,2)
plot(winStarts+winSize/2, R2Vals, 'b.-')
ylabel('R^2')
grid on; xlim([min(winStarts) max(winStarts)])
xlim([-0.5 0.1])
ylim padded
box off

subplot(3,1,3)
x = winStarts+winSize/2;
y = pVals;

hold on
sigMask = y < 0.05;
d = diff([false sigMask false]);
startIdx = find(d==1);
endIdx   = find(d==-1)-1;

for k = 1:numel(startIdx)
    idx = startIdx(k):endIdx(k);
    fill([x(idx) fliplr(x(idx))], [y(idx) 0.05*ones(1,numel(idx))], ...
        [1 0 0], 'FaceAlpha',0.2, 'EdgeColor','none')
end

plot(x, y, 'r.-')           % normal plot
yline(0.05)


set(gca,'YScale','log')     % enforce log axis here
ylabel('p-value'); xlabel('Time around fixP on (s)')
grid on; xlim([-0.5 0.1]); ylim padded; box off

text(max(xlim)-0.01,0.05,'p = 0.05','VerticalAlignment','bottom','HorizontalAlignment','right','FontSize',8)
box off
set(gcf,'Color','w')

sgtitle([cfg.sessionID ' - Correlation of RT and Alpha power'], 'interpreter', 'none', 'fontsize', 10)

% save figure
if true
    fileName = [cfg.sessionID '_SlidingRTalphaCorr.png'];
    targetDir = fullfile(cfg.codeDir, 'figures', 'RTalphaCorr');
    if ~exist(targetDir, 'dir'), mkdir(targetDir); end
    saveas(gcf, fullfile(targetDir, fileName));
    disp(['Figure saved: ' fullfile(targetDir, fileName)])
end


%% Store the trial-aligned and full-session traces

trt.sessID  = cfg.sessionID;
trt.fs = fs;


%% save data
saveDataOpt = true;

        fileName =   [cfg.sessionID  '_TRTstruct'  '.mat'];
        baseDir = fullfile( cfg.codeDir, 'statistics', 'output');
        folderName = cfg.sessionID;  
        targetDirStats = fullfile(baseDir, folderName);

    if  saveDataOpt
        if ~exist(targetDirStats, 'dir')
            mkdir(targetDirStats);
            disp('Created session folder in statistics\output')
        end
        save(fullfile(targetDirStats, fileName), 'trt')
    end
