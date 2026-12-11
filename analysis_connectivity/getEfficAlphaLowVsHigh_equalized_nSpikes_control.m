function getEfficAlphaLowVsHigh_equalized_nSpikes_control(sessID)
% analysis code to compute the xcorr efficacy as a function of lfp amplitude segments (e.g. high vs low alpha power)
% P. Jendritza July 2025

% Match presynaptic spike counts between alpha conditions.


addpath(genpath('ext'))
addpath analysis_connectivity


rndSessNum = str2double(strjoin(regexp(sessID, '\d', 'match'), ''));
rng(rndSessNum); % for reproducibility 

% load the spike data
[cfg, clu, spkMeta, nidaq, bhv, tr] = loadSession(sessID, 'CSDflashTask_01'); 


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
    warning('lfp contains NaNs — interpolating linearly.');
    t = 1:numel(lfp);
    lfp = interp1(t(~isnan(lfp)), lfp(~isnan(lfp)), t, 'linear', 'extrap');
end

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


% Time axis
nSamples = size(lfp, 2);
timeX = (0:nSamples-1) / fs + 1/fs;  % in seconds
% 


% Estimate linear trend from the envelope
t = (1:numel(lfp_envelope))' / fs;  % time in seconds
X = [t ones(size(t))];
beta = X \ lfp_envelope(:);  % linear regression: envelope ≈ β₁·t + β₀
linTrend = X * beta;


% Construct multiplicative inverse of the trend (normalized to mean 1)
scaleVec = mean(linTrend) ./ linTrend(:);

% Apply correction
lfp_envelope_flat = lfp_envelope(:) .* scaleVec;
lfp_filt_flat = lfp_filt(:) .* scaleVec;


%%

baseDirPool = fullfile( cfg.codeDir, 'statistics', 'pooldata');

load(fullfile(baseDirPool, 'poolData_con.mat'), 'poolcon')

% get the unique IDs for each neuron
npairs = numel(poolcon.delay);
for ip = 1:npairs
poolcon.uniqueUID{ip} = [poolcon.sessID{ip} '_' num2str(poolcon.thisUID_B(ip))]; %  CHANGED TO thisUID_B, see also poolcon.sourceNeuronID
end


% select the neurons from this session with reasonable parameters
t_thresh = 1; % in ms, threshold to plot CCGs with a peak as least as long as t_Thresh
thresh_ndbl_mean_rawprob =  0.0001; % threshold for edge probability to exclude units with very low conincidence firing

conp_sel  = poolcon.delay >= t_thresh & poolcon.ndbl_mean_rawprob >= thresh_ndbl_mean_rawprob & strcmp(poolcon.sessID, sessID);


condiff.uniqueUIDs = poolcon.uniqueUID(conp_sel);
condiff.isExcitatoryCon = poolcon.isExcitatoryCon(conp_sel);
condiff.isInhibitoryCon = poolcon.isInhibitoryCon(conp_sel);

% find all the pairs for this session (source and target neuron in xcorr)
allSesNeuID_source = poolcon.sourceNeuronID(conp_sel);
allSesNeuID_target = poolcon.targetNeuronID(conp_sel);

allSes_delay = poolcon.delay(conp_sel);

nSelPairs = numel(allSesNeuID_source);
disp([num2str(nSelPairs) ' connectivity pairs selected'])


%% define high and low alpha segments

% Define desired percentiles
lowerPct_val = 30; % top and bottom percentiles to take
upperPct_val = 100-lowerPct_val;

% Compute percentiles
prcLow_env  = prctile(lfp_envelope_flat, lowerPct_val);
prcHigh_env = prctile(lfp_envelope_flat, upperPct_val);

%%%%%%%%%%% MANUAL SELECTIN FOR SPONT DATA
% Option to restrict analysis to last 10 minutes of spontaneous data
selectOnlyLast10minSpontaneousData = true;

if selectOnlyLast10minSpontaneousData
    idx_last10min = round(max(1, numel(lfp_envelope_flat) - 10*60*fs)):numel(lfp_envelope_flat);
    validTimeMask = false(size(lfp_envelope_flat));
    validTimeMask(idx_last10min) = true;
    disp('Using only last 10 min of data. Spont. control.')
else
    validTimeMask = true(size(lfp_envelope_flat));
end

isLowAlphaPow  = lfp_envelope_flat < prcLow_env  & validTimeMask;
isHighAlphaPow = lfp_envelope_flat > prcHigh_env & validTimeMask;


% Convert logical masks to start/stop times (in seconds)
d_low  = diff([0; isLowAlphaPow(:); 0]);
onsets_low  = find(d_low == 1);
offsets_low = find(d_low == -1) - 1;
validTs_from_low = (onsets_low - 1) / fs;
validTs_to_low   = (offsets_low - 1) / fs;

d_high  = diff([0; isHighAlphaPow(:); 0]);
onsets_high  = find(d_high == 1);
offsets_high = find(d_high == -1) - 1;
validTs_from_high = (onsets_high - 1) / fs;
validTs_to_high   = (offsets_high - 1) / fs;

plotOpt = false;

if plotOpt == true

    % Colors (consistent with previous convention)
    col_high = [0.90 0.35 0.30];   % coral / high α
    col_low  = [0.35 0.65 0.85];   % sky blue / low α

    % Plot LFP envelope with thresholds and intervals

fromT = numel(lfp_envelope_flat)/1000 - 10;
toT = numel(lfp_envelope_flat)/1000;


    sampleIdx = round(fromT*fs) : round(toT*fs);

    figure; clf; hold on;

    % --- LFP envelope ---
    plot(timeX(sampleIdx), lfp_envelope(sampleIdx), 'color', [0.2 0.2 0.2], 'LineWidth', 1.5)

    % --- Threshold lines ---
    yline(prcHigh_env, '--', 'Color', col_high, 'LineWidth', 1.5)
    yline(prcLow_env,  '--', 'Color', col_low,  'LineWidth', 1.5)

    % --- High alpha segments (red shading) ---
    for i = 1:length(validTs_from_high)
        t1 = validTs_from_high(i);
        t2 = validTs_to_high(i);
        if t2 < fromT || t1 > toT, continue; end
        patch([t1 t2 t2 t1], ...
              [0 0 max(lfp_envelope(sampleIdx))*1.05 max(lfp_envelope(sampleIdx))*1.05], ...
              col_high, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    end

    % --- Low alpha segments (blue shading) ---
    for i = 1:length(validTs_from_low)
        t1 = validTs_from_low(i);
        t2 = validTs_to_low(i);
        if t2 < fromT || t1 > toT, continue; end
        patch([t1 t2 t2 t1], ...
              [0 0 max(lfp_envelope(sampleIdx))*1.05 max(lfp_envelope(sampleIdx))*1.05], ...
              col_low, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    end

    % --- Bandpassed (filtered) LFP, single color ---
    h_filt = plot(timeX(sampleIdx), lfp_filt_flat(sampleIdx), ...
        'Color', [0.5 0.5 0.5], 'LineWidth', 1);

    % --- Labels & formatting ---
    xlabel('Time (s)')
    ylabel('Amplitude / Envelope (\muV)')
    title('LFP Envelope, Filtered LFP, and Alpha Segments')
    xlim([fromT toT])
    set(gca, 'TickDir', 'out', 'FontName', 'Helvetica', ...
        'FontSize', 10, 'LineWidth', 1.0)
    set(gcf, 'Color', 'w', 'Position', [300, 300, 1000, 400])

    % --- Dummy objects for legend ---
    h_env = plot(NaN, NaN, 'k', 'LineWidth', 1.2);
    h_th_high = plot(NaN, NaN, '--', 'Color', col_high, 'LineWidth', 1.5);
    h_th_low  = plot(NaN, NaN, '--', 'Color', col_low,  'LineWidth', 1.5);
    h_seg_high = patch(NaN, NaN, col_high, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    h_seg_low  = patch(NaN, NaN, col_low,  'FaceAlpha', 0.3, 'EdgeColor', 'none');

    % --- Legend ---
    legend([h_env, h_th_high, h_th_low, h_seg_high, h_seg_low, h_filt], ...
       { ...
         'Envelope', ...
         sprintf('High threshold (upper %dth percentile)', upperPct_val), ...
         sprintf('Low threshold (lower %dth percentile)', lowerPct_val), ...
         'High α segment', ...
         'Low α segment', ...
         'Filtered LFP' ...
       }, ...
       'Location', 'northwest');

end


%% Compute condition-specific CCGs and firing rates


% parameters for CCG
binWidth = 0.001; % in seconds, bin width for cross-correlation / spike triggered average
upFactor = 0.001/binWidth; % upsampling factor to achieve binwidth
offset_ms = 100; % CCG lag limit on each side, in ms.
offset = offset_ms*upFactor; % window to left and right from the spike times (in samples)
lagsSTA = -offset:offset; % vector of time lags, relative to spike times in sample
lagsSTA_ms = lagsSTA/upFactor;

window_s = offset_ms/1000; % in seconds
mode = 'keep'; % dont overwrite with NaNs during STA analysis


% parameters for shift predictor
window_type = 'triangular';
padding_type = 'antisymmetric';
W_ms = 5; % Triangular predictor window parameter, in ms. See https://elifesciences.org/articles/79322.

W = (W_ms * upFactor);
if mod(W,2)==0, W = W + 1; end   % ensure odd length

% parameters for median predictor
padding_type_med = 'antisymmetric';
W_ms_med = 10; %
W_med = (W_ms_med * upFactor) + 1; % scaled to sampling rate

% Simple progress and ETA display for loop
nTotal = numel(allSesNeuID_source);
tStart = tic;

validTs_from_low_orig  = validTs_from_low;
validTs_to_low_orig    = validTs_to_low;
validTs_from_high_orig = validTs_from_high;
validTs_to_high_orig   = validTs_to_high;


for iup = 1:numel(allSesNeuID_source) % unit pair index for loop

% Reset to the original alpha windows for each connection
validTs_from_low  = validTs_from_low_orig;
validTs_to_low    = validTs_to_low_orig;
validTs_from_high = validTs_from_high_orig;
validTs_to_high   = validTs_to_high_orig;

 thisUID_source = allSesNeuID_source(iup); % unit ID
 thisUID_target = allSesNeuID_target(iup); % unit ID
 
thisUInd_source = find(clu.cluster_id==thisUID_source); % unit index
thisUInd_target= find(clu.cluster_id==thisUID_target);  % unit index

 spkT_source = clu.spkTU{thisUInd_source};
 spkT_target = clu.spkTU{thisUInd_target};


% Count source/target spikes in LOW and HIGH alpha intervals using calcNvalid and get firing rate
[nSpks_source_low,  fr_source_low]  = calc_N_FR_valid_fast(spkT_source, validTs_from_low,  validTs_to_low);
[nSpks_source_high, fr_source_high] = calc_N_FR_valid_fast(spkT_source, validTs_from_high, validTs_to_high);
[nSpks_target_low,  fr_target_low]  = calc_N_FR_valid_fast(spkT_target, validTs_from_low,  validTs_to_low);
[nSpks_target_high, fr_target_high] = calc_N_FR_valid_fast(spkT_target, validTs_from_high, validTs_to_high);


% Equalize presynaptic spike counts by shrinking valid windows (source only).
% Equalize presynaptic spike counts by trimming valid windows (source only, strict, tail-trim).
delta = 1e-4;                               % 0.1 ms safety margin to exclude t_last robustly

% Current counts
nLow  = nSpks_source_low;
nHigh = nSpks_source_high;
needToRemove = abs(nLow - nHigh);

if needToRemove > 0
    % Pick which condition to trim
    if nLow > nHigh
        fromList = validTs_from_low;
        toList   = validTs_to_low;
    else
        fromList = validTs_from_high;
        toList   = validTs_to_high;
    end

    % Map spikes to intervals once (start/end indices into spkT_source for each interval)
    K = numel(fromList);
    startIdx = zeros(K,1);
    endIdx   = zeros(K,1);
    for k = 1:K
        s = find(spkT_source >= fromList(k) & spkT_source < toList(k), 1, 'first');
        e = find(spkT_source >= fromList(k) & spkT_source < toList(k), 1, 'last');
        if isempty(s); s = 0; e = 0; end
        startIdx(k) = s;
        endIdx(k)   = e;
    end

    rng(iup + rndSessNum);                  % reproducible per pair
    for r = 1:needToRemove
        validK = find(endIdx > 0);          % intervals that still contain ≥1 source spike
        if isempty(validK); break; end      % nothing left to trim (rare)
        k = validK(randi(numel(validK)));   % uniform across intervals

        j = endIdx(k);                      % last spike index in this interval
        t_last = spkT_source(j);
        newTo  = t_last - delta;            % trim right edge just before the spike

        % Apply trim; keep interval structure even if empty
        toList(k) = newTo;
        if toList(k) <= fromList(k)
            % interval now empty or negative: clamp to zero-length and mark empty
            toList(k)   = fromList(k);
            startIdx(k) = 0;
            endIdx(k)   = 0;
        else
            % one spike removed from the tail
            endIdx(k) = endIdx(k) - 1;
            if endIdx(k) < startIdx(k); startIdx(k)=0; endIdx(k)=0; end
        end
    end

    % Write back trimmed windows to the chosen condition (keep intervals; no deletion)
    if nLow > nHigh
        validTs_from_low = fromList;
        validTs_to_low   = toList;
    else
        validTs_from_high = fromList;
        validTs_to_high   = toList;
    end
end


% Recompute FR and counts for BOTH neurons using the (possibly) trimmed windows
[nSpks_source_low,  fr_source_low]  = calc_N_FR_valid_fast(spkT_source, validTs_from_low,  validTs_to_low);
[nSpks_source_high, fr_source_high] = calc_N_FR_valid_fast(spkT_source, validTs_from_high, validTs_to_high);
[nSpks_target_low,  fr_target_low]  = calc_N_FR_valid_fast(spkT_target, validTs_from_low,  validTs_to_low);
[nSpks_target_high, fr_target_high] = calc_N_FR_valid_fast(spkT_target, validTs_from_high, validTs_to_high);


if ~(nSpks_source_low == nSpks_source_high) 
    error('Source number of spikes are not equalized accross conditions!')
end


[xcorrOut_low, lags] = getRelSTA_subSel(spkT_source, spkT_target, validTs_from_low, validTs_to_low, window_s, binWidth, mode);
[xcorrOut_high, ~] = getRelSTA_subSel(spkT_source, spkT_target, validTs_from_high, validTs_to_high, window_s, binWidth, mode);
[xcorrOut_all, ~] = getRelSTA_subSel(spkT_source, spkT_target, [0], [inf], window_s, binWidth, mode);

xcorr_shiftPred_low = compute_predictor_CCHconv(xcorrOut_low, W, window_type, padding_type);
xcorr_shiftPred_high = compute_predictor_CCHconv(xcorrOut_high, W, window_type, padding_type);
xcorr_shiftPred_all = compute_predictor_CCHconv(xcorrOut_all, W, window_type, padding_type);

xcorr_mediPred_low = compute_predictor_CCHmed(xcorrOut_low, W_med, padding_type_med);
xcorr_mediPred_high = compute_predictor_CCHmed(xcorrOut_high, W_med, padding_type_med);
xcorr_mediPred_all = compute_predictor_CCHmed(xcorrOut_all, W_med, padding_type_med);

thisPk_ms = allSes_delay(iup); % ccg peak time from the original analysis
pkLim_x1 = thisPk_ms-1; % left limit 
pkLim_x2 = thisPk_ms+1; % right limut


% get the actual values in the interesting range

pkLim_x1_ind = find(lagsSTA_ms>=pkLim_x1, 1, 'first');
pkLim_x2_ind = find(lagsSTA_ms<=pkLim_x2, 1, 'last');

pkLim_x1_binTms = lagsSTA_ms(pkLim_x1_ind);
pkLim_x2_binTms = lagsSTA_ms(pkLim_x2_ind);

xcorrOut_low_shiftPred_c = xcorrOut_low-xcorr_shiftPred_low; % shift predictor corrected
xcorrOut_high_shiftPred_c = xcorrOut_high-xcorr_shiftPred_high; % shift predictor corrected

xcorrOut_low_mediPred_c = xcorrOut_low-xcorr_mediPred_low; % median corrected
xcorrOut_high_mediPred_c = xcorrOut_high-xcorr_mediPred_high; % median corrected

diff_shiftPred = xcorrOut_high_shiftPred_c - xcorrOut_low_shiftPred_c;
peakDiff_shiftPred = mean(diff_shiftPred(pkLim_x1_ind:pkLim_x2_ind));

diff_mediPred = xcorrOut_high_mediPred_c - xcorrOut_low_mediPred_c;
peakDiff_mediPred = mean(diff_mediPred(pkLim_x1_ind:pkLim_x2_ind));

% mean peaks 
condiff.peakXcorr_low_shiftPred_c(iup) = mean(xcorrOut_low_shiftPred_c(pkLim_x1_ind:pkLim_x2_ind));
condiff.peakXcorr_high_shiftPred_c(iup) = mean(xcorrOut_high_shiftPred_c(pkLim_x1_ind:pkLim_x2_ind));
condiff.peakXcorr_low_mediPred_c(iup) = mean(xcorrOut_low_mediPred_c(pkLim_x1_ind:pkLim_x2_ind));
condiff.peakXcorr_high_mediPred_c(iup) = mean(xcorrOut_high_mediPred_c(pkLim_x1_ind:pkLim_x2_ind));

% max peaks 
condiff.maxpeakXcorr_low_shiftPred_c(iup) = max(xcorrOut_low_shiftPred_c(pkLim_x1_ind:pkLim_x2_ind));
condiff.maxpeakXcorr_high_shiftPred_c(iup) = max(xcorrOut_high_shiftPred_c(pkLim_x1_ind:pkLim_x2_ind));
condiff.maxpeakXcorr_low_mediPred_c(iup) = max(xcorrOut_low_mediPred_c(pkLim_x1_ind:pkLim_x2_ind));
condiff.maxpeakXcorr_high_mediPred_c(iup) = max(xcorrOut_high_mediPred_c(pkLim_x1_ind:pkLim_x2_ind));


condiff.peakDiff_shiftPred(iup) = peakDiff_shiftPred;
condiff.peakDiff_mediPred(iup) = peakDiff_mediPred;


condiff.pkLim_x1(iup) = pkLim_x1;
condiff.pkLim_x2(iup) = pkLim_x2;

condiff.pkLim_x1_binTms(iup) = pkLim_x1_binTms;
condiff.pkLim_x2_binTms(iup) = pkLim_x2_binTms;

condiff.thisUID_source(iup) = thisUID_source;
condiff.thisUID_target(iup) = thisUID_target;
condiff.thisPk_ms(iup)   = thisPk_ms;
condiff.nSpks_source_low(iup)  = nSpks_source_low;
condiff.nSpks_source_high(iup) = nSpks_source_high;
condiff.nSpks_target_low(iup)  = nSpks_target_low;
condiff.nSpks_target_high(iup) = nSpks_target_high;

condiff.fr_source_low(iup)  = fr_source_low;
condiff.fr_source_high(iup) = fr_source_high;
condiff.fr_target_low(iup)  = fr_target_low;
condiff.fr_target_high(iup) = fr_target_high;


if plotOpt == true
% Plot 8-panel summary of xcorrs for all, low, and high alpha
col_high = [0.90 0.35 0.30];
col_low  = [0.35 0.65 0.85];
xLim_ms  = [-20 20];  % general x-axis limit

figure(300); clf
set(gcf,'Color','w','Position',[100 200 1600 650])

% ================= LEFT BLOCK (ALL spikes) =================

% 1/8
subplot(2,4,1); hold on
plot(lagsSTA_ms, xcorrOut_all, 'Color',[0 0 0 0.6],'LineWidth',2)
plot(lagsSTA_ms, xcorr_shiftPred_all,'k--')
xline(0,'k-')
legend({'Raw','Shift-predicted'},'Location','northeast'); legend boxoff
title('ALL – raw'); ylabel('counts')
xlim(xLim_ms)
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% 2/8
subplot(2,4,2); hold on
plot(lagsSTA_ms, xcorrOut_all-xcorr_shiftPred_all,'Color',[0 0 0 0.6],'LineWidth',2)
xline(0,'k-')
yy = ylim;
p=patch([pkLim_x1 pkLim_x2 pkLim_x2 pkLim_x1],[yy(1) yy(1) yy(2) yy(2)],...
    [0 0 0],'FaceAlpha',0.15,'EdgeColor','none');
uistack(p,'bottom')
legend({'Shift-corrected'},'Location','northeast'); legend boxoff
title('ALL – shift-corr')
xlim(xLim_ms)
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% 3/8
subplot(2,4,3); hold on
plot(lagsSTA_ms, xcorrOut_all, 'Color',[0 0 0 0.6],'LineWidth',2)
plot(lagsSTA_ms, xcorr_mediPred_all,'k--')
xline(0,'k-')
legend({'Raw','Median-pred'},'Location','northeast'); legend boxoff
title('ALL – raw'); ylabel('counts')
xlim(xLim_ms)
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% 4/8
subplot(2,4,4); hold on
plot(lagsSTA_ms, xcorrOut_all-xcorr_mediPred_all,'Color',[0 0 0 0.6],'LineWidth',2)
xline(0,'k-')
yy = ylim;
p=patch([pkLim_x1 pkLim_x2 pkLim_x2 pkLim_x1],[yy(1) yy(1) yy(2) yy(2)],...
    [0 0 0],'FaceAlpha',0.15,'EdgeColor','none');
uistack(p,'bottom')
legend({'Median-corrected'},'Location','northeast'); legend boxoff
title('ALL – median-corr')
xlim(xLim_ms)
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% ================= RIGHT BLOCK (LOW vs HIGH) =================

% 5/8
subplot(2,4,5); hold on
plot(lagsSTA_ms, xcorrOut_high,'Color',[col_high 0.6],'LineWidth',2)
plot(lagsSTA_ms, xcorr_shiftPred_high,'Color',col_high,'LineStyle','--')
plot(lagsSTA_ms, xcorrOut_low,'Color',[col_low 0.6],'LineWidth',2)
plot(lagsSTA_ms, xcorr_shiftPred_low,'Color',col_low,'LineStyle','--')
xline(0,'k-')
legend({'High raw','High shift','Low raw','Low shift'},'Location','northeast'); legend boxoff
ylabel('counts')
title('LOW vs HIGH – raw+shift')
xlim(xLim_ms)
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% 6/8
subplot(2,4,6); hold on
plot(lagsSTA_ms, xcorrOut_high-xcorr_shiftPred_high,'Color',[col_high 0.6],'LineWidth',2)
plot(lagsSTA_ms, xcorrOut_low-xcorr_shiftPred_low,'Color',[col_low 0.6],'LineWidth',2)
xline(0,'k-')
yy = ylim;
p=patch([pkLim_x1 pkLim_x2 pkLim_x2 pkLim_x1],[yy(1) yy(1) yy(2) yy(2)],...
    [0 0 0],'FaceAlpha',0.15,'EdgeColor','none');
uistack(p,'bottom')
legend({'High corr','Low corr'},'Location','northeast'); legend boxoff
title('LOW vs HIGH – shift-corr')
xlim(xLim_ms)
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% 7/8
subplot(2,4,7); hold on
plot(lagsSTA_ms, xcorrOut_high,'Color',[col_high 0.6],'LineWidth',2)
plot(lagsSTA_ms, xcorr_mediPred_high,'Color',col_high,'LineStyle','--')
plot(lagsSTA_ms, xcorrOut_low,'Color',[col_low 0.6],'LineWidth',2)
plot(lagsSTA_ms, xcorr_mediPred_low,'Color',col_low,'LineStyle','--')
xline(0,'k-')
legend({'High raw','High median','Low raw','Low median'},'Location','northeast'); legend boxoff
ylabel('counts'); xlabel('lag (ms)')
title('LOW vs HIGH – raw+median')
xlim(xLim_ms)
yy = ylim;
p=patch([pkLim_x1 pkLim_x2 pkLim_x2 pkLim_x1],[yy(1) yy(1) yy(2) yy(2)],...
    [0 0 0],'FaceAlpha',0.15,'EdgeColor','none');
uistack(p,'bottom')
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% 8/8
subplot(2,4,8); hold on
plot(lagsSTA_ms, xcorrOut_high-xcorr_mediPred_high,'Color',[col_high 0.6],'LineWidth',2)
plot(lagsSTA_ms, xcorrOut_low-xcorr_mediPred_low,'Color',[col_low 0.6],'LineWidth',2)
xline(0,'k-')
legend({'High corr','Low corr'},'Location','northeast'); legend boxoff
xlabel('lag (ms)')
title('LOW vs HIGH – median-corr')
xlim(xLim_ms)
yy = ylim;
p=patch([pkLim_x1 pkLim_x2 pkLim_x2 pkLim_x1],[yy(1) yy(1) yy(2) yy(2)],...
    [0 0 0],'FaceAlpha',0.15,'EdgeColor','none');
uistack(p,'bottom')
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

drawnow
pause

end


 % --- Progress and time estimate ---
    if mod(iup, 1) == 0 || iup == nTotal  % update every 10 iterations
        elapsed = toc(tStart);
        progress = iup / nTotal;
        estTotal = elapsed / progress;
        estRemain = estTotal - elapsed;
        fprintf('Progress: %d/%d (%.1f%%) | Elapsed: %.1f min | Remaining: %.1f min\n', ...
            iup, nTotal, 100*progress, elapsed/60, estRemain/60);
    end


end

 
%% Compute firing rates for single and multiunits

cluSel_allMUA = clu.ch < cfg.topChanM & clu.ch > cfg.botChanM;
allIDs = clu.cluster_id(cluSel_allMUA)';
nAll   = numel(allIDs);

tStart = tic;
for k = 1:nAll
    uid = allIDs(k);
    uix = find(clu.cluster_id == uid);
    spkT = clu.spkTU{uix};

    condiff.muaAll_thisCluID(k) = uid;

    [nL, frL] = calc_N_FR_valid_fast(spkT, validTs_from_low,  validTs_to_low);
    condiff.nSpks_muaAll_low(k) = nL;
    condiff.fr_muaAll_low(k)    = frL;

    [nH, frH] = calc_N_FR_valid_fast(spkT, validTs_from_high, validTs_to_high);
    condiff.nSpks_muaAll_high(k) = nH;
    condiff.fr_muaAll_high(k)    = frH;

    if mod(k,5)==0 || k==nAll
        elapsed   = toc(tStart);
        prog      = k / nAll;
        estTotal  = elapsed / prog;
        remain    = estTotal - elapsed;
        fprintf('MUA %d/%d (%.1f%%) | elapsed %.1f s | remain %.1f s\n', ...
                k, nAll, 100*prog, elapsed, remain);
    end
end

% --- Derive SUA subset from same precomputed arrays ----------------------
isSUA = clu.n_spikes > 1000 & clu.pctRefr < 2 & clu.ch < cfg.topChanM & clu.ch > cfg.botChanM & ~clu.isDoublCountedUnit;
suaIDs = clu.cluster_id(isSUA)';

[~, ia, ~] = intersect(condiff.muaAll_thisCluID, suaIDs, 'stable');

condiff.suaAll_thisCluID  = condiff.muaAll_thisCluID(ia);
condiff.nSpks_suaAll_low  = condiff.nSpks_muaAll_low(ia);
condiff.nSpks_suaAll_high = condiff.nSpks_muaAll_high(ia);
condiff.fr_suaAll_low     = condiff.fr_muaAll_low(ia);
condiff.fr_suaAll_high    = condiff.fr_muaAll_high(ia);


%% copy relevant info

condiff.sessID        = sessID;
condiff.fs_lfp            = fs;                   % LFP sampling rate
condiff.rndSessNum   = rndSessNum;           % useful for sorting chronologically
condiff.f0_alpha            = f0;                   % center freq of bandpass
condiff.bw_alpha            = bw;                   % bandwidth
condiff.alphaBand     = [f0-bw, f0+bw];       % explicit alpha band range

condiff.lowerPct_val  = lowerPct_val;
condiff.upperPct_val  = upperPct_val;
condiff.prcLow_env    = prcLow_env;
condiff.prcHigh_env   = prcHigh_env;

condiff.nHighSegments = numel(validTs_from_high);
condiff.nLowSegments  = numel(validTs_from_low);

condiff.STAbinWidth      = binWidth;
condiff.STAoffset_msSTA     = offset_ms;
condiff.lagsSTA_ms    = lagsSTA_ms;       % store full vector
condiff.STAwindow_s      = window_s;
condiff.STAmode          = mode;

% --- Shift predictor parameters
condiff.shiftPred_window_ms      = W_ms;
condiff.shiftPred_window_type    = window_type;
condiff.shiftPred_padding_type   = padding_type;

% --- Median predictor parameters
condiff.medianPred_window_ms     = W_ms_med;
condiff.medianPred_padding_type  = padding_type_med;


condiff.nPairs        = nSelPairs;

condiff.cfg = cfg;


% save data
saveDataOpt = true;

condiff.selectOnlyLast10minSpontaneousData = selectOnlyLast10minSpontaneousData;

if selectOnlyLast10minSpontaneousData
    fileName = [cfg.sessionID '_CONDIFF_EQ_SPONT10MIN_struct.mat'];
else
    fileName = [cfg.sessionID '_CONDIFF_EQ_struct.mat'];
end

baseDir = fullfile(cfg.codeDir,'statistics','output');
folderName = cfg.sessionID;
targetDirStats = fullfile(baseDir,folderName);

    if  saveDataOpt
        % Check if the folder exists
        if ~exist(targetDirStats, 'dir')
            % If the folder does not exist, create it
            mkdir(targetDirStats);
            disp('Created session folder in statistics\output')
        end
        save(fullfile(targetDirStats, fileName), 'condiff')
    end
