% code to generate the CCG examples for  (e.g. high vs low alpha power CCG)
% P. Jendritza July 2025


sessID = 'Candlelight_240523_imec0';

% code based on getEfficAlphaLowVsHigh.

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


%% plot phase data


figure; clf; hold on;
subplot(2,1,1)
fromT = 300 * 1000;
toT = 310*1000;

% Plot envelope in black
plot(timeX(fromT:toT), lfp_envelope(fromT:toT), 'color', [0 0 0 0.5] , 'LineWidth', 1.5);

% Plot bandpassed signal with color-coded phase
h = cline(timeX(fromT:toT), lfp_filt(fromT:toT), lfp_phase(fromT:toT));
set(h, 'LineWidth', 2);

map = colorcet( 'C2' ); colormap( circshift( map, [ 28, 0 ] ) )

cb = colorbar;
cb.Label.String = 'Phase (rad)';
cb.Ticks = [-pi, -pi/2, 0, pi/2, pi];
cb.TickLabels = {'-\pi', '-\pi/2', '0', '\pi/2', '\pi'};

xlabel('Time (s)');
ylabel('Amplitude / Envelope (µV)');

set(gcf, 'Color','w','Position',[200, 200, 1000, 400]);
set(gca, 'TickDir', 'out')


subplot(2,1,2)

% Plot raw lfp in black
plot(timeX(fromT:toT), lfp(fromT:toT), 'color', [0 0 0 0.5] , 'LineWidth', 1.5);
hold on
% Plot bandpassed signal with color-coded phase
h = cline(timeX(fromT:toT), lfp_filt(fromT:toT), lfp_phase(fromT:toT));

cb2 = colorbar;

cb2.Visible = false;


%% plot running mean
winSec = 100 * 60;                         % 5 minutes in seconds
winSamples = round(winSec * fs);        % convert to samples

lfp_env_smooth = movmean(lfp_envelope, winSamples);

figure; hold on
plot(timeX(1:5:end), lfp_envelope(1:5:end), 'Color', [0.6 0.6 0.6]);   % raw envelope (faint)
plot(timeX(1:5:end), lfp_env_smooth(1:5:end), 'r', 'LineWidth', 2);    % smoothed envelope
xlabel('Time (s)')
ylabel('Envelope (uV)')
legend('Raw envelope', '5-min running mean')

% Downsample envelope and time axis (e.g., 1 Hz)
ds_factor = round(fs);  % 1 value per second

% Fit linear model
X_ds = downsample(timeX, ds_factor);
Y_ds = downsample(lfp_envelope, ds_factor);
mdl = fitlm(X_ds, Y_ds);

mdl_robust = fitlm(X_ds, Y_ds, 'RobustOpts', 'on');
disp(mdl_robust.Coefficients)

% 
% 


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
selectOnlyLast10minSpontaneousData = false; % set to false for main figure in paper

if selectOnlyLast10minSpontaneousData
    idx_last10min = round(max(1, numel(lfp_envelope_flat) - 10*60*fs)):numel(lfp_envelope_flat);
    validTimeMask = false(size(lfp_envelope_flat));
    validTimeMask(idx_last10min) = true;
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

plotOpt = true;

if plotOpt == true

    % Colors (consistent with previous convention)
    col_high = [0.90 0.35 0.30];   % coral / high α
    col_low  = [0.35 0.65 0.85];   % sky blue / low α

    % Plot LFP envelope with thresholds and intervals
    fromT = 8014;  % seconds
    toT   = 8024;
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


for iup = 457 %1:numel(allSesNeuID_source) % unit pair index for loop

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
% CCG for all spikes (1ms binning)
% Plot 8-panel summary of xcorrs for all, low, and high alpha
col_high = [0.90 0.35 0.30];
col_low  = [0.35 0.65 0.85];

lineAlpha = 0.65;

xLim_ms  = [-20 20];  % general x-axis limit

figure(300); clf
set(gcf,'Color','w','Position',[100 200 1600 650])


% 1/8
subplot(2,4,1); hold on
plot(lagsSTA_ms, xcorrOut_all, 'Color',[0 0 0 lineAlpha],'LineWidth',2)
plot(lagsSTA_ms, xcorr_shiftPred_all,'k--')
xline(0,'k-')
lgd = legend({'Raw CCG','Shift-predictor'},'Location','northwest');
lgd.ItemTokenSize = [16 8];legend boxoff
title('Raw CCG'); 
ylabel('Efficacy'); xlabel('Lag (ms)')
xlim(xLim_ms)
ylim padded
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% 2/8
subplot(2,4,2); hold on
plot(lagsSTA_ms, xcorrOut_all-xcorr_shiftPred_all,'Color',[0 0 0 0.6],'LineWidth',2)
xline(0,'k-')
yy = ylim;
p=patch([pkLim_x1 pkLim_x2 pkLim_x2 pkLim_x1],[yy(1) yy(1) yy(2) yy(2)],...
    [0 0 0],'FaceAlpha',0.15,'EdgeColor','none');
uistack(p,'bottom')
lgd = legend({'Analysis window', 'Corrected CCG'},'Location','northwest'); 
lgd.ItemTokenSize = [16 8]; legend boxoff
title('Shift corrected')
ylabel('Efficacy'); xlabel('Lag (ms)')
xlim(xLim_ms)
ylim tight
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% 3/8
subplot(2,4,3); hold on
plot(lagsSTA_ms, xcorrOut_all, 'Color',[0 0 0 lineAlpha],'LineWidth',2)
plot(lagsSTA_ms, xcorr_mediPred_all,'k--')
xline(0,'k-')
lgd = legend({'Raw','Median-pred'},'Location','northwest'); 
lgd.ItemTokenSize = [16 8];
legend boxoff
title('Raw CCG'); ylabel('Efficacy'); xlabel('Lag (ms)')
xlim(xLim_ms)
ylim padded
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% 4/8
subplot(2,4,4); hold on
plot(lagsSTA_ms, xcorrOut_all-xcorr_mediPred_all,'Color',[0 0 0 lineAlpha],'LineWidth',2)
xline(0,'k-')
yy = ylim;
p=patch([pkLim_x1 pkLim_x2 pkLim_x2 pkLim_x1],[yy(1) yy(1) yy(2) yy(2)],...
    [0 0 0],'FaceAlpha',0.15,'EdgeColor','none');
uistack(p,'bottom')
lgd = legend({'Analysis window', 'Median-corrected'},'Location','northwest'); 
lgd.ItemTokenSize = [16 8];
legend boxoff
title('Median corrected')
ylabel('Efficacy'); xlabel('Lag (ms)')
xlim(xLim_ms)
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')
ylim tight

% ================= RIGHT BLOCK (LOW vs HIGH) =================

% 5/8
subplot(2,4,5); hold on
h1 = plot(lagsSTA_ms, xcorrOut_high,'Color',[col_high lineAlpha],'LineWidth',2);
h2 = plot(lagsSTA_ms, xcorr_shiftPred_high,'Color',col_high,'LineStyle','--');
h3 = plot(lagsSTA_ms, xcorrOut_low,'Color',[col_low lineAlpha],'LineWidth',2);
h4 = plot(lagsSTA_ms, xcorr_shiftPred_low,'Color',col_low,'LineStyle','--');
h2.Annotation.LegendInformation.IconDisplayStyle = 'off';
h4.Annotation.LegendInformation.IconDisplayStyle = 'off';
xline(0,'k-')
lgd =legend({'High alpha','Low alpha'},'Location','northwest'); 
lgd.ItemTokenSize = [16 8];
legend boxoff
ylabel('Efficacy'); xlabel('Lag (ms)')
title('Raw CCG')
ylim padded
xlim(xLim_ms)
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% 6/8
subplot(2,4,6); hold on

h1 = plot(lagsSTA_ms, xcorrOut_high-xcorr_shiftPred_high,'Color',[col_high lineAlpha],'LineWidth',2);
h2 = plot(lagsSTA_ms, xcorrOut_low-xcorr_shiftPred_low,'Color',[col_low lineAlpha],'LineWidth',2);
xline(0,'k-')
yy = ylim;
p = patch([pkLim_x1 pkLim_x2 pkLim_x2 pkLim_x1], ...
          [yy(1) yy(1) yy(2) yy(2)], ...
          [0 0 0],'FaceAlpha',0.15,'EdgeColor','none');
p.Annotation.LegendInformation.IconDisplayStyle = 'off';
uistack(p,'bottom')
lgd = legend([h1 h2],{'High alpha','Low alpha'},'Location','northwest');
lgd.ItemTokenSize = [16 8];
legend boxoff
title('Shift corrected')
ylabel('Efficacy'); xlabel('Lag (ms)')
xlim(xLim_ms)
ylim tight
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% 7/8
subplot(2,4,7); hold on

% Plot CCGs and only show raw traces in legend
h1 = plot(lagsSTA_ms, xcorrOut_high,'Color',[col_high lineAlpha],'LineWidth',2);
h2 = plot(lagsSTA_ms, xcorr_mediPred_high,'Color',col_high,'LineStyle','--');
h3 = plot(lagsSTA_ms, xcorrOut_low,'Color',[col_low lineAlpha],'LineWidth',2);
h4 = plot(lagsSTA_ms, xcorr_mediPred_low,'Color',col_low,'LineStyle','--');

xline(0,'k-')

lgd = legend([h1 h3],{'High alpha','Low alpha'},'Location','northwest');
lgd.ItemTokenSize = [16 8];
legend boxoff

ylabel('Efficacy'); xlabel('Lag (ms)')
title('Raw CCG')
xlim(xLim_ms)
yy = ylim;


set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% 8/8
subplot(2,4,8); hold on
h1 = plot(lagsSTA_ms, xcorrOut_high-xcorr_mediPred_high,'Color',[col_high lineAlpha],'LineWidth',2);
h2 = plot(lagsSTA_ms, xcorrOut_low-xcorr_mediPred_low,'Color',[col_low lineAlpha],'LineWidth',2);
xline(0,'k-')
yy = ylim;
p = patch([pkLim_x1 pkLim_x2 pkLim_x2 pkLim_x1], ...
          [yy(1) yy(1) yy(2) yy(2)], ...
          [0 0 0],'FaceAlpha',0.15,'EdgeColor','none');
p.Annotation.LegendInformation.IconDisplayStyle = 'off';
uistack(p,'bottom')
lgd = legend([h1 h2],{'High alpha','Low alpha'},'Location','northwest');
lgd.ItemTokenSize = [16 8];
legend boxoff
xlabel('Lag (ms)')
title('Median corrected')
ylabel('Efficacy')
xlim(xLim_ms)
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

drawnow

sgtitle(sprintf('%s | pair %d/%d', sessID, iup, nSelPairs), ...
    'FontWeight','bold','FontSize',12, 'Interpreter', 'none')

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

if thisPk_ms>2 & thisPk_ms<4


% pause

end

end

%%

figName = sprintf('CCG_%s_pair%04d.pdf', sessID, iup);
figPath = 'figures';  % Figure PDF output directory.
exportgraphics(gcf, fullfile(figPath, figName), 'ContentType','vector')

%%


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

        fileName =   [cfg.sessionID  '_CONDIFFstruct'  '.mat'];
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
        save(fullfile(targetDirStats, fileName), 'condiff')
    end
