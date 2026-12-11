function getEfficAlphaPhaseCorr(sessID)
% analysis code to compute the xcorr efficacy as a function of lfp alpha phase
% P. Jendritza July 2025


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


%% Define alpha phase bins and apply the amplitude threshold

% Segment instantaneous phase into K bins with amplitude gating; no min-duration filtering.
nPhaseBins = 12;                                % number of bins
phaseBins = linspace(-pi, pi, nPhaseBins+1);   % edges from -π to π
phaseBinCenters = (phaseBins(1:end-1) + phaseBins(2:end)) / 2;

% Apply the amplitude threshold to the detrended alpha envelope.
amp_thr_pct = 70; % Retain samples at or above the 70th percentile.
amp_thr     = prctile(lfp_envelope_flat, amp_thr_pct);
ampMask     = lfp_envelope_flat(:) >= amp_thr; % column vector mask

validTs_from = [];
validTs_to   = [];


for ipb = 1:nPhaseBins
    inBin = (lfp_phase(:) >= phaseBins(ipb)) & (lfp_phase(:) < phaseBins(ipb+1)) & ampMask;

    % Find contiguous runs
    d   = diff([false; inBin; false]);
    on  = find(d == 1);
    off = find(d == -1) - 1;

    % Convert to [from, to) times in seconds
    validTs_from{ipb} = (on  - 1) / fs;
    validTs_to{ipb}   = (off    ) / fs;
end


%% Plot LFP with phase-colored line and phase-bin patches

fromT = 5000;                            % seconds
toT   = 5010;
sampleIdx = max(1, round(fromT*fs)) : min(numel(lfp_envelope), round(toT*fs));

figure; clf; hold on;

% --- draw phase-bin patches using the same colormap as the phase line ---
% use the same cyclic colormap as before
cmap = circshift(colorcet('C2'), [28, 0]);    % cyclic HSV-like
nC   = size(cmap,1);

% helper to map a phase value (rad) to a colormap row index
phase2idx = @(ph) max(1, min(nC, 1 + round( ((ph + pi) / (2*pi)) * (nC-1) )));

% y-span for patches
ymax = max(lfp_envelope(sampleIdx)) * 1.05;

for ipb = 1:nPhaseBins
    % choose patch color from bin-center phase
    ph_center = (phaseBins(ipb) + phaseBins(ipb+1)) / 2;
    col_ib = cmap(phase2idx(ph_center), :);

    % draw all segments for this bin that overlap the visible window
    for ii = 1:numel(validTs_from{ipb})
        t1 = validTs_from{ipb}(ii);
        t2 = validTs_to{ipb}(ii);

        % skip segments outside the plotting window
        if t2 < fromT || t1 > toT, continue; end

        % clip to window bounds
        tt1 = max(t1, fromT);
        tt2 = min(t2, toT);

        patch([tt1 tt2 tt2 tt1], [0 0 ymax ymax], col_ib, ...
              'FaceAlpha', 0.18, 'EdgeColor', 'none');
    end
end

% --- phase-colored bandpassed LFP (same colormap) ---
h = cline(timeX(sampleIdx), lfp_filt_flat(sampleIdx), lfp_phase(sampleIdx));
set(h, 'LineWidth', 2)
colormap(cmap)

% colorbar (phase labels)
cb = colorbar; cb.Label.String = 'Phase (rad)';
cb.Ticks = [-pi, -pi/2, 0, pi/2, pi];
cb.TickLabels = {'-\pi', '-\pi/2', '0', '\pi/2', '\pi'};

% axes/labels
xlabel('Time (s)')
ylabel('Amplitude / Envelope (\muV)')
title(sprintf('Phase-binned segments (K=%d) with phase-colored LFP', nPhaseBins))
set(gca, 'TickDir','out')
set(gcf, 'Color','w', 'Position', [300, 300, 1000, 400])
xlim([fromT toT])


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

nSpks_source = [];
fr_source = [];
nSpks_target = [];
fr_target = [];
condiff.peakXcorr_mediPred_c = [];

tStart_pairs = tic;
nPairs = numel(allSesNeuID_source);

for iup = 1:numel(allSesNeuID_source) % unit pair index for loop

    % ---- progress display ----
    if mod(iup,1)==0 || iup==nPairs
        elapsed = toc(tStart_pairs);
        p = iup / nPairs;
        remain = elapsed/p - elapsed;
        fprintf('Processing pair %d/%d (%.1f%%) | elapsed %.1f s | remaining %.1f s\n', ...
                iup, nPairs, 100*p, elapsed, remain);
    end


 thisUID_source = allSesNeuID_source(iup); % unit ID
 thisUID_target = allSesNeuID_target(iup); % unit ID
 
thisUInd_source = find(clu.cluster_id==thisUID_source); % unit index
thisUInd_target= find(clu.cluster_id==thisUID_target);  % unit index

 spkT_source = clu.spkTU{thisUInd_source};
 spkT_target = clu.spkTU{thisUInd_target};


% ccg peak time from the original analysis for data selection
thisPk_ms = allSes_delay(iup); 
pkLim_x1 = thisPk_ms-1; % left limit 
pkLim_x2 = thisPk_ms+1; % right limut

% get the actual values in the interesting range
pkLim_x1_ind = find(lagsSTA_ms>=pkLim_x1, 1, 'first');
pkLim_x2_ind = find(lagsSTA_ms<=pkLim_x2, 1, 'last');

pkLim_x1_binTms = lagsSTA_ms(pkLim_x1_ind);
pkLim_x2_binTms = lagsSTA_ms(pkLim_x2_ind);


for ipb = 1:nPhaseBins

% Count source/target spikes and get firing rate
[nSpks_source(iup, ipb),  fr_source(iup, ipb)]  = calc_N_FR_valid_fast(spkT_source, validTs_from{ipb},  validTs_to{ipb});
[nSpks_target(iup, ipb),  fr_target(iup, ipb)]  = calc_N_FR_valid_fast(spkT_target, validTs_from{ipb},  validTs_to{ipb});

% get the ccgs
[xcorrOut{iup, ipb}, lags] = getRelSTA_subSel(spkT_source, spkT_target, validTs_from{ipb}, validTs_to{ipb}, window_s, binWidth, mode);

% get median subtracted predictor for correction
xcorr_mediPred{iup, ipb} = compute_predictor_CCHmed(xcorrOut{iup, ipb}, W_med, padding_type_med);

xcorrOut_mediPred_c{iup, ipb} = xcorrOut{iup, ipb} - xcorr_mediPred{iup, ipb}; % median corrected

condiff.peakXcorr_mediPred_c(iup, ipb) = mean(xcorrOut_mediPred_c{iup, ipb}(pkLim_x1_ind:pkLim_x2_ind));
condiff.maxpeakXcorr_mediPred_c(iup, ipb) = max(xcorrOut_mediPred_c{iup, ipb}(pkLim_x1_ind:pkLim_x2_ind));

% ipb
end


% 


condiff.pkLim_x1(iup) = pkLim_x1;
condiff.pkLim_x2(iup) = pkLim_x2;

condiff.pkLim_x1_binTms(iup) = pkLim_x1_binTms;
condiff.pkLim_x2_binTms(iup) = pkLim_x2_binTms;

condiff.thisUID_source(iup) = thisUID_source;
condiff.thisUID_target(iup) = thisUID_target;
condiff.thisPk_ms(iup)   = thisPk_ms;

condiff.nSpks_source  = nSpks_source;
condiff.nSpks_target  = nSpks_target;


condiff.fr_source  = fr_source;
condiff.fr_target  = fr_target;


% 


%%%%%%%


% some statistics 


% pause

end % end unit pair main loop

%% ---------- compute FR and nspikes for ALL units per PHASE BIN (MUA and SUA) ----------
cluSel_all = clu.ch < cfg.topChanM & clu.ch > cfg.botChanM;
allIDs = clu.cluster_id(cluSel_all)';
nAll   = numel(allIDs);

condiff.muaAll_thisCluID = allIDs;
condiff.nSpks_muaAll = nan(nAll,nPhaseBins);
condiff.fr_muaAll    = nan(nAll,nPhaseBins);

tStart = tic;
for k = 1:nAll
    uid = allIDs(k);
    uix = find(clu.cluster_id==uid);
    spkT = clu.spkTU{uix};

for ipb = 1:nPhaseBins

    [nSp, fr] = calc_N_FR_valid_fast( spkT, validTs_from{ipb}, validTs_to{ipb});
    % 
    % if nSp ~= nSp_f || abs(fr-fr_f) > 1e-12
    %     error('Mismatch @ unit %d bin %d  |  nSp: %d vs %d   fr: %.10f vs %.10f', ...
    %         k, ipb, nSp, nSp_f, fr, fr_f);


    condiff.nSpks_muaAll(k,ipb) = nSp;
    condiff.fr_muaAll(k,ipb)    = fr;
end


    if mod(k,1)==0 || k==nAll
        e = toc(tStart); p=k/nAll; r=e/p-e;
        ee = floor(e/60); es = round(mod(e,60));
        rr = floor(r/60); rs = round(mod(r,60));

        fprintf('Computing rates %d/%d (%.1f%%) | elapsed %02d:%02d min:sec | remain %02d:%02d min:sec\n', ...
            k, nAll, 100*p, ee, es, rr, rs);


    end
end

% ---------- derive SUA subset from MUA arrays without recompute ----------
isSUA = clu.n_spikes>1000 & clu.pctRefr<2 & clu.ch<cfg.topChanM & clu.ch>cfg.botChanM & ~clu.isDoublCountedUnit;
suaIDs = clu.cluster_id(isSUA)';

[~, ia] = intersect(condiff.muaAll_thisCluID, suaIDs, 'stable');

condiff.suaAll_thisCluID = condiff.muaAll_thisCluID(ia);
condiff.nSpks_suaAll     = condiff.nSpks_muaAll(ia,:);
condiff.fr_suaAll        = condiff.fr_muaAll(ia,:);


%% copy relevant info

condiff.sessID        = sessID;
condiff.fs_lfp            = fs;                   % LFP sampling rate
condiff.rndSessNum   = rndSessNum;           % useful for sorting chronologically
condiff.f0_alpha            = f0;                   % center freq of bandpass
condiff.bw_alpha            = bw;                   % bandwidth
condiff.alphaBand     = [f0-bw, f0+bw];       % explicit alpha band range


condiff.nPhaseBins = nPhaseBins;          % number of phase bins
condiff.phaseBins = phaseBins;        % phase bin edges
condiff.phaseBinCenters = phaseBinCenters;

condiff.amp_thr_pct = amp_thr_pct;     % Amplitude gate        
condiff.amp_thr = amp_thr;     
     

condiff.validTs_from = validTs_from;
condiff.validTs_to = validTs_to;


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

%  file name convention
% _CONDIFFPHASEstruct_lower30.mat -> lower 30th percentile of alpha amplitude
% _CONDIFFPHASEstruct_upper70.mat         -> upper 70th percentile of alpha amplitude

        fileName =   [cfg.sessionID  '_CONDIFFPHASEstruct_upper70'  '.mat'];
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
