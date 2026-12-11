%% Example alpha amplitude and phase segmentation

sessID = 'Candlelight_240523_imec0';

addpath(genpath('ext'))
addpath analysis_connectivity


%% load stored standalone data

dataDir = 'data';  % Prepared session config and processed LFP MAT files.
load(fullfile(dataDir,[sessID '_cfg.mat']),'cfg');

fileName = [sessID '_LFPstruct.mat'];
load(fullfile(dataDir,fileName),'lfps');

lfp = lfps.lfp_processed;
fs = lfps.fs;

% Interpolate NaNs
if any(isnan(lfp))
    warning('lfp contains NaNs — interpolating linearly.');
    t = 1:numel(lfp);
    lfp = interp1(t(~isnan(lfp)),lfp(~isnan(lfp)),t,'linear','extrap');
end


%% Filter LFP and calculate alpha phase/envelope
% Same processing as getEfficAlphaLowVsHigh and getEfficAlphaPhaseCorr

f0 = 11;
bw = 4;

[b,a] = butter(4,[(f0-bw) (f0+bw)]/(fs/2),'bandpass');

padLen = 2 * fs;
lfp_padded = padarray(lfp,[0 padLen],'symmetric','both');

lfp_filt = filtfilt(b,a,lfp_padded);
lfp_hilbert = hilbert(lfp_filt')';

% Remove padding
lfp_filt = lfp_filt(:,padLen+1:end-padLen);
lfp_hilbert = lfp_hilbert(:,padLen+1:end-padLen);

% Phase and envelope
lfp_phase = angle(lfp_hilbert);
lfp_envelope = abs(lfp_hilbert);

% Time axis
nSamples = size(lfp,2);
timeX = (0:nSamples-1) / fs + 1/fs;


%% Correct slow drift in envelope
% Same multiplicative correction used in both analyses

t = (1:numel(lfp_envelope))' / fs;
X = [t ones(size(t))];
beta = X \ lfp_envelope(:);
linTrend = X * beta;

scaleVec = mean(linTrend) ./ linTrend(:);

lfp_envelope_flat = lfp_envelope(:) .* scaleVec;
lfp_filt_flat = lfp_filt(:) .* scaleVec;


%% Select example plotting window

plotFromLast10min = true;

plotDurSec = 10;
offsetFromSpontSec = 30;     % seconds after start of final 10 min

if plotFromLast10min

    totalDurSec = numel(lfp_envelope) / fs;
    spontStartSec = max(0,totalDurSec - 10*60);

    fromT = spontStartSec + offsetFromSpontSec;
    toT = fromT + plotDurSec;

else

    fromT = 5000;
    toT = 5010;

end

toT = min(toT,numel(lfp_envelope)/fs);

sampleIdx = max(1,round(fromT*fs)) : ...
            min(numel(lfp_envelope),round(toT*fs));


%% ============================================================
%  Shared plotting data for BOTH figures
%  ============================================================

plotTime  = timeX(sampleIdx);
plotEnv   = lfp_envelope_flat(sampleIdx);
plotFilt  = lfp_filt_flat(sampleIdx);
plotPhase = lfp_phase(sampleIdx);

% Common vertical range for both figures
yPatch1 = min(min(plotEnv),min(plotFilt));
yPatch2 = max(max(plotEnv),max(plotFilt));


%% ============================================================
%  FIGURE 1: LOW vs HIGH ALPHA AMPLITUDE SEGMENTS
%  ============================================================

% ------------------------------------------------------------
% Select plotting window: amplitude figure
% ------------------------------------------------------------

plotAmpFromLast10min = true;

ampPlotDurSec = 10;
ampOffsetFromSpontSec = 30.5;   % seconds after start of final 10 min

totalDurSec = numel(lfp_envelope_flat) / fs;
spontStartSec = max(0,totalDurSec - 10*60);

if plotAmpFromLast10min
    fromT_amp = spontStartSec + ampOffsetFromSpontSec;
    toT_amp = fromT_amp + ampPlotDurSec;
else
    fromT_amp = 5000;         % manual absolute time
    toT_amp = 5010;
end

toT_amp = min(toT_amp,totalDurSec);

sampleIdxAmp = max(1,round(fromT_amp*fs)) : ...
               min(numel(lfp_envelope_flat),round(toT_amp*fs));

plotTimeAmp = timeX(sampleIdxAmp);
plotEnvAmp  = lfp_envelope_flat(sampleIdxAmp);
plotFiltAmp = lfp_filt_flat(sampleIdxAmp);

yPatch1_amp = min(min(plotEnvAmp),min(plotFiltAmp));
yPatch2_amp = max(max(plotEnvAmp),max(plotFiltAmp));

% Same percentile definition as getEfficAlphaLowVsHigh
lowerPct_val = 30;
upperPct_val = 100-lowerPct_val;

prcLow_env  = prctile(lfp_envelope_flat,lowerPct_val);
prcHigh_env = prctile(lfp_envelope_flat,upperPct_val);

validTimeMask = true(size(lfp_envelope_flat));

isLowAlphaPow  = lfp_envelope_flat < prcLow_env  & validTimeMask;
isHighAlphaPow = lfp_envelope_flat > prcHigh_env & validTimeMask;


% Convert masks into intervals
d_low = diff([0; isLowAlphaPow(:); 0]);
onsets_low = find(d_low == 1);
offsets_low = find(d_low == -1) - 1;

validTs_from_low = (onsets_low - 1) / fs;
validTs_to_low   = (offsets_low - 1) / fs;


d_high = diff([0; isHighAlphaPow(:); 0]);
onsets_high = find(d_high == 1);
offsets_high = find(d_high == -1) - 1;

validTs_from_high = (onsets_high - 1) / fs;
validTs_to_high   = (offsets_high - 1) / fs;


% Data shown in this figure
plotTimeAmp = timeX(sampleIdxAmp);
plotEnvAmp  = lfp_envelope_flat(sampleIdxAmp);
plotFiltAmp = lfp_filt_flat(sampleIdxAmp);

yPatch1_amp = min(min(plotEnvAmp),min(plotFiltAmp));
yPatch2_amp = max(max(plotEnvAmp),max(plotFiltAmp));


% Colors from original analysis
col_high = [0.90 0.35 0.30];
col_low  = [0.35 0.65 0.85];


figure('Color','w','Position',[300 300 753 285]);
hold on


set(gcf,'Renderer','opengl','GraphicsSmoothing','on')


% Thresholds
yline(prcHigh_env,'--', ...
    'Color',col_high,'LineWidth',1.5)

yline(prcLow_env,'--', ...
    'Color',col_low,'LineWidth',1.5)


% High alpha segments
for i = 1:length(validTs_from_high)

    t1 = validTs_from_high(i);
    t2 = validTs_to_high(i);

    if t2 < fromT_amp || t1 > toT_amp
        continue
    end

    tt1 = max(t1,fromT_amp);
    tt2 = min(t2,toT_amp);

    patch([tt1 tt2 tt2 tt1], ...
          [yPatch1_amp yPatch1_amp yPatch2_amp yPatch2_amp], ...
          col_high, ...
          'FaceAlpha',0.3, ...
          'EdgeColor','none');
end


% Low alpha segments
for i = 1:length(validTs_from_low)

    t1 = validTs_from_low(i);
    t2 = validTs_to_low(i);

    if t2 < fromT_amp || t1 > toT_amp
        continue
    end

    tt1 = max(t1,fromT_amp);
    tt2 = min(t2,toT_amp);

    patch([tt1 tt2 tt2 tt1], ...
          [yPatch1_amp yPatch1_amp yPatch2_amp yPatch2_amp], ...
          col_low, ...
          'FaceAlpha',0.3, ...
          'EdgeColor','none');
end


% Envelope
plot(plotTimeAmp,plotEnvAmp, ...
    'Color',[0.2 0.2 0.2], ...
    'LineWidth',1.5)

% Bandpassed alpha LFP
plot(plotTimeAmp,plotFiltAmp, ...
    'Color',[0.5 0.5 0.5], ...
    'LineWidth',1)


xlabel('Time (s)')
ylabel('Amplitude / Envelope (\muV)','Interpreter','tex')
title('Low and high alpha-amplitude segments')

xlim([fromT_amp toT_amp])
ylim([yPatch1_amp yPatch2_amp])

set(gca, ...
    'FontName','Helvetica', ...
    'FontSize',11, ...
    'TickDir','out', ...
    'LineWidth',1.2, ...
    'Box','off')

figPath = 'figures';  % Figure PDF output directory.

figName = 'Alpha_amplitude_low_high_example.pdf';

exportgraphics(gcf,fullfile(figPath,figName), ...
    'ContentType','vector');


%% ============================================================
%  FIGURE 2: 12 ALPHA PHASE BINS
%  ============================================================
% ============================================================
%  DEFINE 12 ALPHA PHASE BINS
%  ============================================================

% ------------------------------------------------------------
% Select plotting window: phase figure
% ------------------------------------------------------------

plotPhaseFromLast10min = true;

phasePlotDurSec = 10;
phaseOffsetFromSpontSec = 30;   % seconds after start of final 10 min

totalDurSec = numel(lfp_envelope_flat) / fs;
spontStartSec = max(0,totalDurSec - 10*60);

if plotPhaseFromLast10min
    fromT_phase = spontStartSec + phaseOffsetFromSpontSec;
    toT_phase = fromT_phase + phasePlotDurSec;
else
    fromT_phase = 5000;         % manual absolute time
    toT_phase = 5010;
end

toT_phase = min(toT_phase,totalDurSec);

sampleIdxPhase = max(1,round(fromT_phase*fs)) : ...
                 min(numel(lfp_envelope_flat),round(toT_phase*fs));

plotTimePhase  = timeX(sampleIdxPhase);
plotEnvPhase   = lfp_envelope_flat(sampleIdxPhase);
plotFiltPhase  = lfp_filt_flat(sampleIdxPhase);
plotPhasePhase = lfp_phase(sampleIdxPhase);

yPatch1_phase = min(min(plotEnvPhase),min(plotFiltPhase));
yPatch2_phase = max(max(plotEnvPhase),max(plotFiltPhase));


% Same phase definition as getEfficAlphaPhaseCorr
nPhaseBins = 12;
phaseBins = linspace(-pi,pi,nPhaseBins+1);

phaseBinCenters = ...
    (phaseBins(1:end-1) + phaseBins(2:end)) / 2;


% Same amplitude gating as main phase analysis:
% retain samples ABOVE the 70th percentile = upper 30%
amp_thr_pct = 70;
amp_thr = prctile(lfp_envelope_flat,amp_thr_pct);

ampMask = lfp_envelope_flat(:) >= amp_thr;


validTs_from = cell(1,nPhaseBins);
validTs_to = cell(1,nPhaseBins);


for ipb = 1:nPhaseBins

    inBin = ...
        (lfp_phase(:) >= phaseBins(ipb)) & ...
        (lfp_phase(:) < phaseBins(ipb+1)) & ...
        ampMask;

    % Find contiguous runs
    d = diff([false; inBin; false]);

    on = find(d == 1);
    off = find(d == -1) - 1;

    % Convert to [from,to) times in seconds
    validTs_from{ipb} = (on - 1) / fs;
    validTs_to{ipb}   = off / fs;

end


% Cyclic phase colormap
cmap = crameri('romaO');
nC = size(cmap,1);

phase2idx = @(ph) ...
    max(1,min(nC, ...
    1 + round(((ph + pi)/(2*pi))*(nC-1))));


figure('Color','w','Position',[300 300 1300 285]);
hold on

set(gcf,'Renderer','opengl','GraphicsSmoothing','on')


% Draw the 12 phase-bin segments
for ipb = 1:nPhaseBins

    ph_center = ...
        (phaseBins(ipb) + phaseBins(ipb+1)) / 2;

    col_ib = cmap(phase2idx(ph_center),:);


    for ii = 1:numel(validTs_from{ipb})

        t1 = validTs_from{ipb}(ii);
        t2 = validTs_to{ipb}(ii);

        if t2 < fromT_phase || t1 > toT_phase
            continue
        end

        tt1 = max(t1,fromT_phase);
        tt2 = min(t2,toT_phase);

        patch([tt1 tt2 tt2 tt1], ...
              [yPatch1_phase yPatch1_phase ...
               yPatch2_phase yPatch2_phase], ...
              col_ib, ...
              'FaceAlpha',0.18, ...
              'EdgeColor','none');
    end
end


% Envelope
plot(plotTimePhase,plotEnvPhase, ...
    'Color',[0.2 0.2 0.2], ...
    'LineWidth',1.5)

% Upper 30% amplitude threshold
yline(amp_thr,'--', ...
    'Color',[0.25 0.25 0.25], ...
    'LineWidth',1.5);


% ------------------------------------------------------------
% FAST phase-colored filtered LFP
% One surface object, with circular RGB interpolation
% ------------------------------------------------------------

phaseNorm = mod(plotPhasePhase(:) + pi,2*pi) / (2*pi);

u = phaseNorm * nC;

i0 = floor(u) + 1;
frac = u - floor(u);

% Wrap last colormap index back to first
i0(i0 > nC) = nC;
i1 = mod(i0,nC) + 1;

% Circular interpolation in RGB space
rgb = (1-frac).*cmap(i0,:) + frac.*cmap(i1,:);

% Surface needs 2 x N x 3 CData
C = permute(repmat(rgb,[1 1 2]),[3 1 2]);

x = plotTimePhase(:)';
y = plotFiltPhase(:)';

surface([x; x], ...
        [y; y], ...
        zeros(2,numel(x)), ...
        C, ...
        'FaceColor','none', ...
        'EdgeColor','interp', ...
        'LineWidth',2);


colormap(gca,cmap)
caxis([-pi pi])


% Phase colorbar
cb = colorbar;

cb.Label.String = 'Phase (rad)';
cb.Ticks = [-pi -pi/2 0 pi/2 pi];
cb.TickLabels = ...
    {'-\pi','-\pi/2','0','\pi/2','\pi'};

cb.TickLabelInterpreter = 'tex';


xlabel('Time (s)')
ylabel('Amplitude / Envelope (\muV)','Interpreter','tex')
title(sprintf('Alpha phase bins (K = %d; upper 30%% amplitude)', ...
    nPhaseBins))

xlim([fromT_phase toT_phase])
ylim([yPatch1_phase yPatch2_phase])

set(gca, ...
    'FontName','Helvetica', ...
    'FontSize',11, ...
    'TickDir','out', ...
    'LineWidth',1.2, ...
    'Box','off')


% Axis formatting and time scale bar

xlim([7959.5 7961.8])

yticks(-300:150:300)

% Hide x-axis
ax = gca;
ax.XTick = [];
ax.XColor = 'none';

% Scale bar: 200 ms
scaleBarSec = 0.2;

xl = xlim;
yl = ylim;

xBar1 = xl(1);                   % aligned with y-axis
xBar2 = xBar1 + scaleBarSec;
yBar = yl(1) - 0.07*range(yl);

line([xBar1 xBar2],[yBar yBar], ...
    'Color','k','LineWidth',2,'Clipping','off');

text(mean([xBar1 xBar2]),yBar + 0.025*range(yl), ...
    '200 ms', ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', ...
    'FontName','Helvetica','FontSize',11, ...
    'Clipping','off');


figPath = 'figures';  % Figure PDF output directory.

figName = 'Alpha_phase_bins_example.pdf';

exportgraphics(gcf,fullfile(figPath,figName), ...
    'ContentType','vector');

%% ============================================================
%  FIGURE 3: 120-ms ALPHA PHASE-BIN ZOOM
%  ============================================================

% ------------------------------------------------------------
% Select plotting window: 120-ms phase zoom
% ------------------------------------------------------------

plotPhaseZoomFromLast10min = true;

phaseZoomDurSec = 0.083;
phaseZoomOffsetFromSpontSec = 32.21;   % seconds after start of final 10 min

totalDurSec = numel(lfp_envelope_flat) / fs;
spontStartSec = max(0,totalDurSec - 10*60);

if plotPhaseZoomFromLast10min
    fromT_phaseZoom = spontStartSec + phaseZoomOffsetFromSpontSec;
else
    fromT_phaseZoom = 5000;   % manual absolute start time
end

toT_phaseZoom = fromT_phaseZoom + phaseZoomDurSec;
toT_phaseZoom = min(toT_phaseZoom,totalDurSec);

sampleIdxPhaseZoom = max(1,round(fromT_phaseZoom*fs)) : ...
                     min(numel(lfp_envelope_flat),round(toT_phaseZoom*fs));

plotTimeZoom  = timeX(sampleIdxPhaseZoom);
plotEnvZoom   = lfp_envelope_flat(sampleIdxPhaseZoom);
plotFiltZoom  = lfp_filt_flat(sampleIdxPhaseZoom);
plotPhaseZoom = lfp_phase(sampleIdxPhaseZoom);


% Patch vertical range with optional padding
yPatchPad = 20;   % microV padding above and below

yPatch1_zoom = min(min(plotEnvZoom),min(plotFiltZoom)) - yPatchPad;
yPatch2_zoom = max(max(plotEnvZoom),max(plotFiltZoom)) + yPatchPad;


figure('Color','w','Position',[300 300 364 262]);
hold on

set(gcf,'Renderer','opengl','GraphicsSmoothing','on')


% Draw exactly the same 12 phase-bin segmentation
for ipb = 1:nPhaseBins

    ph_center = ...
        (phaseBins(ipb) + phaseBins(ipb+1)) / 2;

    col_ib = cmap(phase2idx(ph_center),:);


    for ii = 1:numel(validTs_from{ipb})

        t1 = validTs_from{ipb}(ii);
        t2 = validTs_to{ipb}(ii);

        if t2 < fromT_phaseZoom || t1 > toT_phaseZoom
            continue
        end

        tt1 = max(t1,fromT_phaseZoom);
        tt2 = min(t2,toT_phaseZoom);

        patch([tt1 tt2 tt2 tt1], ...
              [yPatch1_zoom yPatch1_zoom ...
               yPatch2_zoom yPatch2_zoom], ...
              col_ib, ...
              'FaceAlpha',0.18, ...
              'EdgeColor','none');
    end
end


%     'Color',[0.25 0.25 0.25], ...
%     'LineWidth',1.5);


% ------------------------------------------------------------
% FAST phase-colored filtered LFP
% One surface object, with circular RGB interpolation
% ------------------------------------------------------------

phaseNorm = mod(plotPhaseZoom(:) + pi,2*pi) / (2*pi);

u = phaseNorm * nC;

i0 = floor(u) + 1;
frac = u - floor(u);

i0(i0 > nC) = nC;
i1 = mod(i0,nC) + 1;

% Circular interpolation in RGB space
rgb = (1-frac).*cmap(i0,:) + frac.*cmap(i1,:);

C = permute(repmat(rgb,[1 1 2]),[3 1 2]);

x = plotTimeZoom(:)';
y = plotFiltZoom(:)';

surface([x; x], ...
        [y; y], ...
        zeros(2,numel(x)), ...
        C, ...
        'FaceColor','none', ...
        'EdgeColor','interp', ...
        'LineWidth',2.5);


colormap(gca,cmap)
caxis([-pi pi])


% Phase colorbar
cb = colorbar;

cb.Label.String = 'Phase (rad)';
cb.Ticks = [-pi -pi/2 0 pi/2 pi];
cb.TickLabels = ...
    {'-\pi','-\pi/2','0','\pi/2','\pi'};

cb.TickLabelInterpreter = 'tex';


% Remove x-axis ticks/labels
ax = gca;
ax.XTick = [];
ax.XColor = 'none';

% Time scale bar
scaleBarSec = 0.02;   % 20 ms

xl = xlim;
yl = ylim;

xBar1 = xl(1);                     % exactly aligned with y-axis
xBar2 = xBar1 + scaleBarSec;
yBar  = yl(1) - 0.07*range(yl);   % slightly below axis

line([xBar1 xBar2],[yBar yBar], ...
    'Color','k', ...
    'LineWidth',2, ...
    'Clipping','off');

text(mean([xBar1 xBar2]), ...
     yBar + 0.025*range(yl), ...
     '20 ms', ...
     'HorizontalAlignment','center', ...
     'VerticalAlignment','bottom', ...
     'FontName','Helvetica', ...
     'FontSize',11, ...
     'Clipping','off');


yticks([-200 -100 0 100 200])


ylabel('Amplitude / Envelope (\muV)','Interpreter','tex')
title('Alpha phase bins - 120 ms example')

xlim([fromT_phaseZoom toT_phaseZoom])
ylim([yPatch1_zoom yPatch2_zoom])

set(gca, ...
    'FontName','Helvetica', ...
    'FontSize',11, ...
    'TickDir','out', ...
    'LineWidth',1.2, ...
    'Box','off')

figPath = 'figures';  % Figure PDF output directory.

figName = 'Alpha_phase_bins_zoom.pdf';

exportgraphics(gcf,fullfile(figPath,figName), ...
    'ContentType','vector');
