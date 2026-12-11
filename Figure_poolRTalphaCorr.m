% Pools data from  getRTalphaCorr. across sessions.
% P. Jendritza, Sep 2025

% sessions not inlcuded in this analysis:
% 'Candlelight_240329_imec0' -> no bar map task -> NPX eye signal contains large artifacts
% 'Candlelight_240403_imec0' -> no bar map task -> NPX eye signal contains large artifacts
% 'Candlelight_240417_imec0' -> no bar map task
% 'Candlelight_240422_imec0' -> no bar map task
% 'Candlelight_240426_imec0' -> no bar map task
% 'Candlelight_240429_imec0' -> NPX eye signal contains large artifacts
% 'Candlelight_240501_imec0' -> NPX eye signal contains large artifacts
% 'Candlelight_240503_imec0' -> NPX eye signal contains large artifacts


sessIDlist = { ...

    'Candlelight_240508_imec0';...
    'Candlelight_240513_imec0';...
    'Candlelight_240514_imec0';...
    'Candlelight_240516_imec0';...
    'Candlelight_240517_imec0';...
    'Candlelight_240520_imec0';...
    'Candlelight_240523_imec0';...
    'Candlelight_240523_imec1';...
    'Candlelight_240603_imec0';...
    'Candlelight_240606_imec0';...
    'Candlelight_240607_imec0';...
    'Candlelight_240610_imec0';...
    'Candlelight_240613_imec0';...
    'Candlelight_250109_imec0';...
    'Candlelight_250115_imec0';...
    'Candlelight_250117_imec0';...
    'Candlelight_250123_imec0';...
    'Candlelight_250130_imec0';...
    'Candlelight_250319_imec0';...
    'Candlelight_250319_imec1';...
    'Candlelight_250326_imec0';...
    'Candlelight_250326_imec1';...
    'Candlelight_250407_imec0';...
    'Candlelight_250407_imec1';...
    'Coal_250110_imec0';...
    'Coal_250114_imec0';...
    'Coal_250116_imec0';...
    'Coal_250122_imec0';...
    'Coal_250124_imec0';...
    'Coal_250127_imec0';...
    'Coal_250129_imec0';...
    'Coal_250131_imec0';...
    'Coal_250204_imec0';...
    'Coal_250206_imec0';...
    'Coal_250206_imec1';...
    'Coal_250210_imec0';...
    'Coal_250210_imec1';...
    'Coal_250212_imec0';...
    'Coal_250212_imec1';...
    'Coal_250214_imec0';...
    'Coal_250214_imec1';...
    'Coal_250218_imec0';...
    'Coal_250218_imec1';...
    'Coal_250220_imec0';...
    'Coal_250220_imec1';...
    'Coal_250224_imec0';...
    'Coal_250224_imec1';...
    'Coal_250321_imec0';...
    'Coal_250321_imec1';...
    'Coal_250328_imec0';...
    };


pooltrt = struct();
pooltrt.sessID           = {};
pooltrt.rt_fix           = [];
pooltrt.Pd_trace         = [];
pooltrt.lfp_envelope     = [];
pooltrt.isValid_lcs      = [];
pooltrt.mua_envelope     = [];
pooltrt.lfp_filt         = [];
pooltrt.mua_smooth       = [];
pooltrt.fullSC           = [];
pooltrt.medXeyepreStim   = [];
pooltrt.medYeyepreStim   = [];
pooltrt.medXeyepreStim_rel   = [];
pooltrt.medYeyepreStim_rel   = [];
pooltrt.eyeWasOnFixP_already_preStim = [];

for iSess = 1:numel(sessIDlist)
    sessID = sessIDlist{iSess};
    disp(sessID)


try
    cfg = getConfig(sessID, 'RFbarMapTask');
catch ME
    warning('Skipping %s: getConfig failed (%s)', sessID, ME.message);
    continue
end

  
    fileName = [cfg.sessionID '_TRTstruct.mat'];
    baseDir  = fullfile(cfg.codeDir, 'statistics', 'output');
    fulfFile = fullfile(baseDir, cfg.sessionID, fileName);

    if ~isfile(fulfFile)
        warning('Missing: %s', fulfFile);
        continue
    end

    load(fulfFile, 'trt');

    ntrials = numel(trt.rt_fix);
    trt.ntrials = ntrials;

    % --- Skip if too few short RT trials
    if sum(trt.rt_fix<1500) < 12*10
        fprintf('Skipping %s (ntrials < 10)\n', sessID);
        continue
    end

    pooltrt.sessID         = [pooltrt.sessID; repmat({sessID}, ntrials, 1)];

    pooltrt.rt_fix  = [pooltrt.rt_fix;  trt.rt_fix(:)];
    pooltrt.isValid_lcs  = [pooltrt.isValid_lcs;  trt.isValid_lcs(:)];

    pooltrt.medXeyepreStim  = [pooltrt.medXeyepreStim;  trt.medXeyepreStim(:)];
    pooltrt.medYeyepreStim  = [pooltrt.medYeyepreStim;  trt.medYeyepreStim(:)];

    pooltrt.medXeyepreStim_rel  = [pooltrt.medXeyepreStim_rel;  trt.medXeyepreStim_rel(:)];
    pooltrt.medYeyepreStim_rel  = [pooltrt.medYeyepreStim_rel;  trt.medYeyepreStim_rel(:)];

    pooltrt.eyeWasOnFixP_already_preStim  = [pooltrt.eyeWasOnFixP_already_preStim;  trt.eyeWasOnFixP_already_preStim(:)];

    pooltrt.Pd_trace =     [pooltrt.Pd_trace; trt.Pd_trace]; % first dim is trials
    pooltrt.lfp_envelope = [pooltrt.lfp_envelope; trt.lfp_envelope];
    pooltrt.mua_envelope = [pooltrt.mua_envelope; trt.mua_envelope];
    pooltrt.lfp_filt =     [pooltrt.lfp_filt; trt.lfp_filt];
    pooltrt.mua_smooth =   [pooltrt.mua_smooth; trt.mua_smooth]; 
    pooltrt.fullSC =       [pooltrt.fullSC; trt.fullSC];

end


% non trial specific fields
pooltrt.offset_ms = trt.offset_ms;
pooltrt.offset = trt.offset;
pooltrt.sta_t = trt.sta_t;
pooltrt.fs = trt.fs;

%% Optional - Save the pooled structure

baseDirPool = fullfile( cfg.codeDir, 'statistics', 'pooldata');
saveFile = fullfile(baseDirPool, 'poolData_trt.mat');
save(saveFile, 'pooltrt', '-v7.3')
disp(['Saved to ' saveFile])

%% Load the prepared reaction-time pool

% Load pooled TRT data directly

baseDirPool = 'data';  % Prepared paper pool containing pooltrt.

loadFile = fullfile(baseDirPool,'poolData_trt.mat');

load(loadFile,'pooltrt')

%% Plot the RT histograms - imec0/imec1 duplicates removed


% Initialize keep-all selection
isNonDuplicate = true(size(pooltrt.sessID));

% Get session IDs without probe suffix
sessID_base = regexprep(pooltrt.sessID, '_imec[01]$', '');

% Loop over unique session bases
for s = unique(sessID_base(:))'
    thisBase = s{1};

    % Find entries for imec0 and imec1
    idx0 = contains(pooltrt.sessID, [thisBase '_imec0']);
    idx1 = contains(pooltrt.sessID, [thisBase '_imec1']);

    % If both exist, drop imec1
    if any(idx0) && any(idx1)
        isNonDuplicate(idx1) = false;
    end
end

% Example: number kept
fprintf('Trials before: %d, after removing imec1 duplicates: %d\n', ...
    numel(isNonDuplicate), sum(isNonDuplicate));


figure('Name','Fix On RT','Position',[100 100 1200 400])
monkeys = {'Coal','Candlelight',''}; % '' = pooled
for i = 1:3
    subplot(1,3,i)
    if isempty(monkeys{i})
        sel = true(size(pooltrt.rt_fix));
        ttl = 'Pooled';
    else
        sel = contains(pooltrt.sessID, monkeys{i});
        ttl = monkeys{i};
    end
    vals = pooltrt.rt_fix(sel & isNonDuplicate);
    edges_ms = 0:50:max(vals,[],'omitnan');
    h = histogram(vals/1000, edges_ms/1000, ...
        'FaceColor',[0.2 0.4 0.8],'EdgeColor','none');
    xlabel('Reaction time (s)'); ylabel('Count')
    title([ttl ' - fixation RTs'],'Interpreter','none')
    box off; set(gcf,'Color','w')

    % --- trial count
    nTrials = sum(~isnan(vals));

    % --- session & penetration counts
    sessID_base_sub  = regexprep(pooltrt.sessID(sel & isNonDuplicate),'_imec[01]$','');
    sessID_full_sub  = pooltrt.sessID(sel);
    nSessions        = numel(unique(sessID_base_sub));
    nPenetrations    = numel(unique(sessID_full_sub));

    % --- annotation text
    txt = sprintf('n = %d trials\n%d sessions, %d penetrations', ...
        nTrials, nSessions, nPenetrations);

    text(max(edges_ms)/1000*0.95, max(h.Values)*0.95, txt, ...
        'HorizontalAlignment','right','VerticalAlignment','top','FontSize',10)
end


%%  stimulus occurence around the time of fix On 


rtfix_raw  = pooltrt.rt_fix;

n_nonNanTrials = sum(~isnan(rtfix_raw));

offset_ms = pooltrt.offset;  
offset = pooltrt.offset;  
fs = pooltrt.fs;


% all valid fixation onset times
isValidTr = ~isnan(rtfix_raw);

% optionl susbelector for animal or session , e.g. "Coal", or "Candlelight_240610_imec0", leave empty for non subsel
isSubsel = contains(pooltrt.sessID, '');

nSel = sum(isValidTr & isSubsel & isNonDuplicate);

STA_all = mean(pooltrt.Pd_trace(isValidTr & isSubsel, :), 'omitnan');

sta_t   = (-offset:offset) / fs;

figure('Name', ['Pooled data'], 'Position', [100 100 1100 400]); clf; hold on
plot(sta_t, STA_all, 'k', 'LineWidth', 1.5)

xlabel('Time around fixP on (s)')
ylabel('Stimulus presence')
legend({sprintf('All RTs (n=%d)', nSel)}, 'Location','best')

grid on
set(gcf,'Color','w')

xlim([-3 1])


title(sprintf('Pooled data\nFixation point onset aligned – stimulus presence from photodiode'), ...
    'Interpreter','none')


%% Calculate the empirical inter-trial duration (grey screen duration before stim onset)


%%% 1. Setup exact trial selection mask
isNonDuplicate = true(size(pooltrt.sessID));
sessID_base = regexprep(pooltrt.sessID, '_imec[01]$', '');
for s = unique(sessID_base(:))'
    thisBase = s{1};
    idx0 = contains(pooltrt.sessID, [thisBase '_imec0']);
    idx1 = contains(pooltrt.sessID, [thisBase '_imec1']);
    if any(idx0) && any(idx1)
        isNonDuplicate(idx1) = false;
    end
end

valid_rt_mask = pooltrt.rt_fix >= 0 & pooltrt.rt_fix <= 3000;
eye_pos_mask = pooltrt.medXeyepreStim_rel < 0;
master_trial_selection = valid_rt_mask & eye_pos_mask & isNonDuplicate;

% 2. Extract traces and time vectors for pre-fixation period (t < 0)
selected_Pd_traces = pooltrt.Pd_trace(master_trial_selection, :);
sta_t = (-pooltrt.offset : pooltrt.offset) / pooltrt.fs;

neg_time_mask = sta_t < 0;
sta_t_neg = sta_t(neg_time_mask);
pd_neg = selected_Pd_traces(:, neg_time_mask);

% 3. Define a dynamic threshold based on the quiet period right before t=0
baseline_mask = sta_t_neg > -0.1;
baseline_vals = pd_neg(:, baseline_mask);
threshold = mean(baseline_vals(:), 'omitnan') + 3*std(baseline_vals(:), 'omitnan');

% 4. Find the last photodiode peak for each individual trial
n_trials = size(pd_neg, 1);
iti_ms = nan(n_trials, 1);

for iTr = 1:n_trials
    last_peak = find(pd_neg(iTr, :) > threshold, 1, 'last');
    if ~isempty(last_peak)
        % Absolute time from last peak to 0, converted to ms
        iti_ms(iTr) = abs(sta_t_neg(last_peak)) * 1000; 
    end
end

% 5. Calculate and print the descriptive statistics for the paper
iti_mean = mean(iti_ms, 'omitnan');
iti_std = std(iti_ms, 'omitnan');
iti_median = median(iti_ms, 'omitnan');
iti_min = min(iti_ms, [], 'omitnan');
iti_max = max(iti_ms, [], 'omitnan');

fprintf('--- Values for the Manuscript ---\n');
fprintf('Mean +/- SD: %.0f +/- %.0f ms\n', iti_mean, iti_std);
fprintf('Median: %.0f ms\n', iti_median);
fprintf('Range (Min - Max): %.0f - %.0f ms\n', iti_min, iti_max);


% Plot the histogram of the empirical grey-screen durations (ITI)
figure('Name', 'ITI Histogram', 'Position', [100, 100, 500, 400], 'Color', 'w');

% Define bin edges (e.g., 50 ms bins)
edges_ms = 0:50:max(iti_ms, [], 'omitnan') + 50;

% Plot histogram in seconds to match standard RT plots
h = histogram(iti_ms/1000, edges_ms/1000, 'FaceColor', [0.4 0.4 0.4], 'EdgeColor', 'none');

% Formatting
xlabel('Pre-target gray screen duration (s)');
ylabel('Trial count');
title('Empirical Inter-Trial Interval Distribution');
box off;
set(gca, 'TickDir', 'out', 'FontName', 'Helvetica', 'FontSize', 11, 'LineWidth', 1);

% Add vertical line for median
hold on;
xline(iti_median/1000, 'r--', 'LineWidth', 1.5, 'Label', sprintf('Median: %.2f s', iti_median/1000), ...
    'LabelOrientation', 'horizontal', 'LabelHorizontalAlignment', 'left');


%% Split RTs into N percentile bins (equal size), compute fixation-aligned STA and correlation at fixed timepoint

rtfix_raw  = pooltrt.rt_fix;

n_nonNanTrials = sum(~isnan(rtfix_raw));


%%%%%% MANUAL SUB-SELECTION FOR ANIMAL OR SESSION
animalSel = 'Coal';   %  'Coal' or 'Candlelight'
isSubsel = contains(pooltrt.sessID,animalSel) & pooltrt.medXeyepreStim_rel < 0;   %& ~pooltrt.eyeWasOnFixP_already_preStim;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

medRT = nanmedian(pooltrt.rt_fix(isNonDuplicate & isSubsel));

offset_ms = pooltrt.offset;  
offset = pooltrt.offset;  
fs = pooltrt.fs;
sta_t   = (-offset:offset) / fs;

nBins = 20;  % <-- choose number of bins

% ---- RT range selection (set limits here) ----
rtMin = 0;    % ms
rtMax = 3000;   % ms 
rtSel = rtfix_raw >= rtMin & rtfix_raw <= rtMax;
% ---------------------------------------------


% define percentiles for binning (only from selected RTs)
prcEdges = prctile(rtfix_raw(rtSel & isSubsel), linspace(0,100,nBins+1));
binCenters = (prcEdges(1:end-1) + prcEdges(2:end)) / 2;

% assign each trial to a bin
[~,~,binIdx] = histcounts(rtfix_raw, prcEdges);


colors = cool(nBins);


figure('Name', ['Pooled data'], 'Position', [100 100 1700 400])

clf; 
subplot(1,3,1)

hold on


STA_bins = nan(numel(sta_t),nBins);
legStr = cell(1,nBins);

fromTCol = -0.45;
toTCol = -0.25;
fromICol = find(sta_t>=fromTCol, 1, 'first');
toICol = find(sta_t<toTCol, 1, 'last');
binSTAVal = [];


for b = 1:nBins
    % apply both RT selection and bin selection
    trSel = rtSel & (binIdx==b) & isSubsel;
    nTrials = sum(trSel);
    if nTrials==0, continue; end


% compute mean accross trials for the current RT bin data
STA_bins(:,b) = mean(pooltrt.lfp_envelope(trSel, :), 'omitnan'); % lfp_envelope or mua_smooth


    plot(sta_t, STA_bins(:,b), 'Color', colors(b,:), 'LineWidth', 1.5)

    % legStr{b} = sprintf('Bin %d (%.0f–%.0f ms, n=%d)', ...
    %     b, prcEdges(b), prcEdges(b+1), nTrials);

    rt_med = median(rtfix_raw(trSel),'omitnan')/1000;  % seconds
   legStr{b} = sprintf('%.2f ', rt_med);


    binSTAVal(b,:) = mean(STA_bins(fromICol:toICol, b));
end

xlabel('Time from stim. onset (s)')
ylabel('Alpha amplitude (μV)')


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
xlim([-0.65 0.1])
% correlation between pre fix alopha amp and RT


% fancy legend
lgd = legend(legStr(~cellfun(@isempty,legStr)));
lgd.Box = 'off';

ax = gca;
ax.Units = 'normalized';
axPos = ax.Position;

lgd.Units = 'normalized';

heightScale = 0.2;  % make legend slightly shorter than axis
lgdHeight = axPos(4) * heightScale;
lgdY = axPos(2) + (axPos(4) - lgdHeight)/2;
lgd.FontSize = 8;          % smaller legend text
lgd.Position = [axPos(1)+axPos(3)+0.01  lgdY  0.05  lgdHeight];


lgd.Title.String = 'Median RT of bin (s)';
lgd.Title.FontSize = 10;
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1)


% next suplot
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

plot(xFit, yFit, 'color', [0.5 0.5 0.5], 'LineWidth', 1.5)
fill([xFit; flipud(xFit)], [yCI(:,1); flipud(yCI(:,2))], ...
    'k', 'FaceAlpha',0.2, 'EdgeColor','none')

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

sgtitle(['Pooled data'], 'interpreter', 'none', 'fontsize', 14)


set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1)


%% save figure as pdf

figName = sprintf('RT_AlphaCorr_binned_%s.pdf',animalSel);
figPath = 'figures';  % Figure PDF output directory.
exportgraphics(gcf, fullfile(figPath,figName), 'ContentType','vector')

%%

%%

% Sliding window correlation analysis (overlapping , sliding windows)
winSize = 0.01;  % e.g. 10 ms
step = 0.01;  % e.g. 10 ms
winStarts = -0.65:step:(0.10-winSize);
nWins = numel(winStarts);

rVals = nan(1,nWins);
R2Vals = nan(1,nWins);
pVals = nan(1,nWins);

for w = 1:nWins
    fromT = winStarts(w);
    toT = fromT + winSize;
    fromI = find(sta_t>=fromT,1,'first');
    toI = find(sta_t<toT,1,'last');
    if isempty(fromI) || isempty(toI), continue; end

    % average STA in this window
    binSTAVal_win = squeeze(mean(STA_bins(fromI:toI,:),1));
    x = binCenters(:)/1000;
    y = binSTAVal_win(:);
    if all(isnan(y)), continue; end

    % OLS regression
    X = [ones(size(x)) x];
    beta = X\y;
    yhat = X*beta;
    resid = y-yhat;
    SSres = sum(resid.^2);
    SStot = sum((y-mean(y)).^2);
    R2Vals(w) = 1-SSres/SStot;
    rVals(w) = corr(x,y,'rows','complete');

    % slope p-value
    n = numel(x);
    df = n-2;
    s2 = SSres/df;
    se_slope = sqrt(s2/sum((x-mean(x)).^2));
    t_slope = beta(2)/se_slope;
    pVals(w) = 2*tcdf(-abs(t_slope),df);
end

% FDR correction (Benjamini–Hochberg)
[~,~,~,adj_pVals] = fdr_bh(pVals,0.05);

% --- Plot results ---

x = winStarts+winSize/2;
xLimPlot = [-0.65 0.1];

figure('Name','Pooled data','Position',[100 100 400 310],'Color','w');
tiledlayout(3,1,'TileSpacing','compact','Padding','compact');

% Correlation coefficient
nexttile
plot(x,rVals,'Color',[0 0 0],'LineStyle','-','Marker','o', ...
    'MarkerFaceColor',[0 0 0],'MarkerEdgeColor','none','MarkerSize',3)
ylabel('r')
xlim(xLimPlot)
ylim padded
grid on
box off
set(gca,'TickDir','none','FontName','Helvetica','FontSize',10, ...
    'LineWidth',1,'XTickLabel',[])

% Explained variance
nexttile
plot(x,R2Vals,'Color',[0.30 0.55 0.80],'LineStyle','-','Marker','o', ...
    'MarkerFaceColor',[0.30 0.55 0.80],'MarkerEdgeColor','none','MarkerSize',3)
ylabel('R^2')
xlim(xLimPlot)
ylim padded
grid on
box off
set(gca,'TickDir','none','FontName','Helvetica','FontSize',9, ...
    'LineWidth',1,'XTickLabel',[])

% FDR-adjusted significance
nexttile
hold on

% FDR-adjusted p-values are conventionally called q-values
qVals = adj_pVals;

% Prevent infinite values if q is numerically zero
qValsPlot = max(qVals,realmin);

% Larger values indicate stronger evidence
negLogQ = -log10(qValsPlot);
qThreshold = -log10(0.05);

% Find contiguous significant regions
sigMask = qVals<0.05;
d = diff([false sigMask false]);
startIdx = find(d==1);
endIdx = find(d==-1)-1;

% Shade significant regions down to the significance threshold
for k = 1:numel(startIdx)
    idx = startIdx(k):endIdx(k);
    fill([x(idx) fliplr(x(idx))], ...
        [negLogQ(idx) qThreshold*ones(1,numel(idx))], ...
        [0.85 0.33 0.31],'FaceAlpha',0.20,'EdgeColor','none')
end

plot(x,negLogQ,'Color',[0.85 0.33 0.31],'LineStyle','-','Marker','o', ...
    'MarkerFaceColor',[0.85 0.33 0.31],'MarkerEdgeColor','none','MarkerSize',3)
yline(qThreshold,'k-','LineWidth',0.8)

ylabel('-log_{10}(p)')
xlabel('Time from stim. onset (s)')
xlim(xLimPlot)

maxNegLogQ = max(negLogQ,[],'omitnan');

if isempty(maxNegLogQ) || isnan(maxNegLogQ)
    maxNegLogQ = 2;
end

ylim([0 max(2,1.1*maxNegLogQ)])

text(max(xlim)-0.01,qThreshold,'p = 0.05', ...
    'VerticalAlignment','bottom','HorizontalAlignment','right','FontSize',9.5)

grid on
box off
set(gca,'TickDir','none','FontName','Helvetica','FontSize',10, ...
    'LineWidth',1,'YMinorGrid','off')

% Figure title
sgtitle([animalSel ' - Correlation of RT and alpha power'], ...
    'Interpreter','none','FontSize',10)

%% save figure as pdf

figName = sprintf('RT_SlidingWinow_AlphaCorr_binned_%s.pdf',animalSel);
figPath = 'figures';  % Figure PDF output directory.
exportgraphics(gcf, fullfile(figPath,figName), 'ContentType','vector')


%% plot the saccade occurence as a function of fixP on

rtfix_raw  = pooltrt.rt_fix;

n_nonNanTrials = sum(~isnan(rtfix_raw));


%%%%%% MANUAL SUB-SELECTION FOR ANIMAL OR SESSION
isSubsel = contains(pooltrt.sessID, 'Candlelight'); % Coal or Candlelight
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
medRT = nanmedian(pooltrt.rt_fix(isNonDuplicate & isSubsel));


offset_ms = pooltrt.offset;  
offset = pooltrt.offset;  
fs = pooltrt.fs;
sta_t   = (-offset:offset) / fs;

nBins = 12;  % <-- choose arbitrary number of bins

% ---- RT range selection (set limits here) ----
rtMin = 0;    % ms
rtMax = medRT;   % ms (was 3000 but Coal seems shorter

rtMax = 3000;

rtSel = rtfix_raw >= rtMin & rtfix_raw <= rtMax;
% ---------------------------------------------

% define percentiles for binning (only from selected RTs)
prcEdges = prctile(rtfix_raw(rtSel & isSubsel), linspace(0,100,nBins+1));
binCenters = (prcEdges(1:end-1) + prcEdges(2:end)) / 2;

% assign each trial to a bin
[~,~,binIdx] = histcounts(rtfix_raw, prcEdges);


colors = cool(nBins);


figure('Name', ['Pooled data'], 'Position', [100 100 1700 400])

clf; 
subplot(1,3,1)

hold on


STA_bins = nan(numel(sta_t),nBins);
legStr = cell(1,nBins);

fromTCol = -0.6;
toTCol = -0.5;
fromICol = find(sta_t>=fromTCol, 1, 'first');
toICol = find(sta_t<toTCol, 1, 'last');
binSTAVal = [];


for b = 1:nBins
    % apply both RT selection and bin selection
    trSel = rtSel & (binIdx==b) & isSubsel;
    nTrials = sum(trSel);
    if nTrials==0, continue; end


% compute mean accross trials for the current RT bin data
STA_bins(:,b) = mean(pooltrt.fullSC(trSel, :), 'omitnan');


    plot(sta_t, STA_bins(:,b), 'Color', colors(b,:), 'LineWidth', 1.5)

    legStr{b} = sprintf('Bin %d (%.0f–%.0f ms, n=%d)', ...
        b, prcEdges(b), prcEdges(b+1), nTrials);

    binSTAVal(b,:) = mean(STA_bins(fromICol:toICol, b));
end

xlabel('Time around fixP on (s)')
ylabel('Saccade occurence')
legend(legStr(~cellfun(@isempty,legStr)), 'Location','west')


grid on
set(gcf,'Color','w')

xlim([-0.65 0.1])


%% Complete RT-alpha figure for both marmosets


animalIDs = {'Coal','Candlelight'};
animalNames = {'Marmoset O','Marmoset A'};

% Manual figure geometry
fig = figure('Name','RT and alpha amplitude','Position',[50 50 1600 780],'Color','w');

panelW = 0.235;
panelH = 0.34;
rowY = [0.57 0.10];

xTrace = 0.055;
xLegend = 0.300;
xRegression = 0.405;
xSlidingPanel = 0.715;

legendW = 0.090;
smallGap = 0.014;
smallH = (panelH-2*smallGap)/3;

xLimTime = [-0.65 0.1];

for iAnimal = 1:2

    animalSel = animalIDs{iAnimal};
    publicationName = animalNames{iAnimal};
    yPanel = rowY(iAnimal);

    rtfix_raw = pooltrt.rt_fix;

    isSubsel = contains(pooltrt.sessID,animalSel) & pooltrt.medXeyepreStim_rel < 0;
    medRT = nanmedian(pooltrt.rt_fix(isNonDuplicate & isSubsel));

    offset_ms = pooltrt.offset;
    offset = pooltrt.offset;
    fs = pooltrt.fs;
    sta_t = (-offset:offset)/fs;

    nBins = 20;

    rtMin = 0;
    rtMax = medRT;
    rtMax = 3000;
    rtSel = rtfix_raw >= rtMin & rtfix_raw <= rtMax;

    prcEdges = prctile(rtfix_raw(rtSel & isSubsel),linspace(0,100,nBins+1));
    binCenters = (prcEdges(1:end-1)+prcEdges(2:end))/2;
    [~,~,binIdx] = histcounts(rtfix_raw,prcEdges);

    colors = cool(nBins);

    STA_bins = nan(numel(sta_t),nBins);
    legStr = cell(1,nBins);
    hTrace = gobjects(1,nBins);

    fromTCol = -0.45;
    toTCol = -0.25;
    fromICol = find(sta_t>=fromTCol,1,'first');
    toICol = find(sta_t<toTCol,1,'last');
    binSTAVal = [];

    % Alpha-amplitude traces
    axTrace = axes('Parent',fig,'Position',[xTrace yPanel panelW panelH]);
    hold(axTrace,'on')

    for b = 1:nBins
        trSel = rtSel & (binIdx==b) & isSubsel;
        nTrials = sum(trSel);
        if nTrials==0, continue; end

        STA_bins(:,b) = mean(pooltrt.lfp_envelope(trSel,:),'omitnan');

        hTrace(b) = plot(axTrace,sta_t,STA_bins(:,b),'Color',colors(b,:), ...
            'LineWidth',1.25);

        rt_med = median(rtfix_raw(trSel),'omitnan')/1000;
        legStr{b} = sprintf('%.2f',rt_med);

        binSTAVal(b,:) = mean(STA_bins(fromICol:toICol,b));
    end

    xlabel(axTrace,'Time from stim. onset (s)')
    ylabel(axTrace,'Alpha amplitude (\muV)')
    title(axTrace,publicationName,'FontWeight','normal')
    xlim(axTrace,xLimTime)
    grid(axTrace,'on')
    box(axTrace,'off')
    set(axTrace,'TickDir','out','FontName','Helvetica','FontSize',10,'LineWidth',0.8)

    yl = ylim(axTrace);
    hPatch = patch(axTrace,[fromTCol toTCol toTCol fromTCol], ...
        [yl(1) yl(1) yl(2) yl(2)],[0.7 0.7 0.7], ...
        'FaceAlpha',0.25,'EdgeColor','none');

    set(get(get(hPatch,'Annotation'),'LegendInformation'),'IconDisplayStyle','off')
    uistack(hPatch,'bottom')

    % Median-RT color-scale legend, manually placed in the wide gap
    validBins = isgraphics(hTrace);
    tracePosition = axTrace.Position;

    lgd = legend(axTrace,hTrace(validBins),legStr(validBins),'Box','off');
    lgd.Units = 'normalized';
    lgd.Position = [xLegend yPanel+0.005 legendW panelH-0.005];
    lgd.FontSize = 6.5;
    lgd.Title.String = 'Median RT of bin (s)';
    lgd.Title.FontSize = 8;

    axTrace.Position = tracePosition;

    % Fixed-window regression
    axRegression = axes('Parent',fig,'Position',[xRegression yPanel panelW panelH]);
    hold(axRegression,'on')

    x = binCenters(:)/1000;
    y = binSTAVal(:);

    X = [ones(size(x)) x];
    beta = X\y;
    yFit_full = X*beta;

    xFit = linspace(min(x),max(x),200)';
    Xfit = [ones(size(xFit)) xFit];
    yFit = Xfit*beta;

    n = numel(x);
    yhat = yFit_full;
    resid = y-yhat;
    s2 = sum(resid.^2)/(n-2);
    C = inv(X'*X);
    se_fit = sqrt(diag(Xfit*C*Xfit')*s2);
    tval = tinv(0.975,n-2);
    yCI = [yFit-tval*se_fit yFit+tval*se_fit];

    fill(axRegression,[xFit; flipud(xFit)], ...
        [yCI(:,1); flipud(yCI(:,2))],[0.5 0.5 0.5], ...
        'FaceAlpha',0.25,'EdgeColor','none')

    plot(axRegression,xFit,yFit,'Color',[0.35 0.35 0.35],'LineWidth',1.5)

    scatter(axRegression,binCenters/1000,binSTAVal,22,'o', ...
        'MarkerFaceColor','k','MarkerEdgeColor','k')

    SSres = sum(resid.^2);
    SStot = sum((y-mean(y)).^2);
    R2 = 1-SSres/SStot;
    r = corr(x,y,'rows','complete');

    se_slope = sqrt(s2/sum((x-mean(x)).^2));
    t_slope = beta(2)/se_slope;
    p = 2*tcdf(-abs(t_slope),n-2);

    txt = {sprintf('r = %.2f',r), ...
        sprintf('R^2 = %.2f',R2), ...
        sprintf('p = %.3g',p)};

    text(axRegression,0.97,0.06,txt,'Units','normalized', ...
        'HorizontalAlignment','right','VerticalAlignment','bottom','FontSize',8)

    xlabel(axRegression,'Reaction time (s)')
    ylabel(axRegression,'Alpha amplitude (\muV)')
    title(axRegression,publicationName,'FontWeight','normal')
    axis(axRegression,'padded')
    grid(axRegression,'off')
    box(axRegression,'off')
    set(axRegression,'TickDir','out','FontName','Helvetica','FontSize',10,'LineWidth',0.8)

    % Sliding-window correlation analysis
    winSize = 0.01;
    step = 0.01;
    winStarts = -0.65:step:(0.10-winSize);
    nWins = numel(winStarts);

    rVals = nan(1,nWins);
    R2Vals = nan(1,nWins);
    pVals = nan(1,nWins);

    for w = 1:nWins
        fromT = winStarts(w);
        toT = fromT+winSize;
        fromI = find(sta_t>=fromT,1,'first');
        toI = find(sta_t<toT,1,'last');
        if isempty(fromI) || isempty(toI), continue; end

        binSTAVal_win = squeeze(mean(STA_bins(fromI:toI,:),1));
        x = binCenters(:)/1000;
        y = binSTAVal_win(:);
        if all(isnan(y)), continue; end

        X = [ones(size(x)) x];
        beta = X\y;
        yhat = X*beta;
        resid = y-yhat;
        SSres = sum(resid.^2);
        SStot = sum((y-mean(y)).^2);
        R2Vals(w) = 1-SSres/SStot;
        rVals(w) = corr(x,y,'rows','complete');

        n = numel(x);
        df = n-2;
        s2 = SSres/df;
        se_slope = sqrt(s2/sum((x-mean(x)).^2));
        t_slope = beta(2)/se_slope;
        pVals(w) = 2*tcdf(-abs(t_slope),df);
    end

    [~,~,~,adj_pVals] = fdr_bh(pVals,0.05);

    xWin = winStarts+winSize/2;

yBottom = yPanel;
yMiddle = yPanel+smallH+smallGap;
yTop = yPanel+2*(smallH+smallGap);

axR = axes('Parent',fig,'Position',[xSlidingPanel yTop panelW smallH]);
plot(axR,xWin,rVals,'Color',[0 0 0],'LineStyle','-', ...
    'Marker','o','MarkerFaceColor',[0 0 0], ...
    'MarkerEdgeColor','none','MarkerSize',2.5)

ylabel(axR,'r')
title(axR,publicationName,'FontWeight','normal')
xlim(axR,xLimTime)
ylim(axR,'padded')
grid(axR,'on')
box(axR,'off')
set(axR,'TickDir','none','FontName','Helvetica','FontSize',8, ...
    'LineWidth',0.8,'XTickLabel',[])

axR2 = axes('Parent',fig,'Position',[xSlidingPanel yMiddle panelW smallH]);
plot(axR2,xWin,R2Vals,'Color',[0.30 0.55 0.80], ...
    'LineStyle','-','Marker','o', ...
    'MarkerFaceColor',[0.30 0.55 0.80], ...
    'MarkerEdgeColor','none','MarkerSize',2.5)

ylabel(axR2,'R^2')
xlim(axR2,xLimTime)
ylim(axR2,'padded')
grid(axR2,'on')
box(axR2,'off')
set(axR2,'TickDir','none','FontName','Helvetica','FontSize',8, ...
    'LineWidth',0.8,'XTickLabel',[])

axP = axes('Parent',fig,'Position',[xSlidingPanel yBottom panelW smallH]);
hold(axP,'on')

pPlot = adj_pVals;
pPlotSafe = max(pPlot,realmin);
negLogP = -log10(pPlotSafe);
pThreshold = -log10(0.05);

sigMask = pPlot<0.05;
d = diff([false sigMask false]);
startIdx = find(d==1);
endIdx = find(d==-1)-1;

for k = 1:numel(startIdx)
    idx = startIdx(k):endIdx(k);
    fill(axP,[xWin(idx) fliplr(xWin(idx))], ...
        [negLogP(idx) pThreshold*ones(1,numel(idx))], ...
        [0.85 0.33 0.31],'FaceAlpha',0.20,'EdgeColor','none')
end

plot(axP,xWin,negLogP,'Color',[0.85 0.33 0.31], ...
    'LineStyle','-','Marker','o', ...
    'MarkerFaceColor',[0.85 0.33 0.31], ...
    'MarkerEdgeColor','none','MarkerSize',2.5)

yline(axP,pThreshold,'k--','LineWidth',0.8)

maxNegLogP = max(negLogP,[],'omitnan');
if isempty(maxNegLogP) || isnan(maxNegLogP)
    maxNegLogP = 2;
end

ylabel(axP,'-log_{10}(p)')
xlabel(axP,'Time from stim. onset (s)')
xlim(axP,xLimTime)
ylim(axP,[0 max(2,1.1*maxNegLogP)])

text(axP,xLimTime(2)-0.01,pThreshold,'p = 0.05', ...
    'HorizontalAlignment','right','VerticalAlignment','bottom','FontSize',7)

grid(axP,'on')
box(axP,'off')
set(axP,'TickDir','none','FontName','Helvetica','FontSize',8, ...
    'LineWidth',0.8,'YMinorGrid','off')
end


%%

% Supplementary figure: RT-alpha correlation across different maximum RT cutoffs

animalIDs = {'Coal','Candlelight'};
animalNames = {'Marmoset O','Marmoset A'};

rtCutoffs_s = 0.5:0.5:4;
nCutoffs = numel(rtCutoffs_s);
nCols = 4;
nRowsPerAnimal = 2;
nBins = 20;

fromTCol = -0.45;
toTCol = -0.25;

rtfix_raw = pooltrt.rt_fix;
offset = pooltrt.offset;
fs = pooltrt.fs;
sta_t = (-offset:offset)/fs;

fromICol = find(sta_t>=fromTCol,1,'first');
toICol = find(sta_t<toTCol,1,'last');

fig = figure('Name','RT cutoff control','Position',[80 40 1200 1000],'Color','w');
tl = tiledlayout(4,nCols,'TileSpacing','compact','Padding','compact');

suppStats = struct();

for iAnimal = 1:2

    animalSel = animalIDs{iAnimal};
    publicationName = animalNames{iAnimal};

    isSubsel = contains(pooltrt.sessID,animalSel) & pooltrt.medXeyepreStim_rel < 0;

    for iCutoff = 1:nCutoffs

        rtMax_s = rtCutoffs_s(iCutoff);
        rtMax = rtMax_s*1000;

        rtMin = 0;
        rtSel = rtfix_raw>=rtMin & rtfix_raw<=rtMax;

        prcEdges = prctile(rtfix_raw(rtSel & isSubsel),linspace(0,100,nBins+1));
        binCenters = (prcEdges(1:end-1)+prcEdges(2:end))/2;
        [~,~,binIdx] = histcounts(rtfix_raw,prcEdges);

        STA_bins = nan(numel(sta_t),nBins);
        binSTAVal = nan(1,nBins);

        for b = 1:nBins
            trSel = rtSel & (binIdx==b) & isSubsel;
            if ~any(trSel), continue; end

            STA_bins(:,b) = mean(pooltrt.lfp_envelope(trSel,:),'omitnan');
            binSTAVal(b) = mean(STA_bins(fromICol:toICol,b),'omitnan');
        end

        x = binCenters(:)/1000;
        y = binSTAVal(:);

        valid = ~isnan(x) & ~isnan(y);
        x = x(valid);
        y = y(valid);

        X = [ones(size(x)) x];
        beta = X\y;
        yhat = X*beta;
        resid = y-yhat;

        xFit = linspace(min(x),max(x),200)';
        Xfit = [ones(size(xFit)) xFit];
        yFit = Xfit*beta;

        n = numel(x);
        s2 = sum(resid.^2)/(n-2);
        C = inv(X'*X);
        se_fit = sqrt(diag(Xfit*C*Xfit')*s2);
        tval = tinv(0.975,n-2);
        yCI = [yFit-tval*se_fit yFit+tval*se_fit];

        SSres = sum(resid.^2);
        SStot = sum((y-mean(y)).^2);
        R2 = 1-SSres/SStot;
        r = corr(x,y,'rows','complete');

        se_slope = sqrt(s2/sum((x-mean(x)).^2));
        t_slope = beta(2)/se_slope;
        p = 2*tcdf(-abs(t_slope),n-2);

        rowWithinAnimal = ceil(iCutoff/nCols);
        col = mod(iCutoff-1,nCols)+1;
        globalRow = (iAnimal-1)*nRowsPerAnimal + rowWithinAnimal;
        tileIdx = (globalRow-1)*nCols + col;

        ax = nexttile(tileIdx);
        hold(ax,'on')

        fill(ax,[xFit; flipud(xFit)],[yCI(:,1); flipud(yCI(:,2))], ...
            [0.5 0.5 0.5],'FaceAlpha',0.25,'EdgeColor','none')

        plot(ax,xFit,yFit,'Color',[0.35 0.35 0.35],'LineWidth',1.5)
        scatter(ax,x,y,20,'o','MarkerFaceColor','k','MarkerEdgeColor','k')

        txt = {sprintf('r = %.2f',r), ...
            sprintf('R^2 = %.2f',R2), ...
            sprintf('p = %.3g',p)};

        text(ax,0.97,0.05,txt,'Units','normalized', ...
            'HorizontalAlignment','right','VerticalAlignment','bottom','FontSize',7)

        xlim(ax,[0 rtMax_s])
        box(ax,'off')
        grid(ax,'off')
        set(ax,'TickDir','out','FontName','Helvetica','FontSize',9,'LineWidth',0.8)

        title(ax,sprintf('RT \\leq %.1f s',rtMax_s),'FontWeight','normal')

        if col==1
            ylabel(ax,{publicationName;'Alpha amplitude (\muV)'})
        else
            ylabel(ax,'')
        end

        xlabel(ax,'Reaction time (s)')

        suppStats(iAnimal,iCutoff).animal = publicationName;
        suppStats(iAnimal,iCutoff).rtCutoff_s = rtMax_s;
        suppStats(iAnimal,iCutoff).r = r;
        suppStats(iAnimal,iCutoff).R2 = R2;
        suppStats(iAnimal,iCutoff).p = p;
        suppStats(iAnimal,iCutoff).nBins = n;
        suppStats(iAnimal,iCutoff).nTrials = sum(rtSel & isSubsel);
    end
end

title(tl,sprintf('RT-alpha correlation across maximum RT cutoffs (analysis window %.2f to %.2f s)', ...
    fromTCol,toTCol),'FontWeight','normal','FontSize',11)


%% save fig
figName = 'RT_AlphaCorr_RTcutoff_control.pdf';
figPath = 'figures';  % Figure PDF output directory.
exportgraphics(fig,fullfile(figPath,figName),'ContentType','vector')
