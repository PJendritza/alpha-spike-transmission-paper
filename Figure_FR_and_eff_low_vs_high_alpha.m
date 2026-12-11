% Figure code to produce the firing rate and efficacy differences for low vs. high alpha epochs

% P. Jendritza, July 2026

sessIDlist = getSessionListPaper(); % get the sessions included in the paper

poolConDiff = struct();

poolConDiff.sessID           = {};
poolConDiff.rndSessNum       = [];
poolConDiff.nPairs           = [];

poolConDiff.peakDiff_shiftPred   = [];
poolConDiff.peakDiff_mediPred    = [];
poolConDiff.maxpeakDiff_shiftPred = [];
poolConDiff.maxpeakDiff_mediPred  = [];

poolConDiff.peakXcorr_high_mediPred_c = [];
poolConDiff.peakXcorr_low_mediPred_c = [];

poolConDiff.isExcitatoryCon = [];
poolConDiff.isInhibitoryCon = [];

poolConDiff.thisUID_source = [];
poolConDiff.thisUID_target = [];
poolConDiff.thisPk_ms      = [];

    poolConDiff.fr_source_low     = [];
    poolConDiff.fr_source_high     = [];
    poolConDiff.fr_target_low     = [];
    poolConDiff.fr_target_high     = [];

 poolConDiff.fr_suaAll_low     = [];
 poolConDiff.fr_suaAll_high     = [];
    
 poolConDiff.fr_muaAll_low     = [];
 poolConDiff.fr_muaAll_high     = [];

    poolConDiff.nMUAs         = [];
    poolConDiff.nSUAs         = [];

    poolConDiff.sessID_muas        = [];
    poolConDiff.sessID_suas       = [];

    poolConDiff.muaAll_thisCluID    = [];
    poolConDiff.suaAll_thisCluID    = [];

       poolConDiff.nSpks_source_high_eq    = [];
  
poolConDiff.nSpks_source_low   = []; 
poolConDiff.nSpks_source_high   = []; 
poolConDiff.nSpks_target_low    = [];
poolConDiff.nSpks_target_high    = [];


% Select dataset type
dataSelection = '_CONDIFF_struct';

% '_CONDIFF_struct'                %     Normal analysis
% '_CONDIFF_EQ_struct'             %     Source spike-count matched between low- and high-alpha conditions
% '_CONDIFF_EQ_PREPOST_struct'     %     Source and target spike-count matched between low- and high-alpha conditions
% '_CONDIFF_SPONT10MIN_struct'     %     Analysis restricted to the last 10 min of spontaneous activity
% '_CONDIFF_EQ_SPONT10MIN_struct'  %     Last 10 min of spontaneous activity with source spike-count matching

switch dataSelection
    case '_CONDIFF_struct'
        fileSuffix = '_CONDIFF_struct.mat';

    case '_CONDIFF_SPONT10MIN_struct'
        fileSuffix = '_CONDIFF_SPONT10MIN_struct.mat';

    case '_CONDIFF_EQ_struct'
        fileSuffix = '_CONDIFF_EQ_struct.mat';

    case '_CONDIFF_EQ_SPONT10MIN_struct'
        fileSuffix = '_CONDIFF_EQ_SPONT10MIN_struct.mat';

    case '_CONDIFF_EQ_PREPOST_struct'
        fileSuffix = '_CONDIFF_EQ_PREPOST_struct.mat';

    case '_CONDIFF_EQ_PREPOST_SPONT10MIN_struct'
        fileSuffix = '_CONDIFF_EQ_PREPOST_SPONT10MIN_struct.mat';

    otherwise
        error('Unknown dataSelection: %s',dataSelection)
end

for iSess = 1:numel(sessIDlist)

    sessID = sessIDlist{iSess};
    disp(sessID)

    cfg = getConfig(sessID,'CSDflashTask_01');
    fileName = [cfg.sessionID fileSuffix];

    baseDir  = fullfile(cfg.codeDir,'statistics','output');
    fulfFile = fullfile(baseDir,cfg.sessionID,fileName);

    if ~isfile(fulfFile)
        warning('Missing: %s',fulfFile);
        continue
    end

    load(fulfFile,'condiff');

    % Pool firing-rate data from ALL sessions, independent of whether
    % the session contains any detected cross-correlation connections
    frFields = {'muaAll_thisCluID','suaAll_thisCluID', ...
                'fr_muaAll_low','fr_muaAll_high', ...
                'fr_suaAll_low','fr_suaAll_high'};

    hasFRdata = all(isfield(condiff,frFields));

    if hasFRdata

        nMUAs = numel(condiff.muaAll_thisCluID);
        nSUAs = numel(condiff.suaAll_thisCluID);

        poolConDiff.nMUAs = [poolConDiff.nMUAs; nMUAs];
        poolConDiff.nSUAs = [poolConDiff.nSUAs; nSUAs];

        poolConDiff.sessID_muas = [poolConDiff.sessID_muas; repmat({sessID},nMUAs,1)];
        poolConDiff.sessID_suas = [poolConDiff.sessID_suas; repmat({sessID},nSUAs,1)];

        poolConDiff.muaAll_thisCluID = [poolConDiff.muaAll_thisCluID; condiff.muaAll_thisCluID(:)];
        poolConDiff.suaAll_thisCluID = [poolConDiff.suaAll_thisCluID; condiff.suaAll_thisCluID(:)];

        poolConDiff.fr_muaAll_low  = [poolConDiff.fr_muaAll_low;  condiff.fr_muaAll_low(:)];
        poolConDiff.fr_muaAll_high = [poolConDiff.fr_muaAll_high; condiff.fr_muaAll_high(:)];

        poolConDiff.fr_suaAll_low  = [poolConDiff.fr_suaAll_low;  condiff.fr_suaAll_low(:)];
        poolConDiff.fr_suaAll_high = [poolConDiff.fr_suaAll_high; condiff.fr_suaAll_high(:)];

    else
        warning('Missing firing-rate fields in %s',sessID);
    end

    % From here onward, only pool connection-specific data
    if ~isfield(condiff,'nPairs') || condiff.nPairs==0
        fprintf('No connections in %s; firing-rate data retained\n',sessID);
        continue
    end

    if ~isfield(condiff,'uniqueUIDs') || isempty(condiff.uniqueUIDs)
        fprintf('No valid connection UIDs in %s; firing-rate data retained\n',sessID);
        continue
    end

    nPairs = condiff.nPairs;

    poolConDiff.sessID     = [poolConDiff.sessID; repmat({sessID},nPairs,1)];
    poolConDiff.rndSessNum = [poolConDiff.rndSessNum; repmat(condiff.rndSessNum,nPairs,1)];
    poolConDiff.nPairs     = [poolConDiff.nPairs; nPairs];

    poolConDiff.peakDiff_mediPred = [poolConDiff.peakDiff_mediPred; condiff.peakDiff_mediPred(:)];

    poolConDiff.peakXcorr_high_mediPred_c = ...
        [poolConDiff.peakXcorr_high_mediPred_c; condiff.peakXcorr_high_mediPred_c(:)];

    poolConDiff.peakXcorr_low_mediPred_c = ...
        [poolConDiff.peakXcorr_low_mediPred_c; condiff.peakXcorr_low_mediPred_c(:)];

    poolConDiff.isExcitatoryCon = ...
        [poolConDiff.isExcitatoryCon; condiff.isExcitatoryCon(:)];

    poolConDiff.isInhibitoryCon = ...
        [poolConDiff.isInhibitoryCon; condiff.isInhibitoryCon(:)];

    poolConDiff.thisUID_source = ...
        [poolConDiff.thisUID_source; condiff.thisUID_source(:)];

    poolConDiff.thisUID_target = ...
        [poolConDiff.thisUID_target; condiff.thisUID_target(:)];

    poolConDiff.thisPk_ms = ...
        [poolConDiff.thisPk_ms; condiff.thisPk_ms(:)];

    poolConDiff.fr_source_low = ...
        [poolConDiff.fr_source_low; condiff.fr_source_low(:)];

    poolConDiff.fr_source_high = ...
        [poolConDiff.fr_source_high; condiff.fr_source_high(:)];

    poolConDiff.fr_target_low = ...
        [poolConDiff.fr_target_low; condiff.fr_target_low(:)];

    poolConDiff.fr_target_high = ...
        [poolConDiff.fr_target_high; condiff.fr_target_high(:)];

    poolConDiff.nSpks_source_low = ...
        [poolConDiff.nSpks_source_low; condiff.nSpks_source_low(:)];

    poolConDiff.nSpks_source_high = ...
        [poolConDiff.nSpks_source_high; condiff.nSpks_source_high(:)];

    poolConDiff.nSpks_target_low = ...
        [poolConDiff.nSpks_target_low; condiff.nSpks_target_low(:)];

    poolConDiff.nSpks_target_high = ...
        [poolConDiff.nSpks_target_high; condiff.nSpks_target_high(:)];

end


% get the unique IDs for each neuron
npairs = numel(poolConDiff.isExcitatoryCon);
for ip = 1:npairs
poolConDiff.uniqueUID_source{ip} = [poolConDiff.sessID{ip} '_' num2str(poolConDiff.thisUID_source(ip))]; 
poolConDiff.uniqueUID_target{ip} = [poolConDiff.sessID{ip} '_' num2str(poolConDiff.thisUID_target(ip))]; 
end


%% Optional saving/loading of pooled data
% Fig. 3 now uses the mean within +/-1 ms of the full-session CCG peak.
% To use the newly pooled means, run from the top with loadPoolData = false.
% Existing max-based pool files still contain the old values.
savePoolData = false;
loadPoolData = true;


dataSelections = { ...
     '_CONDIFF_struct'%, ...
    % '_CONDIFF_EQ_struct', ...
    % '_CONDIFF_EQ_PREPOST_struct', ...
    %'_CONDIFF_SPONT10MIN_struct' ,...
    % '_CONDIFF_EQ_SPONT10MIN_struct', ...
   % '_CONDIFF_EQ_PREPOST_SPONT10MIN_struct',...
    };

% Configure locations for prepared data and recordings.
if ispc 
    cfg.monkeyDataDir = fullfile('data', 'recordings');  % Recording root in the configuration structure.
    cfg.codeDir = fullfile('data', 'prepared');  % Root containing statistics/pooldata.
elseif isunix 
    cfg.monkeyDataDir = fullfile('data', 'recordings');  % Recording root in the configuration structure.
    cfg.codeDir = fullfile('data', 'prepared');  % Root containing statistics/pooldata.
else 
    error('Could not identify operating system.') 
end

for iData = 1:numel(dataSelections)

    dataSelection = dataSelections{iData};

    fprintf('\n========================================\n')
    fprintf('Running: %s\n',dataSelection)
    fprintf('========================================\n')

    baseDirPool = fullfile(cfg.codeDir,'statistics','pooldata');
    poolFile = fullfile(baseDirPool,['poolData' dataSelection '.mat']);

    if savePoolData
        save(poolFile,'poolConDiff','-v7.3')
        disp(['Saved to ' poolFile])
    end

if loadPoolData
    % Search the optional fallback directory for the same pooled filename.
    if ~isfile(poolFile)
        localPoolDir = fullfile('data', 'pool-fallback');  % Optional mirror of the prepared CONDIFF pools.
        localPoolFile = fullfile(localPoolDir, ...
            ['poolData' dataSelection '.mat']);

        if ~isfile(localPoolFile)
            error('Pooled data not found at either location:\n%s\n%s', ...
                poolFile, localPoolFile);
        end

        poolFile = localPoolFile;
    end

    load(poolFile,'poolConDiff')
    disp(['Loaded ' poolFile])
end


% Count each neuron once when summarizing firing rates.

% Get the indices of the unique neurons in the pairs data
ids_s = poolConDiff.uniqueUID_source;
ids_t = poolConDiff.uniqueUID_target;

[~, firstIdx_s] = unique(ids_s,'stable');
[~, firstIdx_t] = unique(ids_t,'stable');

uniqSel_s = ismember(1:numel(ids_s), firstIdx_s)';
uniqSel_t = ismember(1:numel(ids_t), firstIdx_t)';


isExcitatoryCon = poolConDiff.isExcitatoryCon == 1; % select only excitatory

eff_low = poolConDiff.peakXcorr_low_mediPred_c(isExcitatoryCon);
eff_high = poolConDiff.peakXcorr_high_mediPred_c(isExcitatoryCon);


% MEDIAN efficacy comparison (session-clustered signed-rank stats)

% ---------- Select data ----------
isExc = poolConDiff.isExcitatoryCon == 1;

eff_low  = poolConDiff.peakXcorr_low_mediPred_c(isExc);
eff_high = poolConDiff.peakXcorr_high_mediPred_c(isExc);
sessID   = poolConDiff.sessID(isExc);

frThres = 0.0;
minSourceSpikes = 10;

maskIsLowFR = poolConDiff.fr_source_high(isExc) < frThres | ...
              poolConDiff.fr_source_low(isExc)  < frThres | ...
              poolConDiff.fr_target_high(isExc) < frThres | ...
              poolConDiff.fr_target_low(isExc)  < frThres | ...
              poolConDiff.nSpks_source_low(isExc) < minSourceSpikes | ...
              poolConDiff.nSpks_source_high(isExc) < minSourceSpikes;

mask = ~isnan(eff_low) & ~isnan(eff_high) & ~maskIsLowFR & ~cellfun(@isempty,sessID);

el = eff_low(mask);
eh = eff_high(mask);
sessID = sessID(mask);
nPairs = numel(el);

% Fig. 3 uses pooled SUA counts verified against the saved screening matrices.
if strcmp(dataSelection, '_CONDIFF_struct') && isfield(poolConDiff, 'sessID_suas')
    [suaPenetrationIDs, ~, suaPenetrationIndex] = unique(poolConDiff.sessID_suas(:));
    paperPenetrationIDs = getSessionListPaper();
    if isequal(suaPenetrationIDs, sort(paperPenetrationIDs(:)))
        nSUAByPenetration = accumarray(suaPenetrationIndex, 1);
        nScreenedPairs = sum(nSUAByPenetration .* (nSUAByPenetration - 1));
        retainedText = regexprep(sprintf('%d', nPairs), '(\d)(?=(\d{3})+$)', '$1,');
        screenedText = regexprep(sprintf('%d', nScreenedPairs), '(\d)(?=(\d{3})+$)', '$1,');
        fprintf(['Fig. 3 efficacy: %s of %s directed pairs retained (%.2f%%) ' ...
                 'across %d probe penetrations.\n'], ...
            retainedText, screenedText, 100 * nPairs / nScreenedPairs, numel(suaPenetrationIDs));
    else
        warning('Fig. 3 screening summary requires pooled SUA counts for every paper penetration.');
    end
end

fprintf('Connections in Marmoset A: %d\n', ...
    sum(contains(sessID, 'Candlelight')));
fprintf('Connections in Marmoset O: %d\n', ...
    sum(contains(sessID, 'Coal')));


[uniqSess,~,sessIdx] = unique(sessID,'stable');
nSess = numel(uniqSess);

% ---------- Group medians for visualization ----------
median_high = median(eh);
median_low  = median(el);

% ---------- Session-clustered paired signed-rank permutation ----------
diff_all = eh - el;

% Signed-rank statistic uses nonzero paired differences
nonZero = diff_all ~= 0;
diff_nz = diff_all(nonZero);
sessIdx_nz = sessIdx(nonZero);

% Rank absolute paired differences; tiedrank gives mid-ranks for ties
rankAbs = tiedrank(abs(diff_nz));
signedRanks = sign(diff_nz).*rankAbs;

% Sum signed ranks within each recording session
sessRankSum = accumarray(sessIdx_nz,signedRanks,[nSess 1],@sum,0);

% Observed signed-rank statistic
obs_stat = sum(sessRankSum);

% Randomly reverse the sign of entire sessions
B = 10000;
perm_stats = zeros(B,1);

rng(1) % fixed seed specifically for permutation test

for b = 1:B
    flips = (rand(nSess,1) > 0.5)*2 - 1;
    perm_stats(b) = sum(sessRankSum.*flips);
end

% Two-sided permutation p-value
extremeCount = sum(abs(perm_stats) >= abs(obs_stat));
p_perm = (extremeCount + 1)/(B + 1);
% Use the same p-value notation in figures and console summaries.
p_value_text = sprintf('%.3g',p_perm);
if extremeCount == 0
    p_str = ['p_{perm} \leq ' p_value_text];
    p_console = ['p ' char(8804) ' ' p_value_text];
else
    p_str = ['p_{perm} = ' p_value_text];
    p_console = ['p = ' p_value_text];
end

% Report population medians and their relative change
fprintf(['Efficacy: %d connections; low = %.6g; high = %.6g; ' ...
    'increase in median = %.2f%%; session-clustered signed-rank permutation %s\n'], ...
    nPairs, median_low, median_high, ...
    100*(median_high/median_low - 1), p_console);


ci_stat_perm = prctile(perm_stats,[2.5 97.5]);

% ---------- Bootstrap group medians for visualization ----------
nBootG = 10000;

rng(2) % separate fixed seed specifically for bootstrap

boot_high = bootstrp(nBootG,@median,eh);
boot_low  = bootstrp(nBootG,@median,el);

ci_high = prctile(boot_high,[2.5 97.5]);
ci_low  = prctile(boot_low,[2.5 97.5]);

% ---------- Plot ----------
figure('Color','w','Position',[800 640 1120 350]);
tiledlayout(1,3,'TileSpacing','compact','Padding','compact')

col_high = [0.90 0.35 0.30];
col_low  = [0.35 0.65 0.85];
dotSize = 6;

% (1) Pairwise scatter
nexttile; hold on

mn = min([el; eh]);
mx = max([el; eh]);

lims = [mn mx];

scatter(el,eh,dotSize,[0.1 0.1 0.1],'filled', ...
    'MarkerFaceAlpha',0.45,'MarkerEdgeColor','none')

plot(lims,lims,'r--','LineWidth',1.2)

xlim(lims)
ylim(lims)

xlabel('Low \alpha efficacy')
ylabel('High \alpha efficacy')

axis square
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

txt = sprintf('\\bullet Exc. connections (n = %d)\n%s',nPairs,p_str);

text(0.05*mx,0.95*mx,txt,'Interpreter','tex','VerticalAlignment','top', ...
    'FontSize',9,'FontName','Arial');

% (2) Group medians
nexttile; hold on

xvals = [1 1.7];
width = 0.28;

[ksf_h,ksx_h] = ksdensity(boot_high);
ksf_h = ksf_h./max(ksf_h)*width;

[ksf_l,ksx_l] = ksdensity(boot_low);
ksf_l = ksf_l./max(ksf_l)*width;

fill([xvals(1) xvals(1)+ksf_h xvals(1)], ...
    [ksx_h(1) ksx_h ksx_h(end)],col_high,'FaceAlpha',0.7,'EdgeColor','none');

fill([xvals(2) xvals(2)+ksf_l xvals(2)], ...
    [ksx_l(1) ksx_l ksx_l(end)],col_low,'FaceAlpha',0.7,'EdgeColor','none');

errorbar(xvals(1),median_high,median_high-ci_high(1),ci_high(2)-median_high, ...
    'ko','MarkerFaceColor',col_high,'LineWidth',1.3,'CapSize',0)

errorbar(xvals(2),median_low,median_low-ci_low(1),ci_low(2)-median_low, ...
    'ko','MarkerFaceColor',col_low,'LineWidth',1.3,'CapSize',0)

set(gca,'XTick',xvals,'XTickLabel',{'High \alpha','Low \alpha'}, ...
    'TickLabelInterpreter','tex')
ylabel('Median efficacy')

xlim(xvals+[-0.35 0.45])
ylim tight

axis square
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% (3) Session-clustered signed-rank permutation distribution
nexttile; hold on

histogram(perm_stats,40,'FaceColor',[0.4 0.4 0.4], ...
    'EdgeColor','none','FaceAlpha',0.6);

% Two-tailed observed thresholds
xline(abs(obs_stat),'r-','LineWidth',1.5)
xline(-abs(obs_stat),'r--','LineWidth',1.5)

% Central 95% of permutation distribution
xline(ci_stat_perm,'k--','LineWidth',1.2)
xline(0,'k:','LineWidth',1.0)

xlabel('Clustered signed-rank statistic')
ylabel('Permutation count')

axis square
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

xlim padded

yl = ylim;
p_str2 = sprintf('Observed |T|\n%s',p_str);

text(abs(obs_stat) + 0.01*range(xlim),0.90*yl(2),p_str2, ...
    'Color','r','FontSize',9,'FontWeight','bold', ...
    'HorizontalAlignment','left','VerticalAlignment','middle', ...
    'Interpreter','tex');

sgtitle(dataSelection,'Interpreter','none')

% save figure as pdf

dataTag = regexprep(dataSelection,'^_','');

figName = sprintf('Efficay_low_vs_high_%s.pdf',dataTag);
figPath = 'figures';  % Figure PDF output directory.


drawnow

end


%% Firing rate comparison – MUA and SUA (High α vs Low α, session-clustered stats)
% Tests whether firing rates differ between high- and low-alpha epochs,
% while accounting for session-level dependence.

% --- Select and align MUA data ---
fr_low  = poolConDiff.fr_muaAll_low(:);
fr_high = poolConDiff.fr_muaAll_high(:);
sessID  = poolConDiff.sessID_muas(:);

frThreshMUA = 0;

maskIsLowFR_mua = fr_low < frThreshMUA | fr_high < frThreshMUA;

mask = ~isnan(fr_low) & ~isnan(fr_high) & ~cellfun(@isempty,sessID) & ~maskIsLowFR_mua;

fr_low  = fr_low(mask);
fr_high = fr_high(mask);
sessID  = sessID(mask);

[uniqSess,~,sessIdx] = unique(sessID,'stable');
nSess = numel(uniqSess);

% --- Paired differences per unit ---
diff_all = fr_high - fr_low;

% Observed statistic: mean paired firing-rate difference
obs_diff = mean(diff_all);

% --- Session-wise sign-flip permutation ---
B = 10000;
perm_diffs = zeros(B,1);

rng(1) % fixed seed specifically for permutation test

for b = 1:B
    flips = (rand(nSess,1) > 0.5)*2 - 1;
    perm_diffs(b) = mean(diff_all .* flips(sessIdx));
end

% Two-sided permutation p-value
extremeCount = sum(abs(perm_diffs) >= abs(obs_diff));
p_perm = (extremeCount + 1)/(B + 1);
% Use the same p-value notation in figures and console summaries.
p_value_text = sprintf('%.3g',p_perm);
if extremeCount == 0
    p_str = ['p_{perm} \leq ' p_value_text];
    p_console = ['p ' char(8804) ' ' p_value_text];
else
    p_str = ['p_{perm} = ' p_value_text];
    p_console = ['p = ' p_value_text];
end

ci_diff_perm = prctile(perm_diffs,[2.5 97.5]);

% --- Group means for visualization ---
mean_high = mean(fr_high);
mean_low  = mean(fr_low);

% Report population means and their relative change
fprintf(['Firing rate: %d units; low = %.6g spikes/s; high = %.6g spikes/s; ' ...
    'decrease in mean = %.2f%%; session-clustered sign-flip permutation %s\n'], ...
    numel(fr_low), mean_low, mean_high, ...
    100*(1 - mean_high/mean_low), p_console);


nBootG = 10000;

rng(2) % separate fixed seed specifically for bootstrap visualization

boot_high = bootstrp(nBootG,@mean,fr_high);
boot_low  = bootstrp(nBootG,@mean,fr_low);

ci_high = prctile(boot_high,[2.5 97.5]);
ci_low  = prctile(boot_low,[2.5 97.5]);

% --- Plot ---
figure('Color','w','Position',[800 640 1120 350]);
tiledlayout(1,3,'TileSpacing','compact','Padding','compact')

dotSize = 8;
col_high = [0.90 0.35 0.30];
col_low  = [0.35 0.65 0.85];

% (1) Paired scatter plot (MUA black; SUA purple overlay)
nexttile; hold on

scatter(fr_low,fr_high,dotSize,[0.1 0.1 0.1],'filled', ...
    'MarkerFaceAlpha',0.5,'MarkerEdgeColor','none')

% --- Overlay SUAs ---
fr_low_sua  = poolConDiff.fr_suaAll_low(:);
fr_high_sua = poolConDiff.fr_suaAll_high(:);

frThreshSUA = 0.0;

maskIsLowFR_sua = fr_low_sua < frThreshSUA | fr_high_sua < frThreshSUA;
mask_sua = ~isnan(fr_low_sua) & ~isnan(fr_high_sua) & ~maskIsLowFR_sua;

scatter(fr_low_sua(mask_sua),fr_high_sua(mask_sua), ...
    dotSize,[0.55 0.25 0.75],'filled','MarkerFaceAlpha',0.45)

% --- Diagonal reference ---
maxFR = max([fr_low; fr_high; fr_low_sua(mask_sua); fr_high_sua(mask_sua)]);
plot([0 maxFR],[0 maxFR],'r--','LineWidth',1.2)

xlabel('Low \alpha firing rate (spks/s)')
ylabel('High \alpha firing rate (spks/s)')

axis equal
axis square
xlim([0 maxFR])
ylim([0 maxFR])

set(gca,'TickDir','out','FontName','Arial','FontSize',10,'LineWidth',1.2,'Box','off')

xTxt = 0.05*maxFR;
yTxt = 0.90*maxFR;
dy   = 0.065*maxFR;

scatter(xTxt,yTxt,18,[0.1 0.1 0.1],'filled')
text(xTxt + 0.035*maxFR,yTxt, ...
    sprintf('All units (n = %d)',numel(fr_low)), ...
    'FontSize',9,'VerticalAlignment','middle');

scatter(xTxt,yTxt-dy,18,[0.55 0.25 0.75],'filled')
text(xTxt + 0.035*maxFR,yTxt-dy, ...
    sprintf('Single units (n = %d)',sum(mask_sua)), ...
    'FontSize',9,'VerticalAlignment','middle');

text(xTxt,yTxt-2*dy,p_str, ...
    'Interpreter','tex','FontSize',9, ...
    'VerticalAlignment','middle');

% (2) Group means
nexttile; hold on

xvals = [1 1.7];
width = 0.28;

[ksf_h,ksx_h] = ksdensity(boot_high);
ksf_h = ksf_h./max(ksf_h)*width;

[ksf_l,ksx_l] = ksdensity(boot_low);
ksf_l = ksf_l./max(ksf_l)*width;

fill([xvals(1) xvals(1)+ksf_h xvals(1)], ...
    [ksx_h(1) ksx_h ksx_h(end)],col_high,'FaceAlpha',0.7,'EdgeColor','none');

fill([xvals(2) xvals(2)+ksf_l xvals(2)], ...
    [ksx_l(1) ksx_l ksx_l(end)],col_low,'FaceAlpha',0.7,'EdgeColor','none');

errorbar(xvals(1),mean_high,mean_high-ci_high(1),ci_high(2)-mean_high, ...
    'ko','MarkerFaceColor',col_high,'LineWidth',1.3,'CapSize',0)

errorbar(xvals(2),mean_low,mean_low-ci_low(1),ci_low(2)-mean_low, ...
    'ko','MarkerFaceColor',col_low,'LineWidth',1.3,'CapSize',0)

set(gca,'XTick',xvals,'XTickLabel',{'High \alpha','Low \alpha'}, ...
    'TickLabelInterpreter','tex')

ylabel('Mean firing rate (spks/s)')

xlim(xvals+[-0.35 0.45])
ylim tight
axis square

set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

% (3) Session-clustered permutation distribution
nexttile; hold on

histogram(perm_diffs,40,'FaceColor',[0.4 0.4 0.4], ...
    'EdgeColor','none','FaceAlpha',0.6);

% Two-tailed observed thresholds
xline(abs(obs_diff),'r-','LineWidth',1.5)
xline(-abs(obs_diff),'r--','LineWidth',1.5)

% Central 95% of permutation null distribution
xline(ci_diff_perm,'k--','LineWidth',1.2)
xline(0,'k:','LineWidth',1.0)

xlabel('\Delta mean FR_{High-Low} (spks/s)','Interpreter','tex')
ylabel('Permutation count')

axis square
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')
xlim padded

yl = ylim;
p_str2 = sprintf('Observed |\\Delta|\n%s',p_str);

text(abs(obs_diff) + 0.01*range(xlim),0.90*yl(2),p_str2, ...
    'Color','r','FontSize',9,'FontWeight','bold', ...
    'HorizontalAlignment','left','VerticalAlignment','middle', ...
    'Interpreter','tex');

sgtitle(dataSelection,'Interpreter','none')


dataTag = regexprep(dataSelection,'^_','');
figName = sprintf('FR_low_vs_high_%s.pdf',dataTag);
figPath = 'figures';  % Figure PDF output directory.


%% Plot the mean and direction of the Delta FR effects for all sessions for both monkeys

% Data
fr_low  = poolConDiff.fr_muaAll_low(:);
fr_high = poolConDiff.fr_muaAll_high(:);
sessID  = poolConDiff.sessID_muas(:);

frThreshMUA = 0;
mask = ~isnan(fr_low) & ~isnan(fr_high) & ~cellfun(@isempty,sessID) & ...
       fr_low >= frThreshMUA & fr_high >= frThreshMUA;

fr_low = fr_low(mask);
fr_high = fr_high(mask);
sessID = sessID(mask);

[uniqSess,~,sessIdx] = unique(sessID,'stable');
diff_all = fr_high - fr_low;

% Compute mean ΔFR per session
sessMeans_obs = accumarray(sessIdx, diff_all, [], @mean);

% Identify session types
isCoalSess = false(numel(uniqSess),1);
isCandlelightSess = false(numel(uniqSess),1);
for iss = 1:numel(uniqSess)
    thisNameS = uniqSess{iss};
    if contains(thisNameS, 'Coal', 'IgnoreCase', true)
        isCoalSess(iss) = true;
    elseif contains(thisNameS, 'Candlelight', 'IgnoreCase', true)
        isCandlelightSess(iss) = true;
    else
        error('Unknown session name: %s', thisNameS)
    end
end

% Separate indices
coalSessIdx = find(isCoalSess);
candleSessIdx = find(isCandlelightSess);

nNegCoal = sum(sessMeans_obs(coalSessIdx) < 0);
nNegCandle = sum(sessMeans_obs(candleSessIdx) < 0);

% Sort each group by mean ΔFR
[~, orderCoal] = sort(sessMeans_obs(coalSessIdx));
[~, orderCandle] = sort(sessMeans_obs(candleSessIdx));

% Map neuron session indices to sorted order (per monkey)
coalMap = zeros(size(sessIdx));
candleMap = zeros(size(sessIdx));
for i = 1:numel(orderCoal)
    coalMap(sessIdx == coalSessIdx(orderCoal(i))) = i;
end
for i = 1:numel(orderCandle)
    candleMap(sessIdx == candleSessIdx(orderCandle(i))) = i;
end

% -------------------------------------------------------------------------
% Plot: Distribution of ΔFR per session (split by monkey)
% -------------------------------------------------------------------------
figure('Color','w','Position',[200 300 1100 420])

% ------------------------- Monkey O (Coal) -------------------------------
subplot(1,2,1); hold on
coalNeurons = ismember(sessIdx, coalSessIdx);
boxplot(diff_all(coalNeurons), coalMap(coalNeurons), ...
    'Symbol','.', 'Colors',[0.6 0 0], 'Widths',0.6)
plot(1:numel(orderCoal), sort(sessMeans_obs(coalSessIdx)), '.-', ...
    'Color',[0.6 0 0],'LineWidth',1.5,'MarkerSize',15)
yline(0,'k:','LineWidth',1)
ylabel('\Delta firing rate (High - Low, spks/s)','Interpreter','tex')
xlabel('Session (sorted by mean \DeltaFR)','Interpreter','tex')
set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')
xlim([0 numel(orderCoal)+1])
ylim padded

text(max(xlim)-0.2,min(ylim)+0.10*range(ylim),'Monkey O', ...
    'FontName','Helvetica','FontSize',13,'Color',[0.6 0 0], ...
    'HorizontalAlignment','right','VerticalAlignment','bottom')

text(max(xlim)-0.2,min(ylim)+0.03*range(ylim), ...
    sprintf('%d/%d sessions \\DeltaFR < 0',nNegCoal,numel(coalSessIdx)), ...
    'FontName','Helvetica','FontSize',10, ...
    'HorizontalAlignment','right','VerticalAlignment','bottom', ...
    'Interpreter','tex')

xticks(1:2:numel(orderCoal))
xticklabels(string(1:2:numel(orderCoal)))
set(gca,'XTickLabelRotation',0)

% ---------------------- Monkey A (Candlelight) ---------------------------
subplot(1,2,2); hold on
candleNeurons = ismember(sessIdx, candleSessIdx);
boxplot(diff_all(candleNeurons), candleMap(candleNeurons), ...
    'Symbol','.', 'Colors',[0.4 0 0.6], 'Widths',0.6)
plot(1:numel(orderCandle), sort(sessMeans_obs(candleSessIdx)), '.-', ...
    'Color',[0.4 0 0.6],'LineWidth',1.5,'MarkerSize',15)
yline(0,'k:','LineWidth',1)
xlabel('Session (sorted by mean \DeltaFR)','Interpreter','tex')

set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')
xlim([0 numel(orderCandle)+1])
ylim padded

text(max(xlim)-0.2,min(ylim)+0.10*range(ylim),'Monkey A', ...
    'FontName','Helvetica','FontSize',13,'Color',[0.4 0 0.6], ...
    'HorizontalAlignment','right','VerticalAlignment','bottom','Interpreter','tex')

text(max(xlim)-0.2,min(ylim)+0.03*range(ylim), ...
    sprintf('%d/%d sessions \\DeltaFR < 0',nNegCandle,numel(candleSessIdx)), ...
    'FontName','Helvetica','FontSize',10, ...
    'HorizontalAlignment','right','VerticalAlignment','bottom')

xticks(1:2:numel(orderCandle))
xticklabels(string(1:2:numel(orderCandle)))
set(gca,'XTickLabelRotation',0)

% Shared main title
sgtitle('\DeltaFR for each recording penetration', ...
    'FontSize',13,'FontWeight','bold','Interpreter','tex');


figName = sprintf('FR_delta_each_penetration.pdf');
figPath = 'figures';  % Figure PDF output directory.

exportgraphics(gcf,fullfile(figPath,figName),'ContentType','vector')

%% draw sinewaves

% Plot two Gaussian-tapered sine waves (High α vs Low α, weaker taper)
col_high = [0.90 0.35 0.30];   % coral (High α)
col_low  = [0.35 0.65 0.85];   % sky blue (Low α)

t = linspace(0, 1, 1000);
freq = 5;                       % ~5 cycles
gauss = exp(-((t-0.5)/0.35).^2); % weaker Gaussian taper

wave_high = sin(2*pi*freq*t) .* gauss;
wave_low  = 0.2 * sin(2*pi*freq*t) .* gauss; % smaller amplitude

figure('Color','w','Position',[300 400 800 300]); hold on
plot(t - 0.6, wave_high, 'Color', col_high, 'LineWidth', 2);  % left
plot(t + 0.6, wave_low,  'Color', col_low,  'LineWidth', 2);  % right

axis off
xlim([-1.2 1.8])
ylim([-1.2 1.2])

figName = sprintf('sine_waves.pdf');
figPath = 'figures';  % Figure PDF output directory.

exportgraphics(gcf,fullfile(figPath,figName),'ContentType','vector')

%% Penetration-level efficacy comparison

% Session-level efficacy comparison: one data point per session

isExc = poolConDiff.isExcitatoryCon == 1;

eff_low  = poolConDiff.peakXcorr_low_mediPred_c(isExc);
eff_high = poolConDiff.peakXcorr_high_mediPred_c(isExc);
sessID   = poolConDiff.sessID(isExc);

frThres = 0;

%               poolConDiff.fr_source_low(isExc)  < frThres | ...
%               poolConDiff.fr_target_high(isExc) < frThres | ...
%               poolConDiff.fr_target_low(isExc)  < frThres;

maskIsLowFR = poolConDiff.nSpks_source_low(isExc) < 500 | ...
              poolConDiff.nSpks_source_high(isExc) < 500;

mask = ~isnan(eff_low) & ~isnan(eff_high) & ~maskIsLowFR & ~cellfun(@isempty,sessID);

el_pair = eff_low(mask);
eh_pair = eff_high(mask);
sessID  = sessID(mask);

[uniqSess,~,sessIdx] = unique(sessID,'stable');
nSess = numel(uniqSess);
nPairs = numel(el_pair);

% One value per session
el = accumarray(sessIdx,el_pair,[nSess 1],@median);
eh = accumarray(sessIdx,eh_pair,[nSess 1],@median);
sessDiff = eh - el;

% Session-level paired Wilcoxon signed-rank test
[p_wilc,~,stats_wilc] = signrank(eh,el);
p_strWilx = sprintf('Wilcoxon p = %.3g',p_wilc);

% Bootstrap group medians across sessions for visualization
nBootG = 10000;

rng(1)

boot_high = bootstrp(nBootG,@median,eh);
boot_low  = bootstrp(nBootG,@median,el);

ci_high = prctile(boot_high,[2.5 97.5]);
ci_low  = prctile(boot_low,[2.5 97.5]);

median_high = median(eh);
median_low  = median(el);

fprintf('Session-level Wilcoxon: p = %.3g, signed-rank = %.1f, nSessions = %d, nPairs = %d\n', ...
    p_wilc,stats_wilc.signedrank,nSess,nPairs);

% Plot
figure('Color','w','Position',[800 640 760 350]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact')

col_high = [0.90 0.35 0.30];
col_low  = [0.35 0.65 0.85];
dotSize = 35;

% (1) Session scatter
nexttile; hold on

scatter(el,eh,dotSize,[0.1 0.1 0.1],'filled', ...
    'MarkerFaceAlpha',0.75,'MarkerEdgeColor','none')

mx = max([el; eh]);
mn = min([el; eh]);

plot([mn mx],[mn mx],'r--','LineWidth',1.2)

xlabel('Low \alpha efficacy, session median','Interpreter','tex')
ylabel('High \alpha efficacy, session median','Interpreter','tex')

axis equal
axis square
xlim([mn mx])
ylim([mn mx])

txt = sprintf('Sessions (n = %d; %d pairs)\\newline%s',nSess,nPairs,p_strWilx);


text(mn + 0.05*range([mn mx]),mx - 0.05*range([mn mx]),txt, ...
    'Interpreter','tex','VerticalAlignment','top', ...
    'FontSize',9,'FontName','Arial');

set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','on')
ax = gca;
ax.YTick = ax.XTick;
ax.YTickLabel = ax.XTickLabel;

axis padded
box off

% (2) Group medians across sessions
nexttile; hold on

xvals = [1 1.7];
width = 0.28;

[ksf_h,ksx_h] = ksdensity(boot_high);
ksf_h = ksf_h./max(ksf_h)*width;

[ksf_l,ksx_l] = ksdensity(boot_low);
ksf_l = ksf_l./max(ksf_l)*width;

fill([xvals(1) xvals(1)+ksf_h xvals(1)], ...
    [ksx_h(1) ksx_h ksx_h(end)],col_high,'FaceAlpha',0.7,'EdgeColor','none');

fill([xvals(2) xvals(2)+ksf_l xvals(2)], ...
    [ksx_l(1) ksx_l ksx_l(end)],col_low,'FaceAlpha',0.7,'EdgeColor','none');

errorbar(xvals(1),median_high,median_high-ci_high(1),ci_high(2)-median_high, ...
    'ko','MarkerFaceColor',col_high,'LineWidth',1.3,'CapSize',0)

errorbar(xvals(2),median_low,median_low-ci_low(1),ci_low(2)-median_low, ...
    'ko','MarkerFaceColor',col_low,'LineWidth',1.3,'CapSize',0)

plot(xvals,[eh el]','-','Color',[0 0 0 0.18],'LineWidth',0.8)

set(gca,'XTick',xvals,'XTickLabel',{'High \alpha','Low \alpha'}, ...
    'TickLabelInterpreter','tex')

ylabel('Session median efficacy')

xlim(xvals+[-0.35 0.45])
ylim tight
axis square

set(gca,'TickDir','out','FontName','Helvetica','FontSize',11,'LineWidth',1.2,'Box','off')

figName = sprintf('Efficay_low_vs_high_session_stats_%s.pdf',dataTag);
figPath = 'figures';  % Figure PDF output directory.
exportgraphics(gcf,fullfile(figPath,figName),'ContentType','vector')
