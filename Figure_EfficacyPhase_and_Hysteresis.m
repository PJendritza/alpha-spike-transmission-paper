% Plots mean/median phase profiles with session-cluster bootstrap confidence
% intervals, tests alpha-phase modulation using session-level permutation
% procedures, and estimates the efficacy–firing-rate phase lag by bootstrap.
% Also analyzes postsynaptic firing-rate-normalized efficacy (synaptic gain).

% P. Jendritza, July 2026


%% Select phase dataset

dataSelection = '_CONDIFFPHASE_EQ';

% '_CONDIFFPHASE_upper70'          % MAIN: samples above 70th percentile = top 30% alpha amplitude
% '_CONDIFFPHASE_lower30'          % lower-amplitude phase control
% '_CONDIFFPHASE_EQ'               % presynaptic spikes equalized across phase bins

switch dataSelection

    case '_CONDIFFPHASE_upper70'
        fileSuffix = '_CONDIFFPHASEstruct_upper70.mat';
        poolFileName = 'poolData_condiffPhase_12bins_upper70pctile.mat';
        figureSuffix = '';

    case '_CONDIFFPHASE_lower30'
        fileSuffix = '_CONDIFFPHASEstruct_lower30.mat';
        poolFileName = 'poolData_condiffPhase_12bins_lower30pctile.mat';
        figureSuffix = '_lower30_control';

    case '_CONDIFFPHASE_EQ'
        fileSuffix = '_CONDIFFPHASEstruct_equalized_nSpikes.mat';
        poolFileName = 'poolData_condiffPhase_equalized_nSpikes.mat';
        figureSuffix = '_equalized_control';

    otherwise
        error('Unknown dataSelection: %s',dataSelection)
end


% Pool session data

sessIDlist = getSessionListPaper();

poolConDiffPhase = struct();

poolConDiffPhase.sessID = {};
poolConDiffPhase.sessID_SUA = {};
poolConDiffPhase.sessID_MUA = {};
poolConDiffPhase.rndSessNum = [];
poolConDiffPhase.nPairs = [];

poolConDiffPhase.peakDiff_shiftPred = [];
poolConDiffPhase.peakDiff_mediPred = [];
poolConDiffPhase.maxpeakDiff_shiftPred = [];
poolConDiffPhase.maxpeakDiff_mediPred = [];

poolConDiffPhase.peakXcorr_mediPred_c = [];

poolConDiffPhase.isExcitatoryCon = [];
poolConDiffPhase.isInhibitoryCon = [];

poolConDiffPhase.thisUID_source = [];
poolConDiffPhase.thisUID_target = [];
poolConDiffPhase.thisPk_ms = [];

poolConDiffPhase.fr_source = [];
poolConDiffPhase.fr_target = [];
poolConDiffPhase.nSpks_source = [];
poolConDiffPhase.nSpks_target = [];

poolConDiffPhase.fr_suaAll = [];
poolConDiffPhase.fr_muaAll = [];
poolConDiffPhase.nSpks_suaAll = [];
poolConDiffPhase.nSpks_muaAll = [];

poolConDiffPhase.muaAll_thisCluID = [];
poolConDiffPhase.suaAll_thisCluID = [];

phaseMetaSet = false;


for iSess = 1:numel(sessIDlist)

    sessID = sessIDlist{iSess};
    disp(sessID)

    cfg = getConfig(sessID,'CSDflashTask_01');

    % Dataset-specific filename
    fileName = [cfg.sessionID fileSuffix];

    baseDir = fullfile(cfg.codeDir,'statistics','output');
    fulfFile = fullfile(baseDir,cfg.sessionID,fileName);

    if ~isfile(fulfFile)
        warning('Missing: %s',fulfFile);
        continue
    end

    load(fulfFile,'condiff');


    % Store phase-bin definition once and verify consistency across sessions
    if ~phaseMetaSet

        poolConDiffPhase.nPhaseBins = condiff.nPhaseBins;
        poolConDiffPhase.phaseBins = condiff.phaseBins;
        poolConDiffPhase.phaseBinCenters = condiff.phaseBinCenters;

        phaseMetaSet = true;

    else

        assert(condiff.nPhaseBins == poolConDiffPhase.nPhaseBins && ...
            isequal(condiff.phaseBins,poolConDiffPhase.phaseBins), ...
            'Phase-bin definition differs in %s',sessID)

    end


    % Pool phase-resolved firing-rate data from ALL sessions
    frFields = {'fr_muaAll','fr_suaAll','nSpks_muaAll','nSpks_suaAll', ...
                'muaAll_thisCluID','suaAll_thisCluID'};

    hasFRdata = all(isfield(condiff,frFields));

    if hasFRdata

        nMUAs = size(condiff.fr_muaAll,1);
        nSUAs = size(condiff.fr_suaAll,1);

        poolConDiffPhase.fr_muaAll = ...
            [poolConDiffPhase.fr_muaAll; condiff.fr_muaAll];

        poolConDiffPhase.fr_suaAll = ...
            [poolConDiffPhase.fr_suaAll; condiff.fr_suaAll];

        poolConDiffPhase.nSpks_muaAll = ...
            [poolConDiffPhase.nSpks_muaAll; condiff.nSpks_muaAll];

        poolConDiffPhase.nSpks_suaAll = ...
            [poolConDiffPhase.nSpks_suaAll; condiff.nSpks_suaAll];

        poolConDiffPhase.muaAll_thisCluID = ...
            [poolConDiffPhase.muaAll_thisCluID; condiff.muaAll_thisCluID(:)];

        poolConDiffPhase.suaAll_thisCluID = ...
            [poolConDiffPhase.suaAll_thisCluID; condiff.suaAll_thisCluID(:)];

        poolConDiffPhase.sessID_MUA = ...
            [poolConDiffPhase.sessID_MUA; repmat({sessID},nMUAs,1)];

        poolConDiffPhase.sessID_SUA = ...
            [poolConDiffPhase.sessID_SUA; repmat({sessID},nSUAs,1)];

    else

        warning('Missing phase firing-rate fields in %s',sessID);

    end


    % From here onward, only pool connection-specific data
    if ~isfield(condiff,'nPairs') || condiff.nPairs == 0
        fprintf('No connections in %s; phase firing-rate data retained\n',sessID);
        continue
    end

    if ~isfield(condiff,'uniqueUIDs') || isempty(condiff.uniqueUIDs)
        fprintf('No valid connection UIDs in %s; phase firing-rate data retained\n',sessID);
        continue
    end


    nPairs = condiff.nPairs;

    poolConDiffPhase.sessID = ...
        [poolConDiffPhase.sessID; repmat({sessID},nPairs,1)];

    poolConDiffPhase.rndSessNum = ...
        [poolConDiffPhase.rndSessNum; repmat(condiff.rndSessNum,nPairs,1)];

    poolConDiffPhase.nPairs = ...
        [poolConDiffPhase.nPairs; nPairs];

    poolConDiffPhase.peakXcorr_mediPred_c = ...
        [poolConDiffPhase.peakXcorr_mediPred_c; condiff.peakXcorr_mediPred_c];

    poolConDiffPhase.isExcitatoryCon = ...
        [poolConDiffPhase.isExcitatoryCon; condiff.isExcitatoryCon(:)];

    poolConDiffPhase.isInhibitoryCon = ...
        [poolConDiffPhase.isInhibitoryCon; condiff.isInhibitoryCon(:)];

    poolConDiffPhase.thisUID_source = ...
        [poolConDiffPhase.thisUID_source; condiff.thisUID_source(:)];

    poolConDiffPhase.thisUID_target = ...
        [poolConDiffPhase.thisUID_target; condiff.thisUID_target(:)];

    poolConDiffPhase.thisPk_ms = ...
        [poolConDiffPhase.thisPk_ms; condiff.thisPk_ms(:)];

    poolConDiffPhase.fr_source = ...
        [poolConDiffPhase.fr_source; condiff.fr_source];

    poolConDiffPhase.fr_target = ...
        [poolConDiffPhase.fr_target; condiff.fr_target];

    poolConDiffPhase.nSpks_source = ...
        [poolConDiffPhase.nSpks_source; condiff.nSpks_source];

    poolConDiffPhase.nSpks_target = ...
        [poolConDiffPhase.nSpks_target; condiff.nSpks_target];

end


%% Optional saving/loading of pooled data

savePoolData = false;
loadPoolData = true;

 dataSelection = '_CONDIFFPHASE_upper70';

% '_CONDIFFPHASE_upper70'   % main analysis: samples above 70th percentile
% '_CONDIFFPHASE_lower30'   % lower-amplitude control
% '_CONDIFFPHASE_EQ'        % presynaptic spike-count equalized control

if ispc
    cfg.codeDir = fullfile('data', 'prepared');  % Root containing statistics/pooldata.
elseif isunix
    cfg.codeDir = fullfile('data', 'prepared');  % Root containing statistics/pooldata.
else
    error('Could not identify operating system.')
end

switch dataSelection

    case '_CONDIFFPHASE_upper70'
        fileSuffix = '_CONDIFFPHASEstruct_upper70.mat';
        poolFileName = 'poolData_condiffPhase_12bins_upper70pctile.mat';
        figureSuffix = '';

    case '_CONDIFFPHASE_lower30'
        fileSuffix = '_CONDIFFPHASEstruct_lower30.mat';
        poolFileName = 'poolData_condiffPhase_12bins_lower30pctile.mat';
        figureSuffix = '_lower30_control';

    case '_CONDIFFPHASE_EQ'
        fileSuffix = '_CONDIFFPHASEstruct_equalized_nSpikes.mat';
        poolFileName = 'poolData_condiffPhase_equalized_nSpikes.mat';
        figureSuffix = '_equalized_control';

    otherwise
        error('Unknown dataSelection: %s',dataSelection)
end

baseDirPool = fullfile(cfg.codeDir,'statistics','pooldata');
poolFile = fullfile(baseDirPool,poolFileName);

if savePoolData
    save(poolFile,'poolConDiffPhase','-v7.3')
    disp(['Saved to ' poolFile])
end

if loadPoolData
    load(poolFile,'poolConDiffPhase')
    disp(['Loaded ' poolFile])
end

% Generate unique neuron IDs after loading
npairs = numel(poolConDiffPhase.isExcitatoryCon);

poolConDiffPhase.uniqueUID_source = cell(npairs,1);
poolConDiffPhase.uniqueUID_target = cell(npairs,1);

for ip = 1:npairs

    poolConDiffPhase.uniqueUID_source{ip} = ...
        [poolConDiffPhase.sessID{ip} '_' ...
        num2str(poolConDiffPhase.thisUID_source(ip))];

    poolConDiffPhase.uniqueUID_target{ip} = ...
        [poolConDiffPhase.sessID{ip} '_' ...
        num2str(poolConDiffPhase.thisUID_target(ip))];

end

% Neuron IDs include the probe penetration.
ids_s = poolConDiffPhase.uniqueUID_source;
ids_t = poolConDiffPhase.uniqueUID_target;

%% Plot phase-resolved efficacy and firing rates

col_pop    = [0.90 0.55 0.15];   % MUA and SUA color
col_presyn = [0.20 0.60 0.75];   % presynaptic FR color
col_target = [0.75 0.30 0.35];   % postynaptic FR color
col_effic  = [0.20 0.20 0.20];   % efficacy color

flAlpha = 0.25;

poolConDiffPhase.mean_fr_source = mean(poolConDiffPhase.fr_source, 2);
poolConDiffPhase.mean_fr_target = mean(poolConDiffPhase.fr_target, 2);

hasNaN_inanybin = any(isnan(poolConDiffPhase.peakXcorr_mediPred_c),2);
maskIsLowFR = any((poolConDiffPhase.nSpks_source < 10), 2);
mask = ~hasNaN_inanybin & ~maskIsLowFR;

phBC  = poolConDiffPhase.phaseBinCenters(:);
theta = phBC;
K     = numel(theta);
Bboot = 10000;
Bperm = 10000;

% Start a process-based parallel pool once for all resampling analyses
parPoolObj = gcp('nocreate');
if isempty(parPoolObj)
    parPoolObj = parpool('Processes');
end

conds = { ...
    'Excitatory connections',   poolConDiffPhase.isExcitatoryCon==1, false; ...
    'Inhibitory connections',   poolConDiffPhase.isInhibitoryCon==1, true  ...
    };

amp_perm_exc = []; rho_perm_exc = []; amp_obs_exc = []; rho_obs_exc = [];
p_amp_str_exc = ''; p_rho_str_exc = '';
amp_perm_inh = []; rho_perm_inh = []; amp_obs_inh = []; rho_obs_inh = [];
p_amp_str_inh = ''; p_rho_str_inh = '';

figure('Position',[100 100 800 580]); hold on;
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
set(gcf,'Color','w');

%%% manual flag for plotting!
frMode = 2;   % 1 = source/target  2 = MUA  3 = SUA
%%%%%%%%%%%%%%%%%%%%%%


rng(1)

for ii = 1:1

    cname  = conds{ii,1};
    selCon = conds{ii,2};
    flipIt = conds{ii,3};
    cname2 = cname;

    eligibleRows = find(selCon & mask);
    eff = poolConDiffPhase.peakXcorr_mediPred_c(eligibleRows, :);
    if flipIt, eff = -eff; end

    % Choose one row per neuron in each role among the eligible connections.
    [~, firstSource] = unique(ids_s(eligibleRows), 'stable');
    [~, firstTarget] = unique(ids_t(eligibleRows), 'stable');
    sourceRows = eligibleRows(firstSource);
    targetRows = eligibleRows(firstTarget);
    frS = poolConDiffPhase.fr_source(sourceRows, :);
    frT = poolConDiffPhase.fr_target(targetRows, :);

    % Keep source rates aligned with efficacy rows for paired resampling.
    frS_fullNaN = nan(size(eff), 'like', frS);
    frS_fullNaN(firstSource, :) = frS;

    frMUA = poolConDiffPhase.fr_muaAll;
    frSUA = poolConDiffPhase.fr_suaAll;

switch frMode
    case 1
        ylab = 'Firing rate (spks/s)';
        legtxt = {'Efficacy','Presyn. FR','Postsyn. FR'};
        plotTarget = true;
        col_frS = col_presyn;

    case 2
        frS = frMUA;
        ylab = 'Firing rate (spks/s)';
        legtxt = {'Efficacy','Firing rate'};
        plotTarget = false;
        col_frS = col_pop;

    case 3
        frS = frSUA;
        ylab = 'SUA (spks/s)';
        legtxt = {'Efficacy','SUA'};
        plotTarget = false;
        col_frS = col_pop;
end

    nexttile((ii-1)*2 + 1); hold on;

    % Session IDs aligned with the currently plotted rows
    sessEff = poolConDiffPhase.sessID(eligibleRows);
    sessEff = sessEff(:);

    switch frMode
        case 1
            sessFRS = poolConDiffPhase.sessID(sourceRows);
            sessFRT = poolConDiffPhase.sessID(targetRows);
        case 2
            sessFRS = poolConDiffPhase.sessID_MUA(:);
            sessFRT = {};
        case 3
            sessFRS = poolConDiffPhase.sessID_SUA(:);
            sessFRT = {};
    end

    % Observed population curves
    med_eff = nanmedian(eff,1);
    mean_frS = mean(frS,1);
    mean_frT = mean(frT,1);

    % Report the sample size and observed range for the plotted curves
    fprintf('[Phase FR] %s: %d units\n', legtxt{2}, size(frS, 1));
    if plotTarget
        fprintf('[Phase FR] %s: %d units\n', legtxt{3}, size(frT, 1));
    end
    troughEff = min(med_eff);
    peakEff = max(med_eff);
    fprintf('[Phase efficacy %s] Median efficacy: %.7g to %.7g', ...
        cname, troughEff, peakEff);
    if troughEff > 0
        fprintf(' (%.3f-fold)', peakEff / troughEff);
    end
    fprintf('\n');

    % Session-cluster bootstrap for efficacy
    boot_eff = nan(Bboot,K);
    uniqSessEff = unique(sessEff,'stable');
    nSessEff = numel(uniqSessEff);

    % Pre-index rows once, preserving the exact session order used above
    rowsEff = cell(nSessEff,1);
    for is = 1:nSessEff
        rowsEff{is} = find(strcmp(sessEff,uniqSessEff{is}));
    end

    % Generate bootstrap session draws serially so rng(1) produces the same
    % random draws as the original serial implementation
    bootDrawEff = zeros(nSessEff,Bboot);
    for b = 1:Bboot
        bootDrawEff(:,b) = randi(nSessEff,[nSessEff 1]);
    end

    spmd
        theseB_effBoot = spmdIndex:spmdSize:Bboot;
        bootEffLocal = nan(numel(theseB_effBoot),K);

        for ib = 1:numel(theseB_effBoot)
            b = theseB_effBoot(ib);
            sampledSessNum = bootDrawEff(:,b);
            idx = vertcat(rowsEff{sampledSessNum});
            bootEffLocal(ib,:) = nanmedian(eff(idx,:),1);
        end
    end

    for iw = 1:numel(bootEffLocal)
        boot_eff(theseB_effBoot{iw},:) = bootEffLocal{iw};
    end

    clear bootDrawEff bootEffLocal theseB_effBoot

    ci_eff = prctile(boot_eff,[2.5 97.5],1);
    ci_eff_lo = ci_eff(1,:);
    ci_eff_hi = ci_eff(2,:);

    % Session-cluster bootstrap for firing rate
    boot_frS = nan(Bboot,K);
    uniqSessFR = unique(sessFRS,'stable');
    nSessFR = numel(uniqSessFR);

    % Pre-index source/population FR rows once
    rowsFRS = cell(nSessFR,1);
    for is = 1:nSessFR
        rowsFRS{is} = find(strcmp(sessFRS,uniqSessFR{is}));
    end

    if plotTarget
        boot_frT = nan(Bboot,K);

        % Preserve the same sampled-session order for target FR rows
        rowsFRT = cell(nSessFR,1);
        for is = 1:nSessFR
            rowsFRT{is} = find(strcmp(sessFRT,uniqSessFR{is}));
        end
    else
        rowsFRT = cell(nSessFR,1);
    end

    % Generate bootstrap session draws serially to preserve the original RNG
    bootDrawFR = zeros(nSessFR,Bboot);
    for b = 1:Bboot
        bootDrawFR(:,b) = randi(nSessFR,[nSessFR 1]);
    end

    spmd
        theseB_frBoot = spmdIndex:spmdSize:Bboot;
        bootFrSLocal = nan(numel(theseB_frBoot),K);
        bootFrTLocal = nan(numel(theseB_frBoot),K);

        for ib = 1:numel(theseB_frBoot)
            b = theseB_frBoot(ib);
            sampledSessNum = bootDrawFR(:,b);

            idxS = vertcat(rowsFRS{sampledSessNum});
            bootFrSLocal(ib,:) = mean(frS(idxS,:),1);

            if plotTarget
                idxT = vertcat(rowsFRT{sampledSessNum});
                bootFrTLocal(ib,:) = mean(frT(idxT,:),1);
            end
        end
    end

    for iw = 1:numel(bootFrSLocal)
        boot_frS(theseB_frBoot{iw},:) = bootFrSLocal{iw};

        if plotTarget
            boot_frT(theseB_frBoot{iw},:) = bootFrTLocal{iw};
        end
    end

    clear bootDrawFR bootFrSLocal bootFrTLocal theseB_frBoot

    ci_frS = prctile(boot_frS,[2.5 97.5],1);
    ci_frS_lo = ci_frS(1,:);
    ci_frS_hi = ci_frS(2,:);

    if plotTarget
        ci_frT = prctile(boot_frT,[2.5 97.5],1);
        ci_frT_lo = ci_frT(1,:);
        ci_frT_hi = ci_frT(2,:);
    else
        ci_frT_lo = nan(1,K);
        ci_frT_hi = nan(1,K);
    end

    yyaxis right;

    ok = ~(isnan(ci_eff_lo) | isnan(ci_eff_hi));
    if any(ok)
        fill([theta(ok)' fliplr(theta(ok)')], ...
             [ci_eff_lo(ok) fliplr(ci_eff_hi(ok))], ...
             col_effic,'FaceAlpha',0.12,'EdgeColor','none');
    end

    h_eff = plot(theta,med_eff,'color',col_effic,'LineWidth',1.5, ...
        'LineStyle','-','Marker','none','MarkerFaceColor',col_effic, ...
        'MarkerEdgeColor',col_effic);

    ylabel('Median efficacy');
    ax = gca;
    ax.YColor = [0 0 0];

    ylim padded
    yyy = ylim;

    yyaxis left;

    okS = ~(isnan(ci_frS_lo) | isnan(ci_frS_hi));
    if any(okS)
fill([theta(okS)' fliplr(theta(okS)')], ...
     [ci_frS_lo(okS) fliplr(ci_frS_hi(okS))], ...
     col_frS,'FaceAlpha',flAlpha,'EdgeColor','none');
    end

    if plotTarget
        okT = ~(isnan(ci_frT_lo) | isnan(ci_frT_hi));
        if any(okT)
            fill([theta(okT)' fliplr(theta(okT)')], ...
                 [ci_frT_lo(okT) fliplr(ci_frT_hi(okT))], ...
                 col_target,'FaceAlpha',flAlpha,'EdgeColor','none');
        end

        h_frT = plot(theta,mean_frT,'color',col_target, ...
            'LineWidth',1.5,'LineStyle','-');
    else
        h_frT = [];
    end

h_frS = plot(theta,mean_frS,'Color',col_frS, ...
    'LineWidth',1.5,'LineStyle','-');

    ylabel(ylab);
    ax = gca;             
    ax.YColor = [0 0 0];  

    xlabel('Alpha phase (rad)'); box off; set(gca,'TickDir','out','LineWidth',1);
    title(cname2);

    if ii==1
        if plotTarget
            legend([h_eff h_frS h_frT], legtxt,'Box','off','Location','south');
        else
            legend([h_eff h_frS], legtxt,'Box','off','Location','south');
        end
    end

% Efficacy phase-modulation tests
% Amplitude: session-wise circular shift
% Rho: session-wise phase-bin permutation

y = nanmedian(eff,1)';
X = [ones(K,1) cos(theta) sin(theta)];

beta = X\y;
amp_obs = hypot(beta(2),beta(3));
phi_obs = atan2(beta(3),beta(2));
[rho_obs,~] = circ_corrcl(theta,y);

amp_perm = nan(Bperm,1);
rho_perm = nan(Bperm,1);

uniqSessEff_perm = unique(sessEff,'stable');
nSessEff_perm = numel(uniqSessEff_perm);

% Pre-index rows once in the exact session order used by the original code
rowsEffPerm = cell(nSessEff_perm,1);
for is = 1:nSessEff_perm
    rowsEffPerm{is} = find(strcmp(sessEff,uniqSessEff_perm{is}));
end

% Generate the exact random shifts and phase-bin permutations serially.
% The parallel code below only replays these randomizations.
shiftRefEff = zeros(Bperm,nSessEff_perm);
permRefEff = zeros(Bperm,nSessEff_perm,K);

for b = 1:Bperm
    shSess = randi(K,nSessEff_perm,1)-1;
    shiftRefEff(b,:) = shSess';

    for is = 1:nSessEff_perm
        permRefEff(b,is,:) = randperm(K);
    end
end

spmd
    theseB_effPerm = spmdIndex:spmdSize:Bperm;
    ampEffLocal = nan(numel(theseB_effPerm),1);
    rhoEffLocal = nan(numel(theseB_effPerm),1);

    for ib = 1:numel(theseB_effPerm)
        b = theseB_effPerm(ib);

        eff_perm_amp = eff;
        eff_perm_rho = eff;

        for is = 1:nSessEff_perm
            rows = rowsEffPerm{is};

            % Amplitude null: preserve waveform, randomize absolute phase
            sh = shiftRefEff(b,is);
            eff_perm_amp(rows,:) = ...
                circshift(eff_perm_amp(rows,:),[0 sh]);

            % Rho null: destroy ordered phase relationship
            % Same phase-bin permutation for all connections in the session
            rp = reshape(permRefEff(b,is,:),1,K);
            eff_perm_rho(rows,:) = eff_perm_rho(rows,rp);
        end

        % Cosine amplitude from circular-shift null
        yb_amp = nanmedian(eff_perm_amp,1)';
        betab = X\yb_amp;
        ampEffLocal(ib) = hypot(betab(2),betab(3));

        % Circular-linear rho from phase-bin permutation null
        yb_rho = nanmedian(eff_perm_rho,1)';
        rhoEffLocal(ib) = circ_corrcl(theta,yb_rho);
    end
end

for iw = 1:numel(ampEffLocal)
    amp_perm(theseB_effPerm{iw}) = ampEffLocal{iw};
    rho_perm(theseB_effPerm{iw}) = rhoEffLocal{iw};
end

clear shiftRefEff permRefEff ampEffLocal rhoEffLocal theseB_effPerm

count_amp = sum(amp_perm >= amp_obs);
p_perm_amp = (count_amp + 1)/(Bperm + 1);
p_amp_str = sprintf('= %.3g',p_perm_amp);

count_rho = sum(rho_perm >= rho_obs);
p_perm_rho = (count_rho + 1)/(Bperm + 1);
p_rho_str = sprintf('= %.3g',p_perm_rho);


fprintf(['[Efficacy %s] Cosine amp = %.4g  p %s (circshift) | ' ...
         'rho = %.4f  p %s (phase-bin perm)\n'], ...
         cname2,amp_obs,p_amp_str,rho_obs,p_rho_str);

% FR phase-modulation test
% Observed statistic is the mean population FR curve
yFR = mean(frS,1)';
bFR = X \ yFR;
ampFR_obs = hypot(bFR(2),bFR(3));

ampFR_perm = nan(Bperm,1);

% Session-clustered circular-shift permutation:
% all units from one session receive the same phase shift
uniqSessFR_perm = unique(sessFRS,'stable');
nSessFR_perm = numel(uniqSessFR_perm);

% Pre-index rows once in the exact session order used by the original code
rowsFRPerm = cell(nSessFR_perm,1);
for is = 1:nSessFR_perm
    rowsFRPerm{is} = find(strcmp(sessFRS,uniqSessFR_perm{is}));
end

% Generate the exact random shifts serially to preserve the original RNG
shiftRefFR = zeros(Bperm,nSessFR_perm);
for b = 1:Bperm
    shiftRefFR(b,:) = (randi(K,nSessFR_perm,1)-1)';
end

spmd
    theseB_frPerm = spmdIndex:spmdSize:Bperm;
    ampFRLocal = nan(numel(theseB_frPerm),1);

    for ib = 1:numel(theseB_frPerm)
        b = theseB_frPerm(ib);
        fr_perm = frS;

        for is = 1:nSessFR_perm
            rows = rowsFRPerm{is};
            sh = shiftRefFR(b,is);
            fr_perm(rows,:) = circshift(fr_perm(rows,:),[0 sh]);
        end

        % Must use the same population statistic as the observed curve
        yB = mean(fr_perm,1)';
        bB = X \ yB;
        ampFRLocal(ib) = hypot(bB(2),bB(3));
    end
end

for iw = 1:numel(ampFRLocal)
    ampFR_perm(theseB_frPerm{iw}) = ampFRLocal{iw};
end

clear shiftRefFR ampFRLocal theseB_frPerm

count_FR = sum(ampFR_perm >= ampFR_obs);
p_ampFR = (count_FR + 1)/(Bperm + 1);
p_ampFR_str = sprintf('= %.3g',p_ampFR);

fprintf('[FR %s mode] Cosine amp = %.4g  p %s\n',ylab,ampFR_obs,p_ampFR_str);


   %       'XTickLabel', {'-π','-π/2','0','π/2','π'}, ...
   %       'FontName', 'Helvetica', 'FontSize', 11, ...
   %       'TickDir', 'out', 'LineWidth', 1.2, 'Box', 'off');

   set(gca, 'XTick', [-pi -pi/2 0 pi/2 pi], ...
         'XTickLabel', {'-\pi','-\pi/2','0','\pi/2','\pi'}, ...
         'TickLabelInterpreter','tex', ...
         'FontName', 'Helvetica', 'FontSize', 11, ...
         'TickDir', 'out', 'LineWidth', 1.2, 'Box', 'off');

axis tight; axis padded; box off;


   nexttile((ii-1)*2 + 2); hold on;


% Bootstrap phase offset between efficacy and population firing rate
% cosinor fit per replicate; build Δphi distribution; report CI and p

B    = 10000;                          % #bootstraps
                   % FR threshold
theta = poolConDiffPhase.phaseBinCenters(:);
K = numel(theta);

med_eff   = nanmedian(eff,1);
mean_frS  = mean(frS,1);

n_fr  = size(frS,1);
n_eff = size(eff,1);

% Session IDs corresponding exactly to the efficacy rows
sessEff = poolConDiffPhase.sessID(selCon & mask);
sessEff = sessEff(:);

% Session IDs corresponding exactly to the FR rows
switch frMode
    case 1
        % frS_fullNaN is row-aligned with eff
        sessFR = sessEff;
    case 2
        % all MUA units, including sessions without XCorr connections
        sessFR = poolConDiffPhase.sessID_MUA(:);
    case 3
        % all SUA units, including sessions without XCorr connections
        sessFR = poolConDiffPhase.sessID_SUA(:);
end

% Bootstrap the complete set of recording sessions.
% Using the union preserves FR-only sessions with no detected connections.
allSess = unique([sessEff; sessFR],'stable');
allSess = allSess(~cellfun(@isempty,allSess));
nSess = numel(allSess);

dphi = nan(B,1);
X = [ones(K,1) cos(theta) sin(theta)];

% Pre-index efficacy and FR rows for every session in the union
rowsDelayEff = cell(nSess,1);
rowsDelayFR = cell(nSess,1);

for is = 1:nSess
    rowsDelayEff{is} = find(strcmp(sessEff,allSess{is}));

    if frMode ~= 1
        rowsDelayFR{is} = find(strcmp(sessFR,allSess{is}));
    end
end

% Generate the exact bootstrap session draws serially to preserve RNG order
bootDrawDelay = zeros(nSess,B);
for b = 1:B
    bootDrawDelay(:,b) = randi(nSess,[nSess,1]);
end

spmd
    theseB_delay = spmdIndex:spmdSize:B;
    dphiLocal = nan(numel(theseB_delay),1);

    for ib = 1:numel(theseB_delay)
        b = theseB_delay(ib);
        sampledSessNum = bootDrawDelay(:,b);

        idx_eff = vertcat(rowsDelayEff{sampledSessNum});
        eB = eff(idx_eff,:);

        if frMode == 1
            % Preserve original source-FR pairing logic
            fB = frS_fullNaN(idx_eff,:);
            yE = median(eB,1)';
            yF = nanmean(fB,1)';
        else
            idx_fr = vertcat(rowsDelayFR{sampledSessNum});
            fB = frS(idx_fr,:);
            yE = median(eB,1)';
            yF = mean(fB,1)';
        end

        bE = X\yE;
        phiE = atan2(bE(3),bE(2));

        bF = X\yF;
        phiF = atan2(bF(3),bF(2));

        d = phiE - phiF;
        dphiLocal(ib) = atan2(sin(d),cos(d));
    end
end

for iw = 1:numel(dphiLocal)
    dphi(theseB_delay{iw}) = dphiLocal{iw};
end

clear bootDrawDelay dphiLocal theseB_delay

% observed phases
bE_obs = X\med_eff'; 
phiE_obs = atan2(bE_obs(3),bE_obs(2));

bF_obs = X\mean_frS'; 
phiF_obs = atan2(bF_obs(3),bF_obs(2));

d_obs = phiE_obs - phiF_obs;
dphi_obs = atan2(sin(d_obs),cos(d_obs));   % wrap to [-pi pi]

% Remove invalid bootstrap replicates
dphi_valid = dphi(isfinite(dphi));
Bvalid = numel(dphi_valid);

% 95% bootstrap CI
ci = prctile(dphi_valid,[2.5 97.5]);

% Circular mean of bootstrap delta-phi
dphi_circ_mean = atan2(mean(sin(dphi_valid)), ...
                       mean(cos(dphi_valid)));

% Two-sided percentile-bootstrap test against delta-phi = 0
nPos = sum(dphi_valid > 0);
nNeg = sum(dphi_valid < 0);
nZero = sum(dphi_valid == 0);

p_boot = 2 * min((nPos + 0.5*nZero)/Bvalid, ...
                 (nNeg + 0.5*nZero)/Bvalid);
p_boot = min(1,p_boot);

% Finite bootstrap resolution for a two-sided test
if p_boot == 0
    p_str = sprintf('p < %.4f',2/Bvalid);
else
    p_str = sprintf('p = %.4f',p_boot);
end


fprintf('Δphi_obs = %.3f rad, circ-mean = %.3f rad, 95%%CI=[%.3f %.3f], %s\n', ...
        dphi_obs, dphi_circ_mean, ci(1), ci(2), p_str);


YLoweff = yyy(1);
yHigheff = yyy(2);
yRangeff = yHigheff-YLoweff;


hold on

dphi_trunc = dphi_valid;


% ---------- KS density on trunc ----------
[ks_f, ks_x] = ksdensity(dphi_trunc);
ks_max = max(ks_f);          % <-- common normalizer
ks_f = ks_f ./ ks_max;       % scaled to peak 1

% ---------- HIST on EXACT same dphi_trunc, normalized to SAME scale ----------
[h_n, h_edges] = histcounts(dphi_trunc,40,'Normalization','pdf');
h_centers = (h_edges(1:end-1)+h_edges(2:end))/2;
h_n = h_n ./ ks_max;         % <-- same division, not by its own max

h_n = h_n*yRangeff*0.25 + YLoweff;
ks_f = ks_f*yRangeff*0.25 + YLoweff;


% fit sine wave to efficacy
thf  = linspace(-pi,pi,200);
yfit_E = bE_obs(1) + bE_obs(2)*cos(thf) + bE_obs(3)*sin(thf);

% fit sine wave to firing rates
yfit_F = bF_obs(1) + bF_obs(2)*cos(thf) + bF_obs(3)*sin(thf);

% shift the plot, so the peak phase of the fr is at zero!
thf_shifted = thf - phiF_obs;
theta_shifted = theta - phiF_obs;

h_obs = plot(theta_shifted, med_eff, 'o--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');

h_fit = plot(thf_shifted, yfit_E, 'm-','LineWidth',2);

% ---- ks density of bootstrap angle diffs

fill([ks_x fliplr(ks_x)], [ks_f zeros(size(ks_f))], ...
     [0.6 0.6 0.6], 'FaceAlpha',1, 'EdgeColor','none');


plot(ks_x, ks_f,'k-','LineWidth',1);

h_mu  = xline(dphi_obs, 'r-','LineWidth',1);

%          'XTickLabel', {'-π','-π/2','0','π/2','π'}, ...
%          'FontName', 'Helvetica', 'FontSize', 11, ...
%          'TickDir', 'out', 'LineWidth', 1.2, 'Box', 'off');


   set(gca, 'XTick', [-pi -pi/2 0 pi/2 pi], ...
         'XTickLabel', {'-\pi','-\pi/2','0','\pi/2','\pi'}, ...
         'TickLabelInterpreter','tex', ...
         'FontName', 'Helvetica', 'FontSize', 11, ...
         'TickDir', 'out', 'LineWidth', 1.2, 'Box', 'off');

  % ---------- LEGEND (only observed eff, fit, and mean Δphi) ----------
leg = legend([h_obs h_fit h_mu], ...
    {'Efficacy','Sine fit','Phase diff.'}, ...
    'Location','northwest','Box','off');


box off; axis tight;

ylim([YLoweff yHigheff])

xlim([-pi pi])


f = 11;
T = 1000/f;
dT = (dphi_obs*T)/(2*pi);

%               dphi_obs, dT, p_str);

txt = sprintf('\\Delta\\phi = %.3f rad\n\\DeltaT = %.2f ms\n%s', ...
              dphi_obs, dT, p_str);

xr = ks_x(end);              % right side of kernel x-range
yr = YLoweff + 0.03*yRangeff;  % just above the grey base

text(xr, yr, txt, ...
     'Interpreter','tex', ...
     'HorizontalAlignment','left', ...
     'VerticalAlignment','bottom', ...
     'FontName','Helvetica','FontSize',10);


    drawnow;

end


set(gcf,'Color','w');

switch frMode
    case 1
        selectionTag = 'PrePostFR';
    case 2
        selectionTag = 'MUA';
    case 3
        selectionTag = 'SUA';
end

figName = sprintf('Phase_resolved_efficacy_%s%s.pdf', selectionTag, figureSuffix);
figPath = 'figures';  % Figure PDF output directory.

exportgraphics(gcf,fullfile(figPath,figName),'ContentType','vector')


%%  HYSTERESIS plot Efficacy vs. MUA Firing Rate


figure('Position',[100 100 800 580]); hold on;
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
set(gcf,'Color','w');

 nexttile(1); hold on;


 map = crameri('romaO');

phaseNorm = mod(theta + pi,2*pi)/(2*pi);
idx = round(phaseNorm*(size(map,1)-1)) + 1;
cmap = map(idx,:);

% 

colormap(gca, map);
clim(gca, [-pi pi]);

% 
% 


% --- Colorbar inside bottom-right corner of this subplot ---
hAx = gca;
axPos = hAx.Position;   % position of current tile

cb = colorbar(hAx);
cb.Label.String = 'Alpha phase (rad)';
cb.Ticks = [-pi -pi/2 0 pi/2 pi];
cb.TickLabels = {'-\pi','-\pi/2','0','\pi/2','\pi'};
cb.TickLabelInterpreter = 'tex';

% Restore axes position because creating a colorbar can shrink it
hAx.Position = axPos;

% Position colorbar relative to this subplot
cb.Units = 'normalized';

cbWidth  = 0.018;
cbHeight = 0.17;
padX = 0.025;
padY = 0.030;

cb.Position = [ ...
    axPos(1) + axPos(3) - cbWidth - padX, ...
    axPos(2) + padY, ...
    cbWidth, ...
    cbHeight];

cb.FontSize = 10;
cb.LineWidth = 0.5;


% --- 1. Plot Error Bars & Path ---
for k = 1:numel(theta)
    line([mean_frS(k) mean_frS(k)], [ci_eff_lo(k) ci_eff_hi(k)], 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5);
    line([ci_frS_lo(k) ci_frS_hi(k)], [med_eff(k) med_eff(k)], 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5);
end
x_loop = [mean_frS, mean_frS(1)];
y_loop = [med_eff,  med_eff(1)];
plot(x_loop, y_loop, 'Color', [0.4 0.4 0.4], 'LineWidth', 1.5);

% --- 2. Plot Datapoints ---
for k = 1:numel(theta)
    plot(mean_frS(k), med_eff(k), 'o', 'MarkerFaceColor', cmap(k,:), 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
    text(mean_frS(k)-0.1, med_eff(k)+0.00018, sprintf(' %.2f\\pi', theta(k)/pi), 'FontSize', 7.5, 'Color', [0.3 0.3 0.3],  'HorizontalAlignment', 'right',  'VerticalAlignment', 'middle');
end

% --- 3. THE FIX: Scale-Aware Circular Arrow ---
xl = xlim; yl = ylim;
cx = mean(mean_frS); cy = mean(med_eff);
rx = (xl(2)-xl(1)) * 0.12; 
ry = (yl(2)-yl(1)) * 0.07;

t_arc = linspace(0.2*pi, 1.8*pi, 100); 
ax = cx + rx*cos(t_arc);
ay = cy + ry*sin(t_arc);
plot(ax, ay, 'Color',  [0.90 0.35 0.30], 'LineWidth', 1.2);

% --- Calculate Visual Tangent ---
% We normalize the differences by the axis range to get the "on-screen" angle
dx_norm = (ax(end) - ax(end-1)) / (xl(2) - xl(1));
dy_norm = (ay(end) - ay(end-1)) / (yl(2) - yl(1));
% We must also account for the ASPECT RATIO of the plot box
p = pbaspect; % Get the plot box aspect ratio
vis_ang_deg = rad2deg(atan2(dy_norm * p(1), dx_norm * p(2)));

text(ax(end), ay(end), '▶', ...
    'Rotation', vis_ang_deg, ...
    'FontSize', 11, 'Color', [0.90 0.35 0.30], 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');


text(cx, cy, 'Alpha cycle', 'Color', [0.90 0.35 0.30], 'FontSize', 10, 'HorizontalAlignment', 'center', 'FontWeight', 'normal');

% --- 4. Formatting ---
xlabel('Firing Rate (spks/s)');
ylabel('Median Efficacy');
title('Synaptic Efficacy Hysteresis Loop');
grid on; set(gca, 'GridAlpha', 0.1, 'TickDir', 'out', 'LineWidth', 1.2);
box off;

switch frMode
    case 1
       axis auto
    case 2
        xlim([2.2 12.6])
ylim([0.00188  0.0048])
    case 3
        axis auto
end


set(gca, ...
    'FontName','Helvetica', ...
    'FontSize',11, ...
    'LineWidth',1.2, ...
    'TickDir','out', ...
    'Box','off')

figName = sprintf('Hysteresis_Plot%s%s.pdf', selectionTag, figureSuffix);
figPath = 'figures';  % Figure PDF output directory.

exportgraphics(gcf,fullfile(figPath,figName),'ContentType','vector')


%% Synaptic gain - Efficacy normalized by target FR


figure('Position',[100 100 800 580]); hold on;
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
set(gcf,'Color','w');

 nexttile(1); hold on;

% Use the same connection selection as in the main efficacy analysis
isExc = poolConDiffPhase.isExcitatoryCon == 1;
hasNaN_inanybin = any(isnan(poolConDiffPhase.peakXcorr_mediPred_c),2);
maskIsLowFR = any(poolConDiffPhase.nSpks_source < 10,2);

% Gain additionally requires a valid, nonzero target FR in every phase bin
validTargetFR = all(isfinite(poolConDiffPhase.fr_target),2) & ...
                all(poolConDiffPhase.fr_target > 0,2);

selGain = isExc & ~hasNaN_inanybin & ~maskIsLowFR & validTargetFR;

eff = poolConDiffPhase.peakXcorr_mediPred_c(selGain,:);
frT = poolConDiffPhase.fr_target(selGain,:);
sessGain = poolConDiffPhase.sessID(selGain);
sessGain = sessGain(:);

% Pairwise gain
ratio = eff ./ frT;

theta = poolConDiffPhase.phaseBinCenters(:);
K = numel(theta);

% Keep current resampling numbers for now
BbootGain = 10000;
BpermGain = Bperm;

% Observed population statistic: median across connections
med_ratio = median(ratio,1);

% Session-cluster bootstrap CI
uniqSessGain = unique(sessGain,'stable');
nSessGain = numel(uniqSessGain);

boot_ratio = nan(BbootGain,K);

% Pre-index gain rows once
rowsGain = cell(nSessGain,1);
for is = 1:nSessGain
    rowsGain{is} = find(strcmp(sessGain,uniqSessGain{is}));
end

% Generate the exact bootstrap session draws serially
bootDrawGain = zeros(nSessGain,BbootGain);
for b = 1:BbootGain
    bootDrawGain(:,b) = randi(nSessGain,[nSessGain 1]);
end

spmd
    theseB_gainBoot = spmdIndex:spmdSize:BbootGain;
    bootGainLocal = nan(numel(theseB_gainBoot),K);

    for ib = 1:numel(theseB_gainBoot)
        b = theseB_gainBoot(ib);
        sampledSessNum = bootDrawGain(:,b);
        idxBoot = vertcat(rowsGain{sampledSessNum});
        bootGainLocal(ib,:) = median(ratio(idxBoot,:),1);
    end
end

for iw = 1:numel(bootGainLocal)
    boot_ratio(theseB_gainBoot{iw},:) = bootGainLocal{iw};
end

clear bootDrawGain bootGainLocal theseB_gainBoot

ci_ratio = prctile(boot_ratio,[2.5 97.5],1);
ci_lo = ci_ratio(1,:);
ci_hi = ci_ratio(2,:);

% Gain phase-modulation tests
% Amplitude: session-wise circular shift
% Rho: session-wise phase-bin permutation

X = [ones(K,1) cos(theta) sin(theta)];

yGain = med_ratio';
bGain = X\yGain;

ampGain_obs = hypot(bGain(2),bGain(3));
[rhoGain_obs,~] = circ_corrcl(theta,yGain);

ampGain_perm = nan(BpermGain,1);
rhoGain_perm = nan(BpermGain,1);

% Generate the exact random shifts and phase-bin permutations serially.
% Reuse rowsGain, which is aligned with uniqSessGain.
shiftRefGain = zeros(BpermGain,nSessGain);
permRefGain = zeros(BpermGain,nSessGain,K);

for b = 1:BpermGain
    shSess = randi(K,nSessGain,1)-1;
    shiftRefGain(b,:) = shSess';

    for is = 1:nSessGain
        permRefGain(b,is,:) = randperm(K);
    end
end

spmd
    theseB_gainPerm = spmdIndex:spmdSize:BpermGain;
    ampGainLocal = nan(numel(theseB_gainPerm),1);
    rhoGainLocal = nan(numel(theseB_gainPerm),1);

    for ib = 1:numel(theseB_gainPerm)
        b = theseB_gainPerm(ib);

        ratio_perm_amp = ratio;
        ratio_perm_rho = ratio;

        for is = 1:nSessGain
            rows = rowsGain{is};

            % Amplitude null: preserve waveform, randomize absolute phase
            sh = shiftRefGain(b,is);
            ratio_perm_amp(rows,:) = ...
                circshift(ratio_perm_amp(rows,:),[0 sh]);

            % Rho null: destroy ordered phase relationship
            % Same permutation for all connections from this session
            rp = reshape(permRefGain(b,is,:),1,K);
            ratio_perm_rho(rows,:) = ratio_perm_rho(rows,rp);
        end

        % Cosine amplitude from circular-shift null
        yB_amp = median(ratio_perm_amp,1)';
        bB = X\yB_amp;
        ampGainLocal(ib) = hypot(bB(2),bB(3));

        % Circular-linear rho from phase-bin permutation null
        yB_rho = median(ratio_perm_rho,1)';
        rhoGainLocal(ib) = circ_corrcl(theta,yB_rho);
    end
end

for iw = 1:numel(ampGainLocal)
    ampGain_perm(theseB_gainPerm{iw}) = ampGainLocal{iw};
    rhoGain_perm(theseB_gainPerm{iw}) = rhoGainLocal{iw};
end

clear shiftRefGain permRefGain ampGainLocal rhoGainLocal theseB_gainPerm

% Amplitude p-value
count_amp = sum(ampGain_perm >= ampGain_obs);
p_ampGain = (count_amp + 1)/(BpermGain + 1);
p_ampGain_str = sprintf('= %.3g',p_ampGain);

% Rho p-value
count_rho = sum(rhoGain_perm >= rhoGain_obs);
p_rhoGain = (count_rho + 1)/(BpermGain + 1);
p_rhoGain_str = sprintf('= %.3g',p_rhoGain);

fprintf(['[Gain] n = %d connections, %d sessions | ' ...
         'Cosine amp = %.4g, p %s (circshift) | ' ...
         'rho = %.4f, p %s (phase-bin perm)\n'], ...
         size(ratio,1),nSessGain, ...
         ampGain_obs,p_ampGain_str, ...
         rhoGain_obs,p_rhoGain_str);


% Plot median and session-cluster bootstrap CI
ok = ~(isnan(ci_lo) | isnan(ci_hi));

fill([theta(ok)' fliplr(theta(ok)')], ...
     [ci_lo(ok) fliplr(ci_hi(ok))], ...
     [0.4 0.4 0.4], ...
     'FaceAlpha',0.15,'EdgeColor','none');

plot(theta,med_ratio,'k-','LineWidth',1.5);

xlabel('\alpha phase (rad)','Interpreter','tex');
ylabel('Normalized efficacy ((spikes/s)^{-1})','Interpreter','tex');
title('Gain (Efficacy / FR_{postsyn})','Interpreter','tex');

set(gca, ...
    'XTick',[-pi -pi/2 0 pi/2 pi], ...
    'XTickLabel',{'-\pi','-\pi/2','0','\pi/2','\pi'}, ...
    'TickLabelInterpreter','tex', ...
    'FontName','Helvetica', ...
    'FontSize',11, ...
    'TickDir','out', ...
    'LineWidth',1.2, ...
    'Box','off');

axis tight;
axis padded;
box off;

% Phase delay between gain and MUA firing rate
% Uses the same MUA reference as the efficacy phase-delay analysis

frMUA_delay = poolConDiffPhase.fr_muaAll;
sessMUA_delay = poolConDiffPhase.sessID_MUA(:);
mean_frMUA_delay = mean(frMUA_delay,1);

% Save figure

figName = sprintf('Synaptic_gain_%s%s.pdf', selectionTag, figureSuffix);

figPath = ...
    'figures';  % Figure PDF output directory.

exportgraphics(gcf,fullfile(figPath,figName), ...
    'ContentType','vector');
% Observed phases
bGain_delay = X\med_ratio';
phiGain_obs = atan2(bGain_delay(3),bGain_delay(2));

bMUA_delay = X\mean_frMUA_delay';
phiMUA_obs = atan2(bMUA_delay(3),bMUA_delay(2));

dphiGain_obs = atan2(sin(phiGain_obs-phiMUA_obs), ...
                     cos(phiGain_obs-phiMUA_obs));

% Session-cluster bootstrap of phase difference
BdelayGain = 10000;
rng(3)

dphiGain_boot = nan(BdelayGain,1);

% Include all sessions contributing either gain or MUA data
allSessDelay = unique([sessGain; sessMUA_delay],'stable');
allSessDelay = allSessDelay(~cellfun(@isempty,allSessDelay));
nSessDelay = numel(allSessDelay);

% Pre-index gain and MUA rows for each session in the union
rowsGainDelay = cell(nSessDelay,1);
rowsMUADelay = cell(nSessDelay,1);

for is = 1:nSessDelay
    rowsGainDelay{is} = find(strcmp(sessGain,allSessDelay{is}));
    rowsMUADelay{is} = find(strcmp(sessMUA_delay,allSessDelay{is}));
end

% Generate the exact bootstrap session draws serially after rng(3)
bootDrawGainDelay = zeros(nSessDelay,BdelayGain);
for b = 1:BdelayGain
    bootDrawGainDelay(:,b) = randi(nSessDelay,[nSessDelay 1]);
end

spmd
    theseB_gainDelay = spmdIndex:spmdSize:BdelayGain;
    dphiGainLocal = nan(numel(theseB_gainDelay),1);

    for ib = 1:numel(theseB_gainDelay)
        b = theseB_gainDelay(ib);
        sampledSessNum = bootDrawGainDelay(:,b);

        idxGain = vertcat(rowsGainDelay{sampledSessNum});
        idxMUA = vertcat(rowsMUADelay{sampledSessNum});

        if isempty(idxGain) || isempty(idxMUA)
            continue
        end

        yGainB = median(ratio(idxGain,:),1)';
        yMUAB = mean(frMUA_delay(idxMUA,:),1)';

        bGainB = X\yGainB;
        bMUAB = X\yMUAB;

        phiGainB = atan2(bGainB(3),bGainB(2));
        phiMUAB = atan2(bMUAB(3),bMUAB(2));

        d = phiGainB-phiMUAB;
        dphiGainLocal(ib) = atan2(sin(d),cos(d));
    end
end

for iw = 1:numel(dphiGainLocal)
    dphiGain_boot(theseB_gainDelay{iw}) = dphiGainLocal{iw};
end

clear bootDrawGainDelay dphiGainLocal theseB_gainDelay

dphiGain_boot = dphiGain_boot(~isnan(dphiGain_boot));
BdelayValid = numel(dphiGain_boot);

ci_dphiGain = prctile(dphiGain_boot,[2.5 97.5]);

% Two-sided percentile-bootstrap test against delta-phi = 0
nPos = sum(dphiGain_boot > 0);
nNeg = sum(dphiGain_boot < 0);
nZero = sum(dphiGain_boot == 0);

p_delayGain = 2 * min((nPos + 0.5*nZero)/BdelayValid, ...
                      (nNeg + 0.5*nZero)/BdelayValid);
p_delayGain = min(1,p_delayGain);

% Finite bootstrap resolution for a two-sided test
if p_delayGain == 0
    p_delayGain_str = sprintf('p < %.4f',2/BdelayValid);
else
    p_delayGain_str = sprintf('p = %.4f',p_delayGain);
end

% Convert phase delay to time at 11 Hz
fAlpha = 11;
Talpha_ms = 1000/fAlpha;

dTGain_ms = dphiGain_obs*Talpha_ms/(2*pi);
ci_dTGain_ms = ci_dphiGain*Talpha_ms/(2*pi);

fprintf(['[Gain delay vs MUA] Δphi = %.3f rad, 95%% CI [%.3f %.3f] | ' ...
         'ΔT = %.2f ms, 95%% CI [%.2f %.2f] ms | %s\n'], ...
         dphiGain_obs,ci_dphiGain(1),ci_dphiGain(2), ...
         dTGain_ms,ci_dTGain_ms(1),ci_dTGain_ms(2), ...
         p_delayGain_str);
