function [con] = getConnectivitySTA(cfg, clu, tr)
%% Single-unit functional connectivity
% Compute normalized CCGs for all directed unit pairs.
% Patrick Jendritza August 2024


% dependencies
addpath statistics
addpath analysis_connectivity

rng(1) % for reproducibility when shuffling


%%
% make selection


% Select units that meet the quality and depth criteria.
cluSel =     clu.ch<cfg.topChanM & clu.ch>cfg.botChanM & clu.n_spikes>1000 & ~clu.isDoublCountedUnit & clu.pctRefr<2;

disp([num2str(sum(cluSel)) ' clusters selected.'])

thisUID_A_vec = clu.cluster_id(cluSel==1);
thisUID_B_vec = thisUID_A_vec;
n_cluSelXcorr = numel(thisUID_A_vec);

thisUID_vec = clu.cluster_id(cluSel==1); % vector of unit IDs
thisUInd_vec = find(cluSel==1); % vector of unit indices
nUnits = numel(thisUID_vec);

%%  parameters

binWidth = 0.0005; % in seconds, bin width for cross-correlation / spike triggered average
upFactor = 0.001/binWidth; % upsampling factor to achieve binwidth

offset_ms = 100; % CCG lag limit on each side, in ms.
offset = offset_ms*upFactor; % window to left and right from the spike times (in samples)

lagsSTA = -offset:offset; % vector of time lags, relative to spike times in sample

lagsSTA_ms = lagsSTA/upFactor;

nLags = numel(lagsSTA);


%% Compute normalized CCGs from spike times


%%%%%%%%%%%%%%

STAoutMulti = nan(nUnits, nLags, nUnits);
sourceNeuronID = nan(nUnits, nUnits);
targetNeuronID = nan(nUnits, nUnits);

for iA =  1:n_cluSelXcorr 

    prtString =  [' Unit ' num2str(iA) '/' num2str(n_cluSelXcorr) '  from session ' cfg.sessionID ' '];
    fprintf('%s', prtString);

    UID_A = thisUInd_vec(iA);
    spkT_A = clu.spkTU{UID_A};
    
    for iB =   1:n_cluSelXcorr 

    UID_B = thisUInd_vec(iB);
    spkT_B = clu.spkTU{UID_B};

    [STAoutMulti(iB, : , iA), ~] = compute_CCG(spkT_A, spkT_B, binWidth, offset, 'normalized'); 

    sourceNeuronID(iB, iA) = thisUID_vec(iA);
    targetNeuronID(iB, iA) = thisUID_vec(iB);

    end
    fprintf(repmat('\b',1,length(prtString)))
end
toc


% 

%% get shift predictor via convolution of the CCG with a triangular window (equivalent to shuffling, see https://doi.org/10.1016/j.jneumeth.2008.12.029)

% Define the window type: 'gaussian', 'triangular', or 'box'
window_type = 'triangular';
padding_type = 'antisymmetric';
W_ms = 5; % Triangular predictor window parameter, in ms. See https://elifesciences.org/articles/79322.
W = (W_ms * upFactor) + 1; % scaled to sampling rate

STAoutMulti_shiftPred_conv = [];

for iA =  1:n_cluSelXcorr %
    for iB =   1:n_cluSelXcorr %15
    STAoutMulti_shiftPred_conv(iA, :, iB) = compute_predictor_CCHconv(STAoutMulti(iA, : , iB), W, window_type, padding_type);
    end
end


%% get a outlier-removal predictor via median filtering of the CCG 

% Define the window type: 'gaussian', 'triangular', or 'box'
padding_type = 'antisymmetric';
W_ms = 10; %
W = (W_ms * upFactor) + 1; % scaled to sampling rate

STAoutMulti_medianPred = [];

for iA =  1:n_cluSelXcorr %
    for iB =   1:n_cluSelXcorr %15
    STAoutMulti_medianPred(iA, :, iB) = compute_predictor_CCHmed(STAoutMulti(iA, : , iB), W, padding_type);
    end
end


%% prepare data and save it

con.sessionID = cfg.sessionID;
con.sessionDate = cfg.sessionDate;
con.datapath = cfg.datapath;
con.cluSel = cluSel;
con.thisUID_vec = thisUID_vec;
con.thisUID_A_vec = thisUID_A_vec;
con.thisUID_B_vec = thisUID_B_vec;
con.window_type = window_type;
con.W_ms = W_ms;
con.binWidth = binWidth;
con.upFactor = upFactor;
con.offset_ms = offset_ms;
con.offset = offset;
con.lagsSTA = lagsSTA;
con.lagsSTA_ms = lagsSTA_ms;
con.nLags = nLags;
con.STAoutMulti = STAoutMulti;
con.STAoutMulti_shiftPred_conv = STAoutMulti_shiftPred_conv;
con.STAoutMulti_medianPred = STAoutMulti_medianPred;

con.sourceNeuronID = sourceNeuronID;
con.targetNeuronID = targetNeuronID;

con.spike_position_median_Y = clu.spike_position_median_Y(cluSel);
con.spike_position_median_X = clu.spike_position_median_X(cluSel);

if isfield(clu, 'sink_ch')
    con.sink_ch = clu.sink_ch;
else
    con.sink_ch = NaN;
    warning('Missing CSD sink channel for %s.', cfg.sessionID);
end


% save the data
saveDataOpt = true;
if  saveDataOpt
    % define file name for saving an loading
    fileName =   [cfg.sessionID  '_' 'staConData'  '.mat'];
    baseDir = fullfile( cfg.codeDir, 'statistics', 'output');
    folderName = cfg.sessionID; 
    % Full path to the target directory
    targetDirStats = fullfile(baseDir, folderName);
    save(fullfile(targetDirStats, fileName), 'con', '-v7.3')
    disp([fileName ' saved.'])
end


end
