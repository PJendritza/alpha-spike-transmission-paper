function [con] = getSignifPeaks_CCG(cfg)
%GETSIGNIFPEAKS_CCG Identifies significant peaks in cross-correlograms.
%   This function corrects the cross-correlogram (CCG) by subtracting a shift
%   predictor, then tests for significance by comparing against a noise
%   distribution. It extracts significant peaks within a defined search window
%   and stores peak times and values in the output structure.
%
%   Inputs:
%       con - Struct containing CCG data and associated parameters.
%       cfg - Configuration struct with file paths and session information.
%
% Patrick Jendritza, August 2024


%% load the data

% define file name for saving an loading
fileName =   [cfg.sessionID  '_' 'staConData'  '.mat'];
baseDir = fullfile( cfg.codeDir, 'statistics', 'output');
folderName = cfg.sessionID;
% Full path to the target directory
targetDirStats = fullfile(baseDir, folderName);
load(fullfile(targetDirStats, fileName), 'con')
disp([fileName ' loaded.'])


%% Subtract the shift predictor and test for significance
% see https://www.nature.com/articles/s41586-020-03171-x#Sec5
con.STAoutMulti_corrected = con.STAoutMulti-con.STAoutMulti_shiftPred_conv;  % shift predictor corrected

con.STAoutMulti_median_orrected = con.STAoutMulti-con.STAoutMulti_medianPred;  % median corrected

% define the search window for the peak
searchWin_ms = 15; % in ms right of center
searchWin_inds = con.lagsSTA_ms>=0 & con.lagsSTA_ms<=searchWin_ms;

% find the noise distribution (i.e. baseline times)
ndblLim_ms = 50; % take datapoints smaller than -50 ms and larger then 50ms (as in previous papers)
ndbl_inds = con.lagsSTA_ms<-ndblLim_ms | con.lagsSTA_ms>ndblLim_ms;

STAoutMulti_ndbl = con.STAoutMulti_corrected(:,ndbl_inds,:);

% define std threshold for significance
sdtThreshold = 7;
con.sdtThreshold = sdtThreshold;

% get standard deviation of the noise distribution
ndbl_STD = squeeze(std(STAoutMulti_ndbl, 0 , 2));

% dont take cases where the SDT is zero (no spikes)
ndbl_STD(ndbl_STD==0) = NaN;


%% Subtract the median predictor and test for significance

con.STAoutMulti_median_orrected = con.STAoutMulti-con.STAoutMulti_medianPred;  % median corrected

% define the search window for the peak
searchWin_ms = 15; % in ms right of center
searchWin_inds = con.lagsSTA_ms>=0 & con.lagsSTA_ms<=searchWin_ms;

% find the noise distribution (i.e. baseline times)
ndblLim_ms = 50; % take datapoints smaller than -50 ms and larger then 50ms (as in previous papers)
ndbl_inds = con.lagsSTA_ms<-ndblLim_ms | con.lagsSTA_ms>ndblLim_ms;

STAoutMulti_ndbl_med = con.STAoutMulti_median_orrected(:,ndbl_inds,:);

% define std threshold for significance
sdtThreshold_med = 7;
con.sdtThreshold_med = sdtThreshold_med;

% get standard deviation of the noise distribution
ndbl_STD_med = squeeze(std(STAoutMulti_ndbl_med, 0 , 2));

% dont take cases where the SDT is zero (no spikes)
ndbl_STD_med(ndbl_STD_med==0) = NaN;

%% get the raw baseline spike probability of the noise distribution section

STAoutMulti_ndbl = con.STAoutMulti(:,ndbl_inds,:);

% get mean 
ndbl_mean_rawprob = squeeze(mean(STAoutMulti_ndbl, 2));

%%

isSignBins = false(size(con.STAoutMulti_corrected));
isSignBins_inhibitory = false(size(con.STAoutMulti_corrected));

maxSTA_T = [];
minSTA_T = [];
isSignSTA = [];
isSignSTA_inhibitory  = [];
maxSTA_Val_raw = [];
minSTA_Val_raw = [];
maxSTA_Val_cor = [];
minSTA_Val_cor = [];
maxSTA_Val_cor_med = [];
minSTA_Val_cor_med = [];

n_cluSelXcorr = numel(con.thisUID_A_vec);

for iA =  1:n_cluSelXcorr %
    for iB =   1:n_cluSelXcorr %15

        if iA~=iB % not for autocorr

            thisSTA_raw = squeeze(con.STAoutMulti (iA, :, iB)); % not corrected
            thisSTA_cor =  squeeze(con.STAoutMulti_corrected(iA, :, iB));  % shift predictor corrected
            thisSTA_cor_med =  squeeze(con.STAoutMulti_median_orrected(iA, :, iB));  % median predictor corrected
            thisndbl_STD = ndbl_STD(iA, iB); % baseline std (aka noise distribution) of the shift predictor corrected signal
            thisndbl_STD_med = ndbl_STD_med(iA, iB); % baseline std (aka noise distribution) of the median corrected signal

            isSignBins(iA, :, iB)            = thisSTA_cor >  sdtThreshold*thisndbl_STD & thisSTA_cor_med >  sdtThreshold_med*thisndbl_STD_med & searchWin_inds; % significant if > X std over noise distribution (of the shift predictor corrected signal and of the median corrected signal) and if within +- search window
            isSignBins_inhibitory(iA, :, iB) = thisSTA_cor <- sdtThreshold*thisndbl_STD & thisSTA_cor_med <- sdtThreshold_med*thisndbl_STD_med & searchWin_inds; % significant if < -X std over noise distribution (of the shift predictor corrected signal and of the median corrected signal) and if within +- search window

            if any(isSignBins(iA, :, iB))

                isSignSTA(iA, iB) = true;

                % find the peak time thisSTA_corr
                tmpoSTA = thisSTA_cor;
                tmpoSTA(~isSignBins(iA, :, iB)) = NaN;
                [maxSTA_Val_cor(iA, iB), maxSTA_Ind] = max(tmpoSTA);
                maxSTA_T(iA, iB) = con.lagsSTA_ms(maxSTA_Ind); % peak time of maximum significant value
                % also get the peak value of the thisSTA_corr_med
                maxSTA_Val_cor_med(iA, iB) = thisSTA_cor_med(maxSTA_Ind);
                % also get the peak value of the thisSTA_raw
                maxSTA_Val_raw(iA, iB) = thisSTA_raw(maxSTA_Ind);

            else
                isSignSTA(iA, iB) = false;
                maxSTA_T(iA, iB) = NaN;
                maxSTA_Val_cor(iA, iB) = NaN;
            end

            if any(isSignBins_inhibitory(iA, :, iB))
                isSignSTA_inhibitory(iA, iB) = true;
                % find the thougth time
                tmpoSTA = thisSTA_cor_med;
                tmpoSTA(~isSignBins_inhibitory(iA, :, iB)) = NaN;
                [minSTA_Val_cor(iA, iB), minSTA_Ind] = min(tmpoSTA);
                minSTA_T(iA, iB) = con.lagsSTA_ms(minSTA_Ind); % peak time of minimum significant value
                % also get the neg peak value of the thisSTA_corr_med
                minSTA_Val_cor_med(iA, iB) = thisSTA_cor_med(minSTA_Ind);
                % also get the neg peak value of the thisSTA_raw
                minSTA_Val_raw(iA, iB) = thisSTA_raw(minSTA_Ind);


                % 
                % pause


            else
                isSignSTA_inhibitory(iA, iB) = false;
                minSTA_T(iA, iB) = NaN;
                minSTA_Val_cor(iA, iB) = NaN;
                minSTA_Val_cor_med(iA, iB) = NaN;
                minSTA_Val_raw(iA, iB) = NaN;
            end

        else % for autocorr case
            maxSTA_Val_cor(iA, iB) = NaN;
            minSTA_Val_cor(iA, iB) = NaN;
            maxSTA_Val_cor_med(iA, iB) = NaN;
            minSTA_Val_cor_med(iA, iB) = NaN;
            maxSTA_Val_raw(iA, iB) = NaN;
            minSTA_Val_raw(iA, iB) = NaN;
            isSignSTA(iA, iB) = NaN;
            isSignSTA_inhibitory(iA, iB) = NaN;
            maxSTA_T(iA, iB) = NaN;
            minSTA_T(iA, iB) = NaN;

        end
    end
end
%

%%


% copy to struct

con.searchWin_ms = searchWin_ms;
con.ndblLim = ndblLim_ms;
con.ndbl_mean_rawprob = ndbl_mean_rawprob;
con.isSignSTA = isSignSTA;
con.isSignSTA_inhibitory = isSignSTA_inhibitory;
con.isSignBins = isSignBins;
con.isSignBins_inhibitory = isSignBins_inhibitory;
con.maxSTA_T = maxSTA_T;
con.maxSTA_Val_raw = maxSTA_Val_raw;
con.maxSTA_Val_cor = maxSTA_Val_cor;
con.maxSTA_Val_cor_med = maxSTA_Val_cor_med;
con.minSTA_T = minSTA_T;
con.minSTA_Val_raw = minSTA_Val_raw;
con.minSTA_Val_cor = minSTA_Val_cor;
con.minSTA_Val_cor_med = minSTA_Val_cor_med;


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
