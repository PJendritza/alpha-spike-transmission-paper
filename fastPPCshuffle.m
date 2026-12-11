% Fast version of PPC shuffle estimation by vectorizing trial shuffling

function [PPC, PPCSE, freq, PPCnull] = fastPPCshuffle(spks, lfp, Params)
% Inputs:
% - spks: [trials x time] binary spike train
% - lfp:  [trials x time] raw LFP
% - Params: struct with PPC settings
% - nShuffle: number of trial-shuffle iterations

% Outputs:
% - PPC: original PPC estimate
% - PPCSE: bootstrapped standard error
% - freq: frequency axis
% - PPCnull: [nShuffle x nFreq] null distribution PPCs

% P. Jendritza July 2025

Fs = Params.Fs;
nfft = Params.nfft;
fpass = Params.fpass;

[nTrials, nSamples] = size(lfp);
[freq, findx] = getfgrid(Fs, nfft, fpass);
nFreq = length(freq);

% Get spike times
[I,J] = find(spks);
nSpikes = numel(I);

% Choose fixed window method for simplicity
T = Params.LFPwin / 1000;
winSamples = round(T * Fs);
halfWin = floor(winSamples / 2);

% Precompute tapered LFP segments around spikes
segLen = 2 * halfWin + 1;
hannWin = hann(segLen);
LFPSeg = nan(nSpikes, segLen);

for i = 1:nSpikes
    if J(i)-halfWin >= 1 && J(i)+halfWin <= nSamples
        x = lfp(I(i), J(i)-halfWin:J(i)+halfWin);
        x = x - mean(x);
        LFPSeg(i,:) = x .* hannWin';
    end
end

% Remove NaNs
valid = all(~isnan(LFPSeg),2);
LFPSeg = LFPSeg(valid,:);
I = I(valid);
nSpikes = size(LFPSeg,1);

% FFT
LFPfft = fft(LFPSeg, nfft, 2);
LFPfft = LFPfft(:, findx);

% Compute original PPC
Z = LFPfft ./ abs(LFPfft);
sumZ = nansum(Z);
PPC = abs(sumZ).^2 - nSpikes;
PPC = PPC ./ (nSpikes * (nSpikes-1));
PPC = real(PPC);

% Bootstrap Error Estimation: SE or CI
if Params.ploterror
    nBoot = Params.nBoot;
    PPCboot = nan(nBoot, nFreq);
    for b = 1:nBoot
        idx = randsample(nSpikes, nSpikes, true);
        Zb = Z(idx,:);
        sumZb = sum(Zb);
        PPCboot(b,:) = (abs(sumZb).^2 - nSpikes) / (nSpikes*(nSpikes-1));
    end

    switch lower(Params.errorType)
        case 'se'
            PPCSE = std(PPCboot);
        case 'ci95'
            PPCSE = prctile(PPCboot, [2.5 97.5]);
        case 'ci99'
            PPCSE = prctile(PPCboot, [0.5 99.5]);
        otherwise
            warning('Unknown error type. Defaulting to SE.');
            PPCSE = std(PPCboot);
    end
else
    PPCSE = nan(size(PPC));
end


% Null PPC via shuffle
nShuffle = Params.nShuffle;
PPCnull = nan(nShuffle, nFreq);
for s = 1:nShuffle
    LFPSeg_shuf = nan(nSpikes, segLen);

    switch lower(Params.shuffleMethod)
        case 'trial'
            perm = randperm(nTrials);
            I_shuf = perm(I);
            for i = 1:nSpikes
                if J(i)-halfWin >= 1 && J(i)+halfWin <= nSamples
                    x = lfp(I_shuf(i), J(i)-halfWin:J(i)+halfWin);
                    x = x - mean(x);
                    LFPSeg_shuf(i,:) = x .* hannWin';
                end
            end

        case 'circshift'
            shift = randi([halfWin, nSamples-halfWin], nTrials, 1);
            for i = 1:nSpikes
                shufLFP = circshift(lfp(I(i),:), shift(I(i)));
                if J(i)-halfWin >= 1 && J(i)+halfWin <= nSamples
                    x = shufLFP(J(i)-halfWin:J(i)+halfWin);
                    x = x - mean(x);
                    LFPSeg_shuf(i,:) = x .* hannWin';
                end
            end

        otherwise
            error('Unknown shuffle method. Use "trial" or "circshift".');
    end

    % Compute PPC for shuffle
    valid = all(~isnan(LFPSeg_shuf),2);
    Zshuf = fft(LFPSeg_shuf(valid,:), nfft, 2);
    Zshuf = Zshuf(:, findx);
    Zshuf = Zshuf ./ abs(Zshuf);
    sumZs = nansum(Zshuf);
    PPCnull(s,:) = real((abs(sumZs).^2 - sum(valid)) / (sum(valid)*(sum(valid)-1)));
end


end

function [f,findx]=getfgrid(Fs,nfft,fpass)
% Helper function that gets the frequency grid associated with a given fft based computation
% Called by spectral estimation routines to generate the frequency axes
% Usage: [f,findx]=getfgrid(Fs,nfft,fpass)
% Inputs:
% Fs        (sampling frequency associated with the data)-required
% nfft      (number of points in fft)-required
% fpass     (band of frequencies at which the fft is being calculated [fmin fmax] in Hz)-required
% Outputs:
% f         (frequencies)
% findx     (index of the frequencies in the full frequency grid). e.g.: If
% between 0 and 500 (i.e. Fs/2) Hz. Now if fpass=[0 100], findx will
% contain the indices in the frequency grid corresponding to frequencies <
% 100 Hz. In the case fpass=[0 500], findx=[1 512].
if nargin < 3; error('Need all arguments'); end;
df=Fs/nfft;
f=0:df:Fs; % all possible frequencies
f=f(1:nfft);
if length(fpass)~=1;
    findx=find(f>=fpass(1) & f<=fpass(end));
else
    [fmin,findx]=min(abs(f-fpass));
    clear fmin
end;
f=f(findx);

end
