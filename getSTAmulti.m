function [ STAout ] = getSTAmulti( lcs, offset, contDataMulti)

% Same as getSTA but computed for multiple spike trains simultaneously (more memory but much faster).
% Fast, fully vectorized spike-triggered average (STA)
%
% lcs: locations (indices) of spikes
% offset: number of samples before and after each spike to include in STA
% contData: continuous data signal [chn x timesteps]
% Patrick Jendritza August 2024
%

nSignals = size(contDataMulti, 1); % number of rows (neurons computed simultan)
nElem = size(contDataMulti, 2); % number of colums (spike time bin per neuron)


if max(lcs)+offset>=nElem
    lcs((lcs)+offset>=nElem)=[];
     warning('not all locations could be triggered... data too short (at end)')
end

if min(lcs)<=offset
    lcs((lcs)<=offset)=[];
     warning('not all locations could be triggered... data too short (at beginning)')
end

STAoffset = single([-offset:offset]);
nOffsets = numel(STAoffset);

lcs = single(lcs);
nlcs = numel(lcs);

STAlocs = fliplr(repmat(lcs',[1 numel(STAoffset)])-repmat(STAoffset,[numel(lcs'),1]));


STAout = contDataMulti([1:nSignals]' ,STAlocs');
STAout = reshape(STAout, nSignals, nOffsets, nlcs);


STAout = nanmean(STAout, 3); % Calculate the mean to get the STA
end
