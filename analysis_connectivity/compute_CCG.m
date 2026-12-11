function [K,T,lags] = compute_CCG(st2,st1,tbin,nbins,mode)
% compute_CCG – cross-correlogram as raw counts or per-reference-spike probabilities
%   K    : CCG values (raw counts, probabilities, or overlap-normalized)
%   T    : recording span (s)
%   lags : bin centers (s)
%
% Usage:
%   K = compute_CCG(referenceSpikes, targetSpikes);  % raw counts
%   P = compute_CCG(referenceSpikes, targetSpikes, 1e-3, 500, 'normalized');
%   Normalization uses the eligible reference spike count at each lag.

if nargin<3 || isempty(tbin),  tbin  = 1/1000; end    % 1 ms bins
if nargin<4 || isempty(nbins), nbins = 500;    end
if nargin<5 || isempty(mode),  mode  = 'raw';  end    % default = raw

st1 = sort(st1(:));   st2 = sort(st2(:));
if isempty(st1) || isempty(st2)
    K = zeros(1,2*nbins+1);  T = 0;  if nargout>2, lags=[]; end, return
end

nbins_eff = nbins + 1;                             % 1 bin padding to deal with edge issues 
dt   = nbins_eff * tbin;                           % max lag one side
T    = max(st1(end),st2(end)) - min(st1(1),st2(1)); % total recording duration
lags_eff = (-nbins_eff:nbins_eff) * tbin;

% ---------- Sliding-window histogram (raw counts) ----------
ilow = 1;  ihigh = 1;  K_eff = zeros(1, 2*nbins_eff + 1);
for j = 1:numel(st2)
    while ihigh <= numel(st1) && st1(ihigh) <= st2(j) + dt, ihigh = ihigh + 1; end
    while ilow  <= numel(st1) && st1(ilow)  <  st2(j) - dt, ilow  = ilow + 1; end
    if ilow > numel(st1), break, end
    for k = ilow:ihigh-1
        ibin = round((st1(k) - st2(j)) / tbin);        % xcorr sign
        idx  = ibin + nbins_eff + 1;
        if idx >= 1 && idx <= numel(K_eff),  K_eff(idx) = K_eff(idx) + 1; end
    end
end

% ---------- Normalization Modes ----------
if strcmpi(mode,'normalized')
    absLag = abs(lags_eff);
    valid = (st2 >= st2(1)+absLag) & (st2 <= st2(end)-absLag); % N×L logical
    NA    = sum(valid,1);              % effective reference-spike count
    K_eff = K_eff ./ max(NA,1);        % avoid div-by-zero

end


% ---------- Truncate padded bins ----------
K    = K_eff(2:end-1);
lags = lags_eff(2:end-1);

end
