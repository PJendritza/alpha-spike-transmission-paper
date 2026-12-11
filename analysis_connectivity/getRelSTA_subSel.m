function [sta_curve, lags] = getRelSTA_subSel(spkTs_1, spkTs_2, validTs_from, validTs_to, window_s, tbin, mode)
%GETRELSTA_SUBSEL Computes a spike-triggered average (STA)-based cross-correlogram with temporal sub-selection.
%
%   This function estimates the average firing rate of target spikes (spkTs_2)
%   relative to reference spikes (spkTs_1) by aligning all spkTs_2 to each
%   reference spike and histogramming their relative timing with high temporal
%   resolution.
%
%   Compared to a traditional cross-correlogram, this method avoids binning the
%   spike trains in advance and uses precise spike time differences. In addition,
%   it supports sub-selection of time intervals via a list of valid epochs,
%   allowing exclusion of behaviorally irrelevant or noisy periods.
%
%   Unlike the slower matrix-based implementation, this version accumulates the
%   histogram across spikes directly for higher performance while retaining
%   support for optional temporal masking.
%
% Inputs:
%   spkTs_1       - vector of reference spike times (in seconds)
%   spkTs_2       - vector of target spike times (in seconds)
%   validTs_from  - vector of start times of valid intervals
%   validTs_to    - vector of end times of valid intervals (same length as validTs_from)
%   window_s      - half-window size for the STA (e.g., 0.1 means ±100 ms)
%   tbin          - bin width (in seconds, e.g., 0.001 = 1 ms bins)
%   mode          - either 'NaN' or 'keep':
%                    'NaN'  - bins outside valid intervals are excluded (set to NaN)
%                    'keep' - include all bins unconditionally
%
% Outputs:
%   sta_curve     - average spike histogram (spike count per bin per reference spike)
%   lags          - time lag vector (in seconds), centered at 0
%
% Example:
%   [sta, lags] = getRelSTA_subSel(spk1, spk2, [0 5], [2 10], 0.1, 0.001, 'NaN');
%
% Notes:
% - All reference spikes are pre-filtered to fall within valid intervals.
% - In 'NaN' mode, histogram bins falling outside valid epochs are excluded
%   from the average on a per-bin basis.
% - In 'keep' mode, all bins are included regardless of epoch constraints.
%
% P. Jendritza, July 2025

nBins = round(window_s / tbin);
binEdges = (-nBins : nBins) * tbin;
edges = [binEdges - tbin/2, binEdges(end) + tbin/2];
lags = edges(1:end-1) + tbin/2;

spkTs_1 = spkTs_1(:);
spkTs_2 = sort(spkTs_2(:));  % sorted for sliding window

% --- Filter reference spikes

    valid_mask = false(size(spkTs_1));
    for e = 1:numel(validTs_from)
        valid_mask = valid_mask | (spkTs_1 >= validTs_from(e) & spkTs_1 < validTs_to(e));
    end
    spkTs_1 = spkTs_1(valid_mask);


nBinsTotal = length(lags);
sta_accum = zeros(1, nBinsTotal);
bin_counts = zeros(1, nBinsTotal);  % only used in 'NaN' mode

j_low = 1;
j_high = 1;

for i = 1:length(spkTs_1)
    t0 = spkTs_1(i);
    tMin = t0 + edges(1);
    tMax = t0 + edges(end);

    while j_low <= length(spkTs_2) && spkTs_2(j_low) < tMin
        j_low = j_low + 1;
    end
    while j_high <= length(spkTs_2) && spkTs_2(j_high) <= tMax
        j_high = j_high + 1;
    end

    if j_low >= j_high, continue; end

    rel_times = spkTs_2(j_low:j_high-1) - t0;
    tmp_hist = histcounts(rel_times, edges);

    switch mode
        case 'NaN'
            abs_centers = lags + t0;
            mask = false(1, nBinsTotal);
            for e = 1:length(validTs_from)
                in_range = abs_centers >= validTs_from(e) & abs_centers < validTs_to(e);
                mask = mask | in_range;
            end
            sta_accum(mask) = sta_accum(mask) + tmp_hist(mask);
            bin_counts(mask) = bin_counts(mask) + 1;

        case 'keep'
            sta_accum = sta_accum + tmp_hist;

        otherwise
            error('Unknown mode: use "NaN" or "keep".');
    end
end

% Finalize STA
if strcmp(mode, 'NaN')
    sta_curve = sta_accum ./ bin_counts;
    sta_curve(bin_counts == 0) = NaN;
else
    sta_curve = sta_accum / length(spkTs_1);
end

end
