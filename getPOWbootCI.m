function [CI_low, CI_up] = getPOWbootCI(data, nBoot, percentiles)
% Compute bootstrap confidence intervals for the mean of a 3D matrix along 3rd dim. Used for the mean of pow.data
% INPUTS:
%   data        - 3D array [rows x cols x samples]
%   nBoot       - number of bootstrap iterations
%   percentiles - 1x2 vector with lower and upper percentiles (e.g., [1 99])
%
% OUTPUTS:
%   CI_low, CI_up - lower and upper CI bounds (2D matrices)

% P. Jendritza July 2025

[nRows, nCols, nSamples] = size(data);
bootMeans = zeros(nBoot, nRows, nCols);
rng(42);  % fixed seed for reproducibility

for b = 1:nBoot
    if mod(b, 50) == 0
        fprintf('Bootstrap iteration %d / %d\n', b, nBoot);
    end
    idx = randsample(nSamples, nSamples, true);
    bootData = data(:, :, idx);
    bootMeans(b, :, :) = mean(bootData, 3);
end

CI_low = squeeze(prctile(bootMeans, percentiles(1), 1));
CI_up  = squeeze(prctile(bootMeans, percentiles(2), 1));


end
