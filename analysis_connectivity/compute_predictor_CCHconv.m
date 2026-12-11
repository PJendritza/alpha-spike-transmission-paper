function predictor_CCH = compute_predictor_CCHconv(raw_CCH, W, window_type, padding_type)
% Compute the predictor CCH using a box, triangular, or Gaussian window.
%
% Inputs:
%   - raw_CCH: The raw cross-correlation histogram (CCH)
%   - W: The window width (must be an odd integer)
%   - window_type: The type of window to use ('box', 'triangular', 'gaussian')
%   - padding_type: The type of padding to use ('symmetric' or 'antisymmetric')
%
% Output:
%   - predictor_CCH: The smoothed CCH (predictor CCH)

% Length of the raw CCH
nBins = length(raw_CCH);

% Select the appropriate smoothing window based on the specified type
switch lower(window_type)
    case 'gaussian'
        % Calculate the standard deviation (sigma) based on the desired approximation
        sigma = W / sqrt(12); % Standard deviation to approximate the box smoothing
        % Extend the window length to capture the Gaussian tails
        window_length = round(6 * sigma);
        if mod(window_length, 2) == 0
            window_length = window_length + 1; % Ensure the window length is odd
        end
        % Compute the number of bins to prepend/append
        halfW = ceil(window_length / 2);
        % Create the Gaussian window
        x = linspace(-halfW, halfW, window_length);
        smoothing_window = exp(-x .^ 2 / (2 * sigma ^ 2));
        smoothing_window = smoothing_window / sum(smoothing_window); % Normalize to sum to 1

    case 'triangular'
        % Triangular window of length W
        smoothing_window = 1 - abs(linspace(-1, 1, W*2+1)); % Create triangular window
        halfW = ceil(length(smoothing_window) / 2);

    case 'triangular_hollow'
        % Triangular window of length W with hollow center, see https://doi.org/10.1016/j.jneumeth.2008.12.029
        smoothing_window = 1 - abs(linspace(-1, 1, W*2+1)); % Create triangular window
        halfW = ceil(length(smoothing_window) / 2);
        smoothing_window(halfW) = 0;

    case 'box'
        % Box (rectangular) window of length W 
        smoothing_window = ones(1, W);
        halfW = ceil(W / 2);

    case 'box_hollow' 
        % Box (rectangular) window of length W with hollow center, see https://doi.org/10.1016/j.jneumeth.2008.12.029
        smoothing_window = ones(1, W);
        halfW = ceil(W / 2);
        smoothing_window(halfW) = 0;

    otherwise
        error('Unsupported window type. Choose ''box'', ''triangular'', or ''gaussian''.');
end

% Normalize to sum to 1
smoothing_window = smoothing_window / sum(smoothing_window);

% Preprocess the CCH to avoid edge effects using the specified padding type
switch lower(padding_type)
    case 'symmetric'
        prepend = flip(raw_CCH(2:W+1)); % Reverse and prepend first halfW bins (excluding the very first bin)
        append = flip(raw_CCH(end-W:end-1)); % Reverse and append last halfW bins

    case 'antisymmetric'
        prepend = -flip(raw_CCH(2:W+1));
        prepend = prepend - prepend(end) + raw_CCH(1);
        append = -flip(raw_CCH(end-W:end-1));
        append = append - append(1) + raw_CCH(end);

    otherwise
        error('Unsupported padding type. Choose ''symmetric'' or ''antisymmetric''.');
end

% Extended CCH with prepended and appended bins
extended_CCH = [prepend, raw_CCH, append];

% Convolve the extended CCH with the smoothing window
smoothed_CCH = conv(extended_CCH, smoothing_window, 'same');

% Extract the middle part of the convolution result (which corresponds to the predictor CCH)
predictor_CCH = smoothed_CCH(W+1:W+nBins);
end
