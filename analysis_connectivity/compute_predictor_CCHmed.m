function predictor_CCH_med = compute_predictor_CCHmed(raw_CCH, W, padding_type)
% Compute the predictor CCH using a median filter with specified window width.
%
% Inputs:
%   - raw_CCH: The raw cross-correlation histogram (CCH)
%   - W: The window width (must be an odd integer)
%   - padding_type: The type of padding to use ('symmetric' or 'antisymmetric')
%
% Output:
%   - predictor_CCH_med: The median-filtered CCH (predictor CCH)

% Length of the raw CCH
nBins = length(raw_CCH);

% Preprocess the CCH to avoid edge effects using the specified padding type
switch lower(padding_type)
    case 'symmetric'
        prepend = flip(raw_CCH(2:W+1)); % Reverse and prepend first W bins (excluding the first)
        append = flip(raw_CCH(end-W:end-1)); % Reverse and append last W bins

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

% Apply median filter
smoothed_CCH = medfilt1(extended_CCH, W);

% Extract the central part
predictor_CCH_med = smoothed_CCH(W+1:W+nBins);
end
