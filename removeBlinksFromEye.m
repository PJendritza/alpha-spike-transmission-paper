function [xClean, yClean, isBlink] = removeBlinksFromEye(xRaw, yRaw, Fs, cutWinSizeBlink)
%removeBlinksFromEye Removes blinks from raw eye position data
%   Sets regions with blinks and around them to NaN

% PJ 2024

if nargin < 3
    Fs = 1000;
end
if nargin < 4
    cutWinSizeBlink = 50; % in ms
end

% Smooth eye signals slightly
x = gaussSmooth(xRaw, Fs, 4);
y = gaussSmooth(yRaw, Fs, 4);

% Compute velocity (deg/s)
velX = diff(x);
velY = diff(y);
eyeVel = sqrt(velX.^2 + velY.^2) * Fs;

% Interpolate to match original sample length
eyeVel = interp1(1:numel(eyeVel), eyeVel, [0.5, 1:numel(eyeVel)] + 0.5, 'linear', 'extrap')';

% Flag high-velocity blinks
isBlink = false(size(eyeVel));
cutPts = round(cutWinSizeBlink * Fs / 1000);

blinkIdx = find(abs([0; diff(eyeVel > 1500)]));

for i = 1:numel(blinkIdx)
    fromIdx = max(1, blinkIdx(i) - cutPts);
    toIdx   = min(numel(eyeVel), blinkIdx(i) + cutPts);
    isBlink(fromIdx:toIdx) = true;
end

% Flag out-of-bounds position blinks
isOutX = abs(x) > 30;
isOutY = abs(y) > 30;
isBlink(isOutX | isOutY) = true;

% Remove blink regions
xClean = x;
yClean = y;
xClean(isBlink) = NaN;
yClean(isBlink) = NaN;
end
