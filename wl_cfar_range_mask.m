function cfarInfo = wl_cfar_range_mask(powerRD, r_axis, v_axis, dopplerMask, opts)
%WL_CFAR_RANGE_MASK Detect water-surface range gates from an RD power map.

if nargin < 5 || isempty(opts)
    opts = wl_common_options();
end

powerRD = double(powerRD);
r_axis = double(r_axis(:)).';
v_axis = double(v_axis(:));
dopplerMask = logical(dopplerMask(:));

if size(powerRD, 1) ~= numel(v_axis) || size(powerRD, 2) ~= numel(r_axis)
    error('powerRD size does not match r_axis/v_axis.');
end
if numel(dopplerMask) ~= numel(v_axis) || ~any(dopplerMask)
    dopplerMask = true(size(v_axis));
end

if ~getOption(opts, 'enableCfar', false)
    cfarInfo = emptyInfo(size(powerRD), r_axis, v_axis, dopplerMask);
    cfarInfo.enabled = false;
    return;
end

[velocityMask, velocityRange, velocityProfile] = estimateWaterVelocityRange(powerRD, v_axis, dopplerMask, opts);
cfarMask = runCaCfar2D(powerRD, opts);
cfarMask = cfarMask & velocityMask(:) & dopplerMask(:);

rangeDetectionCounts = sum(cfarMask, 1);
minDet = getOption(opts, 'cfarMinDetectionsPerRange', 1);
cfarRangeMask = rangeDetectionCounts >= minDet;

cfarInfo = struct();
cfarInfo.enabled = true;
cfarInfo.cfarMask = cfarMask;
cfarInfo.cfarRangeMask = cfarRangeMask;
cfarInfo.rangeDetectionCounts = rangeDetectionCounts;
cfarInfo.waterVelocityRange = velocityRange;
cfarInfo.velocityProfile = velocityProfile;
cfarInfo.velocityMask = velocityMask;
cfarInfo.dopplerMask = dopplerMask;
cfarInfo.r_axis = r_axis;
cfarInfo.v_axis = v_axis;
end

function [velocityMask, velocityRange, velocityProfile] = estimateWaterVelocityRange(powerRD, vAxis, dopplerMask, opts)
searchRange = getOption(opts, 'velocitySearchRange', [-4, 4]);
searchMask = vAxis(:) >= searchRange(1) & vAxis(:) <= searchRange(2) & dopplerMask(:);
velocityProfile = mean(powerRD, 2);
velocityProfile(~searchMask) = 0;
velocityProfile = smoothVectorLocal(velocityProfile, getOption(opts, 'velocitySmoothBins', 3));

if ~any(searchMask) || max(velocityProfile(searchMask)) <= 0
    velocityMask = searchMask;
    velocityRange = [NaN, NaN];
    return;
end

[~, peakIdx] = max(velocityProfile);
threshold = getOption(opts, 'velocityBandRelThreshold', 0.25) * velocityProfile(peakIdx);
above = searchMask & velocityProfile >= threshold;

leftIdx = peakIdx;
while leftIdx > 1 && above(leftIdx - 1)
    leftIdx = leftIdx - 1;
end
rightIdx = peakIdx;
while rightIdx < numel(vAxis) && above(rightIdx + 1)
    rightIdx = rightIdx + 1;
end

velocityRange = [vAxis(leftIdx), vAxis(rightIdx)];
minWidth = getOption(opts, 'velocityBandMinWidth', 0.25);
if diff(velocityRange) < minWidth
    centerV = vAxis(peakIdx);
    velocityRange = [centerV - minWidth / 2, centerV + minWidth / 2];
end
velocityMask = vAxis(:) >= velocityRange(1) & vAxis(:) <= velocityRange(2) & dopplerMask(:);
end

function cfarMask = runCaCfar2D(powerRD, opts)
guard = getOption(opts, 'cfarGuardCells', [1, 1]);
train = getOption(opts, 'cfarTrainCells', [3, 6]);
guardD = guard(1);
guardR = guard(2);
trainD = train(1);
trainR = train(2);

outer = ones(2 * (guardD + trainD) + 1, 2 * (guardR + trainR) + 1);
guardKernel = zeros(size(outer));
centerD = guardD + trainD + 1;
centerR = guardR + trainR + 1;
guardKernel(centerD-guardD:centerD+guardD, centerR-guardR:centerR+guardR) = 1;
trainKernel = outer - guardKernel;

trainCount = conv2(ones(size(powerRD)), trainKernel, 'same');
trainSum = conv2(powerRD, trainKernel, 'same');
noiseEstimate = trainSum ./ max(trainCount, 1);
scale = getOption(opts, 'cfarThresholdScale', 2.5);
cfarMask = powerRD > scale * noiseEstimate;
cfarMask(trainCount < 0.5 * sum(trainKernel(:))) = false;
end

function info = emptyInfo(sz, r_axis, v_axis, dopplerMask)
info = struct();
info.enabled = false;
info.cfarMask = false(sz);
info.cfarRangeMask = true(1, numel(r_axis));
info.rangeDetectionCounts = zeros(1, numel(r_axis));
info.waterVelocityRange = [NaN, NaN];
info.velocityProfile = zeros(numel(v_axis), 1);
info.velocityMask = dopplerMask(:);
info.dopplerMask = dopplerMask(:);
info.r_axis = r_axis;
info.v_axis = v_axis;
end

function y = smoothVectorLocal(x, n)
x = x(:);
n = max(1, round(n));
if n <= 1
    y = x;
else
    kernel = ones(n, 1) / n;
    y = conv(x, kernel, 'same');
end
end

function value = getOption(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end
