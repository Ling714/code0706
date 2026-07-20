function [noiseFloor, noiseMask, noiseInfo] = wl_estimate_noise_floor(powerRD, r_axis, dopplerMask, cfarMask, opts)
%WL_ESTIMATE_NOISE_FLOOR Estimate range-profile noise floor with matching units.
%
% The downstream range profile is sum(powerRD(dopplerMask,:), 1), so the
% returned noiseFloor is estimated in the same range-power units.

if nargin < 5 || isempty(opts)
    opts = wl_common_options();
end
if nargin < 4 || isempty(cfarMask)
    cfarMask = false(size(powerRD));
end

powerRD = double(powerRD);
r_axis = double(r_axis(:)).';
dopplerMask = logical(dopplerMask(:));

if size(powerRD, 1) ~= numel(dopplerMask) || size(powerRD, 2) ~= numel(r_axis)
    error('powerRD size does not match r_axis/dopplerMask.');
end
if ~any(dopplerMask)
    dopplerMask(:) = true;
end
if ~isequal(size(cfarMask), size(powerRD))
    cfarMask = false(size(powerRD));
end

mode = lower(getOption(opts, 'noiseMode', 'far'));
noiseInfo = struct('mode', mode, 'requestedMode', mode, 'numNoiseSamples', 0, ...
    'rangePowerSamples', [], 'fallbackUsed', false, 'message', '');
noiseMask = false(size(r_axis));

switch mode
    case 'none'
        noiseFloor = 0;
        noiseInfo.mode = 'none';
        return;
    case 'far'
        [noiseFloor, noiseMask, noiseInfo] = estimateFar(powerRD, r_axis, dopplerMask, cfarMask, opts, noiseInfo);
        if ~isfinite(noiseFloor)
            noiseInfo.fallbackUsed = true;
            noiseInfo.message = 'Far-range noise samples were insufficient; used lowest-fraction range power fallback.';
            [noiseFloor, noiseMask, noiseInfo] = estimateLowest(powerRD, r_axis, dopplerMask, opts, noiseInfo);
        end
    case {'local-lowest', 'lowestfraction', 'lowest-fraction'}
        [noiseFloor, noiseMask, noiseInfo] = estimateLowest(powerRD, r_axis, dopplerMask, opts, noiseInfo);
    otherwise
        error('Unknown noiseMode: %s', mode);
end

if ~isfinite(noiseFloor) || noiseFloor < 0
    noiseFloor = 0;
    noiseInfo.mode = [noiseInfo.mode '-zero-fallback'];
end
end

function [noiseFloor, noiseMask, noiseInfo] = estimateFar(powerRD, r_axis, dopplerMask, cfarMask, opts, noiseInfo)
noiseRange = getOption(opts, 'noiseRange', [250, inf]);
if numel(noiseRange) ~= 2 || any(~isfinite(noiseRange(1)))
    noiseRange = [250, inf];
end
if isinf(noiseRange(2))
    noiseRange(2) = max(r_axis(isfinite(r_axis)));
end
noiseMask = r_axis >= noiseRange(1) & r_axis <= noiseRange(2) & isfinite(r_axis);

useCfarExclusion = getOption(opts, 'noiseUseCfarExclusion', true);
rangePower = sum(powerRD(dopplerMask, :), 1);
if useCfarExclusion && any(cfarMask(:))
    cfarRangeHit = any(cfarMask(dopplerMask, :), 1);
    noiseMask = noiseMask & ~cfarRangeHit;
end

samples = rangePower(noiseMask);
samples = samples(isfinite(samples) & samples > 0);
noiseInfo.numNoiseSamples = numel(samples);
noiseInfo.rangePowerSamples = samples(:).';
noiseInfo.mode = 'far';

minSamples = getOption(opts, 'noiseMinSamples', 20);
if numel(samples) < minSamples
    noiseFloor = NaN;
    noiseInfo.mode = 'far-insufficient';
    return;
end
frac = getOption(opts, 'noiseLowestFractionFar', 0.30);
noiseFloor = lowestMedian(samples, frac);
end

function [noiseFloor, noiseMask, noiseInfo] = estimateLowest(powerRD, r_axis, dopplerMask, opts, noiseInfo)
rangePower = sum(powerRD(dopplerMask, :), 1);
noiseMask = isfinite(r_axis) & r_axis > 0 & isfinite(rangePower) & rangePower > 0;
if isfield(opts, 'rangeMinM') && ~isempty(opts.rangeMinM)
    noiseMask = noiseMask & r_axis >= opts.rangeMinM;
end
if isfield(opts, 'rangeMaxM') && ~isempty(opts.rangeMaxM)
    noiseMask = noiseMask & r_axis <= opts.rangeMaxM;
end
samples = rangePower(noiseMask);
samples = samples(isfinite(samples) & samples > 0);
noiseInfo.numNoiseSamples = numel(samples);
noiseInfo.rangePowerSamples = samples(:).';
if noiseInfo.fallbackUsed
    noiseInfo.mode = 'far-to-lowest-fraction';
else
    noiseInfo.mode = 'lowest-fraction';
end
noiseFloor = lowestMedian(samples, getOption(opts, 'noiseLowestFraction', 0.20));
end

function value = lowestMedian(samples, fraction)
samples = sort(samples(:));
if isempty(samples)
    value = NaN;
    return;
end
fraction = min(max(fraction, eps), 1);
nLow = max(3, round(fraction * numel(samples)));
nLow = min(nLow, numel(samples));
value = median(samples(1:nLow));
end

function value = getOption(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end
