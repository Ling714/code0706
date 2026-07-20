function [logPower, powerRange, validMask, diagInfo] = wl_extract_range_power(RD_mag, r_axis, v_axis, opts)
%WL_EXTRACT_RANGE_POWER Extract range-gate log power from an RD magnitude map.
%
% RD_mag is expected to be [N_doppler x N_range]. It is an amplitude map,
% so this function squares it before summing over non-zero Doppler bins.

if nargin < 4 || isempty(opts)
    opts = wl_common_options();
end

RD_mag = double(RD_mag);
r_axis = double(r_axis(:)).';
v_axis = double(v_axis(:));

if size(RD_mag, 1) ~= numel(v_axis) || size(RD_mag, 2) ~= numel(r_axis)
    error('RD_mag size does not match r_axis/v_axis. Expected [%d x %d], got [%d x %d].', ...
        numel(v_axis), numel(r_axis), size(RD_mag, 1), size(RD_mag, 2));
end

if isfield(opts, 'minAbsVelocity') && ~isempty(opts.minAbsVelocity)
    dopplerMask = abs(v_axis) >= opts.minAbsVelocity;
else
    dopplerMask = true(size(v_axis));
end

if ~any(dopplerMask)
    warning('No Doppler bins satisfy minAbsVelocity. Using all Doppler bins.');
    dopplerMask = true(size(v_axis));
end

powerRD = abs(RD_mag).^2;
cfarInfo = wl_cfar_range_mask(powerRD, r_axis, v_axis, dopplerMask, opts);
[noiseFloor, noiseMask, noiseInfo] = wl_estimate_noise_floor(powerRD, r_axis, dopplerMask, cfarInfo.cfarMask, opts);

powerRangeRaw = sum(powerRD(dopplerMask, :), 1);
powerFloor = getOption(opts, 'powerFloor', 1e-12);
subtractNoise = getOption(opts, 'subtractNoiseBeforeLog', true);
if subtractNoise
    powerRangeDenoised = powerRangeRaw - noiseFloor;
    powerForLog = max(powerRangeDenoised, powerFloor);
else
    powerRangeDenoised = powerRangeRaw;
    powerForLog = max(powerRangeRaw, powerFloor);
end

logPower = log(powerForLog);
powerRange = powerRangeRaw;

validMask = isfinite(logPower) & isfinite(r_axis) & r_axis > 0;
if subtractNoise
    minRatio = getOption(opts, 'minPowerAboveNoiseRatio', 0.02);
    minPositivePower = max(powerFloor, minRatio * max(noiseFloor, powerFloor));
    validMask = validMask & powerRangeDenoised > minPositivePower;
else
    validMask = validMask & powerRangeRaw > powerFloor;
end

if isfield(opts, 'rangeMinM') && ~isempty(opts.rangeMinM)
    validMask = validMask & r_axis >= opts.rangeMinM;
end
if isfield(opts, 'rangeMaxM') && ~isempty(opts.rangeMaxM)
    validMask = validMask & r_axis <= opts.rangeMaxM;
end

diagInfo = struct();
diagInfo.dopplerMask = dopplerMask;
diagInfo.numDopplerUsed = nnz(dopplerMask);
diagInfo.numRangeGates = numel(r_axis);
diagInfo.numValidRangeGates = nnz(validMask);
diagInfo.powerFloor = powerFloor;
diagInfo.minAbsVelocity = getOption(opts, 'minAbsVelocity', []);
diagInfo.powerRD = powerRD;
diagInfo.powerRangeRaw = powerRangeRaw;
diagInfo.powerRangeDenoised = powerRangeDenoised;
diagInfo.noiseFloor = noiseFloor;
diagInfo.noiseMask = noiseMask;
diagInfo.noiseInfo = noiseInfo;
diagInfo.subtractNoiseBeforeLog = subtractNoise;
diagInfo.cfarInfo = cfarInfo;
diagInfo.cfarRangeMask = cfarInfo.cfarRangeMask;
diagInfo.rangeDetectionCounts = cfarInfo.rangeDetectionCounts;
end

function value = getOption(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end
