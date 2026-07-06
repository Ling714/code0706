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
powerRange = sum(powerRD(dopplerMask, :), 1);

powerFloor = getOption(opts, 'powerFloor', 1e-12);
powerRange = max(powerRange, powerFloor);
logPower = log(powerRange);

validMask = isfinite(logPower) & isfinite(r_axis) & r_axis > 0;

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
end

function value = getOption(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end
