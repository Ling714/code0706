function sample = wl_load_echo_mat(filePath, opts)
%WL_LOAD_ECHO_MAT Load one river echo MAT file and extract metadata/power.
%
% Required MAT variables: RD_mag, r_axis, v_axis. params is used when
% available to read height and elevation angle.

if nargin < 2 || isempty(opts)
    opts = wl_common_options();
end

if ~isfile(filePath)
    error('File does not exist: %s', filePath);
end

S = load(filePath);
required = {'RD_mag', 'r_axis', 'v_axis'};
for k = 1:numel(required)
    if ~isfield(S, required{k})
        error('MAT file %s does not contain variable %s.', filePath, required{k});
    end
end

RD_mag = double(S.RD_mag);
r_axis = double(S.r_axis(:)).';
v_axis = double(S.v_axis(:));

transposed = false;
if size(RD_mag, 1) ~= numel(v_axis) || size(RD_mag, 2) ~= numel(r_axis)
    if size(RD_mag, 1) == numel(r_axis) && size(RD_mag, 2) == numel(v_axis)
        RD_mag = RD_mag.';
        transposed = true;
        warning('RD_mag in %s was transposed to match [doppler x range].', filePath);
    else
        error('RD_mag dimensions do not match axes in %s.', filePath);
    end
end

if isfield(S, 'params')
    simParams = S.params;
else
    simParams = struct();
end

[folder, name, ext] = fileparts(filePath);
fileName = [name ext];

heightFromParams = readHeightFromParams(simParams);
heightFromName = readNumberFromName(fileName, '高度([0-9]+(?:\.[0-9]+)?)m');
height_m = chooseValueWithCheck(heightFromParams, heightFromName, ...
    getOption(opts, 'heightConsistencyToleranceM', 0.05), 'height', fileName);

elFromParams = readElFromParams(simParams);
elFromName = readNumberFromName(fileName, '俯仰([0-9]+(?:\.[0-9]+)?)');
el_deg = chooseValueWithCheck(elFromParams, elFromName, ...
    getOption(opts, 'elToleranceDeg', 0.05), 'elevation', fileName);

[logPower, powerRange, validMask, powerDiag] = wl_extract_range_power(RD_mag, r_axis, v_axis, opts);

sample = struct();
sample.filePath = filePath;
sample.folder = folder;
sample.fileName = fileName;
sample.RD_mag = RD_mag;
sample.r_axis = r_axis;
sample.v_axis = v_axis;
sample.params = simParams;
sample.height_m = height_m;
sample.el_deg = el_deg;
sample.sigmaThetaDeg = readSigmaThetaDeg(simParams);
sample.beamGeom = readBeamGeometry(simParams, el_deg);
sample.range_m = r_axis;
sample.logPower = logPower;
sample.powerRange = powerRange;
sample.powerRangeRaw = powerDiag.powerRangeRaw;
sample.powerRangeDenoised = powerDiag.powerRangeDenoised;
sample.noiseFloor = powerDiag.noiseFloor;
sample.noiseInfo = powerDiag.noiseInfo;
sample.cfarInfo = powerDiag.cfarInfo;
sample.cfarRangeMask = powerDiag.cfarRangeMask;
sample.rangeDetectionCounts = powerDiag.rangeDetectionCounts;
sample.validMask = validMask;
sample.preprocessDiagnostics = powerDiag;
sample.loadDiagnostics = struct('transposedRD', transposed, ...
    'heightFromParams', heightFromParams, 'heightFromName', heightFromName, ...
    'elFromParams', elFromParams, 'elFromName', elFromName, ...
    'power', powerDiag);
end

function h = readHeightFromParams(params)
h = NaN;
if isstruct(params) && isfield(params, 'radar_pos') && numel(params.radar_pos) >= 3
    h = double(params.radar_pos(3));
end
end

function el = readElFromParams(params)
el = NaN;
if isstruct(params) && isfield(params, 'beam') && isstruct(params.beam) && ...
        isfield(params.beam, 'el_offset_deg')
    el = abs(double(params.beam.el_offset_deg));
elseif isstruct(params) && isfield(params, 'radar_elev')
    el = abs(double(params.radar_elev) * 180 / pi);
end
end

function sigmaDeg = readSigmaThetaDeg(params)
sigmaDeg = NaN;
if isstruct(params) && isfield(params, 'beam') && isstruct(params.beam) && ...
        isfield(params.beam, 'el_bw_3db_deg')
    halfBwDeg = double(params.beam.el_bw_3db_deg) / 2;
    sigmaDeg = halfBwDeg / sqrt(log(2));
end
end

function geom = readBeamGeometry(params, el_deg)
geom = struct('radarX', NaN, 'radarY', NaN, 'targetX', NaN, 'targetY', NaN, ...
    'elOffsetDeg', el_deg, 'hasGeometry', false);
if ~isstruct(params)
    return;
end
if isfield(params, 'radar_pos') && numel(params.radar_pos) >= 2
    geom.radarX = double(params.radar_pos(1));
    geom.radarY = double(params.radar_pos(2));
end
if isfield(params, 'L') && isfield(params, 'W')
    geom.targetX = double(params.L) / 2;
    geom.targetY = double(params.W) / 2;
end
if isfield(params, 'beam') && isstruct(params.beam) && isfield(params.beam, 'el_offset_deg')
    geom.elOffsetDeg = abs(double(params.beam.el_offset_deg));
end
geom.hasGeometry = isfinite(geom.radarX) && isfinite(geom.radarY) && ...
    isfinite(geom.targetX) && isfinite(geom.targetY) && isfinite(geom.elOffsetDeg);
end

function value = readNumberFromName(fileName, pattern)
tok = regexp(fileName, pattern, 'tokens', 'once');
if isempty(tok)
    value = NaN;
else
    value = str2double(tok{1});
end
end

function value = chooseValueWithCheck(primary, secondary, tol, label, fileName)
primaryOk = isfinite(primary);
secondaryOk = isfinite(secondary);

if primaryOk && secondaryOk
    if abs(primary - secondary) > tol
        warning('%s in params and filename differ for %s: %.6g vs %.6g. Using params value.', ...
            label, fileName, primary, secondary);
    end
    value = primary;
elseif primaryOk
    value = primary;
elseif secondaryOk
    value = secondary;
else
    value = NaN;
end
end

function value = getOption(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end
