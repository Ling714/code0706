function calib = wl_calibrate_scatter_model(samples, opts)
%WL_CALIBRATE_SCATTER_MODEL Estimate common scatterExp and h-log(C) curve.

if nargin < 2 || isempty(opts)
    opts = wl_common_options();
end
if isempty(samples)
    error('No samples were provided.');
end

samples = samples(:).';
heights = [samples.height_m];
elDeg = [samples.el_deg];

if any(~isfinite(heights))
    error('All calibration samples must have known finite heights.');
end
if any(~isfinite(elDeg))
    error('All calibration samples must have known finite elevation angles.');
end

commonElDeg = elDeg(1);
elTol = getOption(opts, 'elToleranceDeg', 0.05);
if any(abs(elDeg - commonElDeg) > elTol)
    error('Selected files are not the same elevation angle. Elevations: %s deg.', mat2str(elDeg, 6));
end

theta0 = deg2rad(commonElDeg);
sigmaThetaDeg = getOption(opts, 'sigmaThetaDeg', []);
if isempty(sigmaThetaDeg)
    sigmaThetaDeg = samples(1).sigmaThetaDeg;
end
if ~isfinite(sigmaThetaDeg) || sigmaThetaDeg <= 0
    sigmaThetaDeg = 1.5;
end
sigmaTheta = deg2rad(sigmaThetaDeg);
beamGeom = samples(1).beamGeom;
useSimBeamGeometry = getOption(opts, 'useSimBeamGeometry', true) && isfield(beamGeom, 'hasGeometry') && beamGeom.hasGeometry;
if useSimBeamGeometry
    for k = 2:numel(samples)
        if ~isSameBeamGeometry(beamGeom, samples(k).beamGeom)
            error('Selected files do not share the same beam geometry. Mismatch at %s.', samples(k).fileName);
        end
    end
end

R = samples(1).range_m(:).';
for k = 2:numel(samples)
    if numel(samples(k).range_m) ~= numel(R) || max(abs(samples(k).range_m(:).' - R)) > 1e-9
        error('All samples must share the same range axis for this calibration. Mismatch at %s.', samples(k).fileName);
    end
end

theta0Ref = theta0;
if useSimBeamGeometry
    theta0Ref = wl_theta0_for_height(median(heights), beamGeom, theta0);
end
[fitRangeMask, rangeInfo] = wl_resolve_fit_range(R, [min(heights), max(heights)], theta0Ref, opts, samples(1));
rangeMask = isfinite(R) & R > max(heights) * (1 + 1e-9) & fitRangeMask;
for k = 1:numel(samples)
    rangeMask = rangeMask & samples(k).validMask;
    if strcmpi(getOption(opts, 'fitRangeMode', 'auto'), 'cfar') && isfield(samples(k), 'cfarRangeMask') && getOption(opts, 'cfarUseRangeMask', true)
        rangeMask = rangeMask & samples(k).cfarRangeMask;
    end
end
if nnz(rangeMask) < 3
    error('Too few valid range gates (%d) for calibration.', nnz(rangeMask));
end
rangeInfo.numRangeGates = nnz(rangeMask);
rangeInfo.fitRange = [min(R(rangeMask)), max(R(rangeMask))];

weights = makeWeights(samples, rangeMask, opts);
bounds = getOption(opts, 'scatterExpBounds', [-8, 8]);
objective = @(scatterExp) objectiveScatter(scatterExp, samples, heights, R, rangeMask, weights, theta0, sigmaTheta, beamGeom, useSimBeamGeometry);

fminOpts = optimset('Display', 'off', 'TolX', 1e-5);
[scatterExp, objectiveValue] = fminbnd(objective, bounds(1), bounds(2), fminOpts);

[logCAll, sampleJ, residualRms] = fitAllLogC(scatterExp, samples, heights, R, rangeMask, weights, theta0, sigmaTheta, beamGeom, useSimBeamGeometry);

[uniqueHeights, uniqueLogC, duplicateInfo] = combineDuplicateHeights(heights, logCAll);
interpMethod = getOption(opts, 'logCInterpMethod', 'pchip');
if numel(uniqueHeights) < 2
    error('At least two unique heights are required to build h-log(C) curve.');
elseif numel(uniqueHeights) < 3 && strcmpi(interpMethod, 'pchip')
    interpMethod = 'linear';
end
optsForLogC = opts;
optsForLogC.logCInterpMethod = interpMethod;
logCModel = wl_fit_logC_curve(uniqueHeights, uniqueLogC, [], optsForLogC);
logCModel.allowExtrapolation = getOption(opts, 'allowLogCExtrapolation', false);

warnings = wl_make_boundary_warnings('scatterExp', scatterExp, bounds, opts);
if isfield(logCModel, 'warning') && ~isempty(logCModel.warning)
    warnings(end+1) = {logCModel.warning};
end
if isfield(rangeInfo, 'fallbackUsed') && rangeInfo.fallbackUsed
    warnings(end+1) = {sprintf('拟合距离范围发生回退: %s', rangeInfo.fallbackReason)};
end

calib = struct();
calib.version = '2.0';
calib.createdAt = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
calib.scatterExp = scatterExp;
calib.scatterExpBounds = bounds;
calib.heights_m = uniqueHeights(:).';
calib.logC = uniqueLogC(:).';
calib.logCInterpMethod = interpMethod;
calib.logCModel = logCModel;
calib.allowLogCExtrapolation = getOption(opts, 'allowLogCExtrapolation', false);
calib.theta0_deg = commonElDeg;
calib.theta0_rad = theta0;
calib.useSimBeamGeometry = useSimBeamGeometry;
calib.beamGeom = beamGeom;
calib.sigmaTheta_deg = sigmaThetaDeg;
calib.sigmaTheta_rad = sigmaTheta;
calib.range_m = R;
calib.rangeGateMask = rangeMask;
calib.fitRange = rangeInfo.fitRange;
calib.rangeInfo = rangeInfo;
calib.weights = weights;
calib.weightMode = getOption(opts, 'weightMode', 'uniform');
calib.objectiveValue = objectiveValue;
calib.sourceFiles = {samples.filePath};
calib.sourceFileNames = {samples.fileName};
calib.sourceHeights_m = heights;
calib.sourceEl_deg = elDeg;
calib.sampleLogC = logCAll;
calib.sampleObjective = sampleJ;
calib.sampleResidualRms = residualRms;
calib.warnings = warnings;
calib.fitDiagnostics = struct('duplicateInfo', duplicateInfo, ...
    'numRangeGatesUsed', nnz(rangeMask), 'rangeMinUsed', min(R(rangeMask)), ...
    'rangeMaxUsed', max(R(rangeMask)), 'rangeInfo', rangeInfo, ...
    'logCModel', logCModel);
calib.options = opts;
end

function J = objectiveScatter(scatterExp, samples, heights, R, rangeMask, weights, theta0, sigmaTheta, beamGeom, useSimBeamGeometry)
[~, sampleJ] = fitAllLogC(scatterExp, samples, heights, R, rangeMask, weights, theta0, sigmaTheta, beamGeom, useSimBeamGeometry);
J = sum(sampleJ(isfinite(sampleJ)));
if isempty(J) || ~isfinite(J)
    J = Inf;
end
end

function [logCAll, sampleJ, residualRms] = fitAllLogC(scatterExp, samples, heights, R, rangeMask, weights, theta0, sigmaTheta, beamGeom, useSimBeamGeometry)
n = numel(samples);
logCAll = nan(1, n);
sampleJ = inf(1, n);
residualRms = nan(1, n);

for k = 1:n
    theta0K = theta0;
    if useSimBeamGeometry
        theta0K = wl_theta0_for_height(heights(k), beamGeom, theta0);
    end
    logq = wl_model_logq(heights(k), scatterExp, R, theta0K, sigmaTheta);
    mask = rangeMask & isfinite(samples(k).logPower) & isfinite(logq);
    [logC, residual, J] = wl_fit_logC_given_hB(samples(k).logPower(mask), logq(mask), weights(mask));
    logCAll(k) = logC;
    sampleJ(k) = J;
    residualRms(k) = sqrt(mean(residual(isfinite(residual)).^2));
end
end

function tf = isSameBeamGeometry(a, b)
if ~isstruct(a) || ~isstruct(b) || ~isfield(b, 'hasGeometry') || ~b.hasGeometry
    tf = false;
    return;
end
fields = {'radarX', 'radarY', 'targetX', 'targetY', 'elOffsetDeg'};
tf = true;
for ii = 1:numel(fields)
    f = fields{ii};
    if ~isfield(a, f) || ~isfield(b, f) || abs(a.(f) - b.(f)) > 1e-9
        tf = false;
        return;
    end
end
end

function weights = makeWeights(samples, rangeMask, opts)
mode = lower(getOption(opts, 'weightMode', 'uniform'));
weights = ones(size(rangeMask));

switch mode
    case 'uniform'
        weights(:) = 1;
    case 'power'
        p = zeros(size(rangeMask));
        for k = 1:numel(samples)
            if isfield(samples(k), 'powerRangeDenoised')
                p = p + max(samples(k).powerRangeDenoised, 0);
            else
                p = p + samples(k).powerRange;
            end
        end
        p = p / numel(samples);
        positive = p(isfinite(p) & p > 0);
        if isempty(positive)
            p(:) = 1;
        else
            p(~isfinite(p) | p <= 0) = min(positive);
        end
        weights = sqrt(p);
        weights = weights / mean(weights(rangeMask));
    otherwise
        error('Unknown weightMode: %s', mode);
end
weights(~rangeMask) = 0;
end

function [uniqueHeights, uniqueLogC, duplicateInfo] = combineDuplicateHeights(heights, logCAll)
[sortedH, order] = sort(heights(:));
sortedLogC = logCAll(order).';
uniqueHeights = unique(sortedH, 'stable');
uniqueLogC = nan(size(uniqueHeights));
counts = zeros(size(uniqueHeights));
stdLogC = nan(size(uniqueHeights));

for k = 1:numel(uniqueHeights)
    mask = sortedH == uniqueHeights(k);
    vals = sortedLogC(mask);
    vals = vals(isfinite(vals));
    uniqueLogC(k) = mean(vals);
    counts(k) = nnz(mask);
    if counts(k) > 1
        stdLogC(k) = std(vals);
    end
end

duplicateInfo = struct('counts', counts, 'stdLogC', stdLogC);
end

function value = getOption(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end
