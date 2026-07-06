function result = wl_estimate_height_with_calib(sample, calib, opts)
%WL_ESTIMATE_HEIGHT_WITH_CALIB Estimate height using fixed scatterExp/logC(h).

if nargin < 3 || isempty(opts)
    if isfield(calib, 'options')
        opts = calib.options;
    else
        opts = wl_common_options();
    end
end

R = calib.range_m(:).';
if numel(sample.range_m) ~= numel(R) || max(abs(sample.range_m(:).' - R)) > 1e-9
    error('Sample range axis does not match calibration range axis.');
end

rangeMask = calib.rangeGateMask & sample.validMask;
if nnz(rangeMask) < 3
    error('Too few valid range gates (%d) for height estimation.', nnz(rangeMask));
end

hMin = min(calib.heights_m);
hMax = max(calib.heights_m);
if isfield(opts, 'heightBounds') && ~isempty(opts.heightBounds)
    hMin = max(hMin, opts.heightBounds(1));
    hMax = min(hMax, opts.heightBounds(2));
end
if ~(hMax > hMin)
    error('Invalid height search bounds: [%.6g, %.6g].', hMin, hMax);
end

heightGridCount = getOption(opts, 'heightGridCount', 300);
hGrid = linspace(hMin, hMax, heightGridCount);
JGrid = arrayfun(@(h) objectiveHeight(h, sample, calib, rangeMask), hGrid);
[~, idx] = min(JGrid);

loIdx = max(1, idx - 2);
hiIdx = min(numel(hGrid), idx + 2);
lo = hGrid(loIdx);
hi = hGrid(hiIdx);
if lo == hi
    lo = hMin;
    hi = hMax;
end

fminOpts = optimset('Display', 'off', 'TolX', 1e-5);
[hHat, JHat] = fminbnd(@(h) objectiveHeight(h, sample, calib, rangeMask), lo, hi, fminOpts);

logCAtHeight = interpLogC(hHat, calib);
theta0Hat = calib.theta0_rad;
if isfield(calib, 'useSimBeamGeometry') && calib.useSimBeamGeometry
    theta0Hat = wl_theta0_for_height(hHat, calib.beamGeom, calib.theta0_rad);
end
logq = wl_model_logq(hHat, calib.scatterExp, R, theta0Hat, calib.sigmaTheta_rad);
predLogPower = logCAtHeight + logq;
residual = nan(size(sample.logPower));
residual(rangeMask) = sample.logPower(rangeMask) - predLogPower(rangeMask);

result = struct();
result.height_m = hHat;
result.objectiveValue = JHat;
result.logC_at_height = logCAtHeight;
result.scatterExp = calib.scatterExp;
result.residual = residual;
finiteResidual = residual(rangeMask);
finiteResidual = finiteResidual(isfinite(finiteResidual));
result.residualRms = sqrt(mean(finiteResidual.^2));
result.predLogPower = predLogPower;
result.searchBounds = [hMin, hMax];
result.diagnostics = struct('hGrid', hGrid, 'JGrid', JGrid, ...
    'refineBounds', [lo, hi], 'rangeGateMask', rangeMask, ...
    'numRangeGatesUsed', nnz(rangeMask));
end

function J = objectiveHeight(h, sample, calib, rangeMask)
R = calib.range_m(:).';
if h <= 0 || h >= min(R(rangeMask))
    J = Inf;
    return;
end

logC = interpLogC(h, calib);
if ~isfinite(logC)
    J = Inf;
    return;
end

theta0H = calib.theta0_rad;
if isfield(calib, 'useSimBeamGeometry') && calib.useSimBeamGeometry
    theta0H = wl_theta0_for_height(h, calib.beamGeom, calib.theta0_rad);
end
logq = wl_model_logq(h, calib.scatterExp, R, theta0H, calib.sigmaTheta_rad);
weights = calib.weights;
res = sample.logPower(rangeMask) - logC - logq(rangeMask);
w = weights(rangeMask);
valid = isfinite(res) & isfinite(w) & w > 0;
if ~any(valid)
    J = Inf;
else
    J = sum(w(valid) .* res(valid).^2);
end
end

function logC = interpLogC(h, calib)
method = calib.logCInterpMethod;
if isfield(calib, 'allowLogCExtrapolation') && calib.allowLogCExtrapolation
    logC = interp1(calib.heights_m, calib.logC, h, method, 'extrap');
else
    logC = interp1(calib.heights_m, calib.logC, h, method);
end
end

function value = getOption(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end
