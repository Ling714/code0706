function grid = wl_compute_objective_grid(sample, calib, hGrid, scatterExpGrid, opts)
%WL_COMPUTE_OBJECTIVE_GRID Compute optional J(h,B) diagnostic grid.

if nargin < 5 || isempty(opts)
    opts = wl_common_options();
end

R = sample.range_m(:).';
if isfield(calib, 'rangeGateMask') && numel(calib.rangeGateMask) == numel(R)
    rangeMask = calib.rangeGateMask & sample.validMask;
else
    rangeMask = sample.validMask;
end
if isfield(opts, 'fitRangeMode') && strcmpi(opts.fitRangeMode, 'cfar') && isfield(sample, 'cfarRangeMask') && numel(sample.cfarRangeMask) == numel(R)
    rangeMask = rangeMask & sample.cfarRangeMask;
end

hGrid = hGrid(:).';
scatterExpGrid = scatterExpGrid(:).';
J = nan(numel(hGrid), numel(scatterExpGrid));
logCGrid = nan(numel(hGrid), numel(scatterExpGrid));
mode = lower(getOption(opts, 'objectiveGridMode', 'refit-logc'));

for ih = 1:numel(hGrid)
    h = hGrid(ih);
    theta0H = calib.theta0_rad;
    if isfield(calib, 'useSimBeamGeometry') && calib.useSimBeamGeometry
        theta0H = wl_theta0_for_height(h, calib.beamGeom, calib.theta0_rad);
    end
    for iB = 1:numel(scatterExpGrid)
        B = scatterExpGrid(iB);
        logq = wl_model_logq(h, B, R, theta0H, calib.sigmaTheta_rad);
        mask = rangeMask & isfinite(sample.logPower) & isfinite(logq);
        if nnz(mask) < 3
            continue;
        end
        switch mode
            case 'fixed-logc'
                logC = evalCalibLogC(h, calib, opts);
                res = sample.logPower(mask) - logC - logq(mask);
                weights = getWeights(calib, mask);
                valid = isfinite(res) & isfinite(weights) & weights > 0;
                if any(valid)
                    J(ih, iB) = sum(weights(valid) .* res(valid).^2);
                    logCGrid(ih, iB) = logC;
                end
            otherwise
                weightsAll = getWeights(calib, mask);
                [logC, ~, Jval] = wl_fit_logC_given_hB(sample.logPower(mask), logq(mask), weightsAll);
                logCGrid(ih, iB) = logC;
                J(ih, iB) = Jval;
        end
    end
end

[minJByH, bestBIdxByH] = min(J, [], 2);
bestBByH = nan(size(minJByH));
validRows = isfinite(minJByH) & bestBIdxByH >= 1;
bestBByH(validRows) = scatterExpGrid(bestBIdxByH(validRows));

grid = struct();
grid.hGrid = hGrid;
grid.scatterExpGrid = scatterExpGrid;
grid.J = J;
grid.logCGrid = logCGrid;
grid.minJByH = minJByH(:).';
grid.bestBByH = bestBByH(:).';
grid.mode = mode;
grid.rangeGateMask = rangeMask;
end

function logC = evalCalibLogC(h, calib, opts)
if isfield(calib, 'logCModel')
    logC = wl_eval_logC_curve(h, calib.logCModel, opts);
elseif isfield(calib, 'allowLogCExtrapolation') && calib.allowLogCExtrapolation
    logC = interp1(calib.heights_m, calib.logC, h, calib.logCInterpMethod, 'extrap');
else
    logC = interp1(calib.heights_m, calib.logC, h, calib.logCInterpMethod);
end
end

function w = getWeights(calib, mask)
if isfield(calib, 'weights') && numel(calib.weights) == numel(mask)
    ww = calib.weights;
    w = ww(mask);
else
    w = ones(1, nnz(mask));
end
w = w(:);
end

function value = getOption(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end
