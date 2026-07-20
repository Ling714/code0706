function logCModel = wl_fit_logC_curve(heights, logCValues, sampleObjective, opts)
%WL_FIT_LOGC_CURVE Fit an interpolation or polynomial model for logC(h).

if nargin < 4 || isempty(opts)
    opts = wl_common_options();
end
if nargin < 3
    sampleObjective = [];
end

heights = heights(:);
logCValues = logCValues(:);
valid = isfinite(heights) & isfinite(logCValues);
heights = heights(valid);
logCValues = logCValues(valid);
if ~isempty(sampleObjective)
    sampleObjective = sampleObjective(:);
    sampleObjective = sampleObjective(valid);
end

if numel(heights) < 2
    error('At least two valid h-log(C) points are required.');
end

[heights, order] = sort(heights);
logCValues = logCValues(order);
if ~isempty(sampleObjective)
    sampleObjective = sampleObjective(order);
end

[heights, uniqueIdx] = unique(heights, 'stable');
logCValues = logCValues(uniqueIdx);
if ~isempty(sampleObjective)
    sampleObjective = sampleObjective(uniqueIdx);
end

modelType = lower(getOption(opts, 'logCModel', 'interp'));
interpMethod = getOption(opts, 'logCInterpMethod', 'pchip');
if numel(heights) < 3 && strcmpi(interpMethod, 'pchip')
    interpMethod = 'linear';
end

logCModel = struct();
logCModel.type = modelType;
logCModel.heights_m = heights(:).';
logCModel.logC = logCValues(:).';
logCModel.interpMethod = interpMethod;
logCModel.polyOrder = NaN;
logCModel.polyCoeff = [];
logCModel.useWeights = getOption(opts, 'logCPolyUseWeights', false);
logCModel.warning = '';

switch modelType
    case 'interp'
        % No additional fitting needed.
    case {'poly1', 'poly2'}
        if strcmp(modelType, 'poly1')
            requestedOrder = 1;
        else
            requestedOrder = 2;
        end
        orderActual = min(requestedOrder, numel(heights) - 1);
        if orderActual < requestedOrder
            logCModel.warning = sprintf('logC %s was downgraded to polynomial order %d because only %d unique heights are available.', ...
                modelType, orderActual, numel(heights));
        end
        if orderActual < 1
            error('At least two unique heights are required for polynomial logC(h).');
        end
        w = ones(size(heights));
        if logCModel.useWeights && ~isempty(sampleObjective)
            obj = sampleObjective(:);
            obj(~isfinite(obj) | obj <= 0) = median(obj(isfinite(obj) & obj > 0));
            if any(isfinite(obj) & obj > 0)
                w = 1 ./ max(obj, eps);
                w = w / mean(w(isfinite(w) & w > 0));
            end
        end
        logCModel.polyOrder = orderActual;
        logCModel.polyCoeff = weightedPolyfit(heights, logCValues, w, orderActual);
    otherwise
        error('Unknown logCModel: %s', modelType);
end
end

function coeff = weightedPolyfit(x, y, w, order)
x = x(:);
y = y(:);
w = w(:);
V = zeros(numel(x), order + 1);
for k = 0:order
    V(:, order + 1 - k) = x.^k;
end
sqrtW = sqrt(max(w, eps));
coeff = (bsxfun(@times, V, sqrtW) \ (sqrtW .* y)).';
end

function value = getOption(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end
