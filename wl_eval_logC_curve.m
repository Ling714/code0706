function logC = wl_eval_logC_curve(h, logCModel, opts)
%WL_EVAL_LOGC_CURVE Evaluate a calibrated logC(h) curve.

if nargin < 3 || isempty(opts)
    opts = wl_common_options();
end
if ~isstruct(logCModel)
    error('logCModel must be a struct.');
end

modelType = lower(getField(logCModel, 'type', 'interp'));
heights = getField(logCModel, 'heights_m', []);
logCValues = getField(logCModel, 'logC', []);
heights = heights(:).';
logCValues = logCValues(:).';

switch modelType
    case 'interp'
        method = getField(logCModel, 'interpMethod', getOption(opts, 'logCInterpMethod', 'pchip'));
        if isfield(logCModel, 'allowExtrapolation')
            allowExtrap = logCModel.allowExtrapolation;
        else
            allowExtrap = getOption(opts, 'allowLogCExtrapolation', false);
        end
        if allowExtrap
            logC = interp1(heights, logCValues, h, method, 'extrap');
        else
            logC = interp1(heights, logCValues, h, method);
        end
    case {'poly1', 'poly2'}
        coeff = getField(logCModel, 'polyCoeff', []);
        if isempty(coeff)
            error('logCModel.%s requires polyCoeff.', modelType);
        end
        logC = polyval(coeff, h);
    otherwise
        error('Unknown logC model type: %s', modelType);
end
end

function value = getField(s, name, defaultValue)
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end

function value = getOption(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end
