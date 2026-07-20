function warnings = wl_make_boundary_warnings(kind, values, bounds, opts)
%WL_MAKE_BOUNDARY_WARNINGS Build user-facing boundary/diagnostic warnings.

if nargin < 4 || isempty(opts)
    opts = wl_common_options();
end
warnings = {};
if isfield(opts, 'warnOnBoundary') && ~opts.warnOnBoundary
    return;
end

switch lower(kind)
    case {'height', 'estimate'}
        hHat = values(1);
        hBounds = bounds(:).';
        tol = getOption(opts, 'boundaryToleranceH', []);
        if isempty(tol)
            tol = max(1e-6, 0.01 * diff(hBounds));
        end
        if isfinite(hHat) && numel(hBounds) == 2
            if abs(hHat - hBounds(1)) <= tol
                warnings(end+1) = {sprintf('估计高度 %.6g m 贴近搜索下限 %.6g m，结果可能受边界约束。', hHat, hBounds(1))};
            elseif abs(hHat - hBounds(2)) <= tol
                warnings(end+1) = {sprintf('估计高度 %.6g m 贴近搜索上限 %.6g m，建议检查高度范围或拟合距离门。', hHat, hBounds(2))};
            end
        end
    case {'scatterexp', 'scatter'}
        bHat = values(1);
        bBounds = bounds(:).';
        tol = getOption(opts, 'boundaryToleranceScatterExp', []);
        if isempty(tol)
            tol = max(1e-6, 0.01 * diff(bBounds));
        end
        if isfinite(bHat) && numel(bBounds) == 2
            if abs(bHat - bBounds(1)) <= tol
                warnings(end+1) = {sprintf('scatterExp %.6g 贴近搜索下限 %.6g，B范围或模型/距离门可能需要检查。', bHat, bBounds(1))};
            elseif abs(bHat - bBounds(2)) <= tol
                warnings(end+1) = {sprintf('scatterExp %.6g 贴近搜索上限 %.6g，B范围或模型/距离门可能需要检查。', bHat, bBounds(2))};
            end
        end
    otherwise
        error('Unknown warning kind: %s', kind);
end
end

function value = getOption(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end
