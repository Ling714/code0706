function [rangeMask, rangeInfo] = wl_resolve_fit_range(R, hRange, theta0Ref, opts, sampleOrDiag)
%WL_RESOLVE_FIT_RANGE Resolve manual/auto/CFAR range gates for fitting.

if nargin < 4 || isempty(opts)
    opts = wl_common_options();
end
if nargin < 5
    sampleOrDiag = struct();
end

R = double(R(:)).';
hRange = double(hRange(:)).';
hRange = hRange(isfinite(hRange) & hRange > 0);
if isempty(hRange)
    error('hRange must contain at least one positive finite height.');
end

mode = lower(getOption(opts, 'fitRangeMode', 'auto'));
rangeInfo = struct('mode', mode, 'requestedMode', mode, 'fitRange', [NaN, NaN], ...
    'manualRange', [NaN, NaN], 'autoRange', [NaN, NaN], 'waterlineRange', [NaN, NaN], ...
    'cfarSuggestedRange', [NaN, NaN], 'usedCfar', false, 'fallbackUsed', false, ...
    'fallbackReason', '', 'mainRangeForHRange', [NaN, NaN]);

manualRange = getManualRange(opts, R);
rangeInfo.manualRange = manualRange;
autoRange = getAutoRange(R, hRange, theta0Ref, opts);
rangeInfo.autoRange = autoRange;
waterlineRange = getWaterlineRange(R, hRange, theta0Ref, opts);
rangeInfo.waterlineRange = waterlineRange;
rangeInfo.mainRangeForHRange = hRangeToSlantRange(hRange, theta0Ref);

switch mode
    case 'manual'
        fitRange = manualRange;
        rangeInfo.mode = 'manual';
    case 'auto'
        fitRange = autoRange;
        rangeInfo.mode = 'auto';
    case 'waterline'
        fitRange = waterlineRange;
        rangeInfo.mode = 'waterline';
    case 'cfar'
        priorRange = autoRange;
        if any(isfinite(manualRange)) && (hasOption(opts, 'minFitRange') || hasOption(opts, 'maxFitRange') || ...
                hasOption(opts, 'rangeMinM') || hasOption(opts, 'rangeMaxM'))
            priorRange = manualRange;
        end
        [cfarRange, cfarOk] = getCfarRange(R, sampleOrDiag, opts);
        rangeInfo.cfarSuggestedRange = cfarRange;
        if cfarOk
            fitRange = [max(priorRange(1), cfarRange(1)), min(priorRange(2), cfarRange(2))];
            if fitRange(2) > fitRange(1)
                rangeInfo.mode = 'cfar';
                rangeInfo.usedCfar = true;
            else
                [fitRange, rangeInfo] = fallback(priorRange, rangeInfo, 'CFAR range does not overlap prior range.');
            end
        else
            [fitRange, rangeInfo] = fallback(priorRange, rangeInfo, 'No valid CFAR range was available.');
        end
    otherwise
        error('Unknown fitRangeMode: %s', mode);
end

fitRange(1) = max(fitRange(1), max(hRange) * (1 + 1e-9));
fitRange(1) = max(fitRange(1), min(R(isfinite(R))));
fitRange(2) = min(fitRange(2), max(R(isfinite(R))));
if ~(fitRange(2) > fitRange(1))
    fitRange = [max(hRange) * (1 + 1e-9), max(R(isfinite(R)))];
    rangeInfo.fallbackUsed = true;
    rangeInfo.fallbackReason = appendReason(rangeInfo.fallbackReason, 'Resolved fit range was invalid; used all valid ranges above max height.');
end

rangeMask = isfinite(R) & R >= fitRange(1) & R <= fitRange(2);
if strcmpi(mode, 'cfar') && rangeInfo.usedCfar && getOption(opts, 'cfarUseRangeMask', true)
    cfarMask = getCfarMask(sampleOrDiag, R);
    if numel(cfarMask) == numel(R) && any(cfarMask)
        cfarRangeMask = rangeMask & cfarMask;
        minGates = getOption(opts, 'minValidRangeGates', 3);
        if nnz(cfarRangeMask) >= minGates
            rangeMask = cfarRangeMask;
        else
            rangeInfo.fallbackUsed = true;
            rangeInfo.fallbackReason = appendReason(rangeInfo.fallbackReason, 'CFAR range mask left too few gates; used CFAR fit range only.');
        end
    end
end
rangeInfo.fitRange = fitRange;
rangeInfo.numRangeGates = nnz(rangeMask);
end

function manualRange = getManualRange(opts, R)
lo = getOption(opts, 'minFitRange', []);
hi = getOption(opts, 'maxFitRange', []);
if isempty(lo) && isfield(opts, 'rangeMinM') && ~isempty(opts.rangeMinM)
    lo = opts.rangeMinM;
end
if isempty(hi) && isfield(opts, 'rangeMaxM') && ~isempty(opts.rangeMaxM)
    hi = opts.rangeMaxM;
end
if isempty(lo)
    lo = min(R(isfinite(R)));
end
if isempty(hi) || isinf(hi)
    hi = max(R(isfinite(R)));
end
manualRange = [lo, hi];
end

function autoRange = getAutoRange(R, hRange, theta0Ref, opts)
if ~isfinite(theta0Ref) || theta0Ref <= 0
    theta0Ref = asin(min(max(mean(hRange) / max(R(isfinite(R))), eps), 1 - eps));
end
scale = getOption(opts, 'autoFitRangeScale', [0.6, 1.4]);
mainRange = hRangeToSlantRange(hRange, theta0Ref);
autoRange = [scale(1) * mainRange(1), scale(2) * mainRange(2)];
autoRange(1) = max(autoRange(1), max(hRange) * (1 + 1e-9));
autoRange(2) = min(autoRange(2), max(R(isfinite(R))));
if ~(autoRange(2) > autoRange(1))
    autoRange = [max(hRange) * (1 + 1e-9), max(R(isfinite(R)))];
end
end

function waterlineRange = getWaterlineRange(R, hRange, theta0Ref, opts)
if ~isfinite(theta0Ref) || theta0Ref <= 0
    theta0Ref = asin(min(max(mean(hRange) / max(R(isfinite(R))), eps), 1 - eps));
end
padding = getOption(opts, 'autoFitRangePaddingM', 3);
if isscalar(padding)
    padding = [padding, padding];
else
    padding = double(padding(:)).';
    if numel(padding) < 2
        padding = [padding(1), padding(1)];
    else
        padding = padding(1:2);
    end
end
padding(~isfinite(padding) | padding < 0) = 0;
mainRange = hRangeToSlantRange(hRange, theta0Ref);
waterlineRange = [mainRange(1) - padding(1), mainRange(2) + padding(2)];
waterlineRange(1) = max(waterlineRange(1), max(hRange) * (1 + 1e-9));
waterlineRange(2) = min(waterlineRange(2), max(R(isfinite(R))));
if ~(waterlineRange(2) > waterlineRange(1))
    waterlineRange = getAutoRange(R, hRange, theta0Ref, opts);
end
end

function mainRange = hRangeToSlantRange(hRange, theta0Ref)
sinTheta = max(sin(theta0Ref), eps);
mainRange = [min(hRange) / sinTheta, max(hRange) / sinTheta];
end

function [cfarRange, ok] = getCfarRange(R, sampleOrDiag, opts)
counts = getFieldDeep(sampleOrDiag, {'rangeDetectionCounts'}, []);
if isempty(counts)
    cfarInfo = getFieldDeep(sampleOrDiag, {'cfarInfo'}, struct());
    counts = getFieldDeep(cfarInfo, {'rangeDetectionCounts'}, []);
end
counts = double(counts(:)).';
if numel(counts) ~= numel(R) || ~any(isfinite(counts)) || max(counts) <= 0
    cfarRange = [NaN, NaN];
    ok = false;
    return;
end
counts = smoothVectorLocal(counts, getOption(opts, 'cfarCountSmoothBins', 3));
threshold = max(getOption(opts, 'cfarMinDetectionsPerRange', 1), ...
    getOption(opts, 'cfarCountThresholdFraction', 0.05) * max(counts));
active = counts >= threshold;
segments = maskSegments(active);
minContig = getOption(opts, 'cfarMinContiguousBins', 1);
bestIdx = 0;
bestScore = -inf;
for k = 1:size(segments, 1)
    len = segments(k, 2) - segments(k, 1) + 1;
    if len < minContig
        continue;
    end
    segCounts = counts(segments(k, 1):segments(k, 2));
    score = sum(segCounts) + 0.1 * max(segCounts) + 0.01 * len;
    if score > bestScore
        bestScore = score;
        bestIdx = k;
    end
end
if bestIdx == 0
    cfarRange = [NaN, NaN];
    ok = false;
else
    cfarRange = [R(segments(bestIdx, 1)), R(segments(bestIdx, 2))];
    ok = all(isfinite(cfarRange)) && cfarRange(2) >= cfarRange(1);
end
end

function cfarMask = getCfarMask(sampleOrDiag, R)
cfarMask = getFieldDeep(sampleOrDiag, {'cfarRangeMask'}, []);
if isempty(cfarMask)
    cfarInfo = getFieldDeep(sampleOrDiag, {'cfarInfo'}, struct());
    cfarMask = getFieldDeep(cfarInfo, {'cfarRangeMask'}, []);
end
cfarMask = logical(cfarMask(:)).';
if numel(cfarMask) ~= numel(R)
    cfarMask = [];
end
end

function [fitRange, rangeInfo] = fallback(priorRange, rangeInfo, reason)
fitRange = priorRange;
rangeInfo.mode = 'cfar-fallback';
rangeInfo.fallbackUsed = true;
rangeInfo.fallbackReason = appendReason(rangeInfo.fallbackReason, reason);
end

function segments = maskSegments(mask)
mask = logical(mask(:)).';
padded = [false, mask, false];
starts = find(diff(padded) == 1);
stops = find(diff(padded) == -1) - 1;
segments = [starts(:), stops(:)];
end

function y = smoothVectorLocal(x, n)
x = x(:).';
n = max(1, round(n));
if n <= 1
    y = x;
else
    kernel = ones(1, n) / n;
    y = conv(x, kernel, 'same');
end
end

function value = getFieldDeep(s, names, defaultValue)
value = defaultValue;
if ~isstruct(s)
    return;
end
cur = s;
for k = 1:numel(names)
    if isstruct(cur) && isfield(cur, names{k})
        cur = cur.(names{k});
    else
        return;
    end
end
value = cur;
end

function tf = hasOption(opts, name)
tf = isfield(opts, name) && ~isempty(opts.(name));
end

function text = appendReason(text, reason)
if isempty(text)
    text = reason;
else
    text = sprintf('%s %s', text, reason);
end
end

function value = getOption(opts, name, defaultValue)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = defaultValue;
end
end

