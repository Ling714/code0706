function [logC, residual, J] = wl_fit_logC_given_hB(logPower, logq, weights)
%WL_FIT_LOGC_GIVEN_HB Closed-form log(C) fit for fixed h and scatterExp.

logPower = double(logPower(:)).';
logq = double(logq(:)).';

if nargin < 3 || isempty(weights)
    weights = ones(size(logPower));
else
    weights = double(weights(:)).';
end

valid = isfinite(logPower) & isfinite(logq) & isfinite(weights) & weights > 0;
if ~any(valid)
    logC = NaN;
    residual = nan(size(logPower));
    J = Inf;
    return;
end

w = weights(valid);
y = logPower(valid) - logq(valid);
logC = sum(w .* y) / sum(w);

residual = nan(size(logPower));
residual(valid) = logPower(valid) - logC - logq(valid);
J = sum(w .* residual(valid).^2);
end
