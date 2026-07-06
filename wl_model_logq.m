function logq = wl_model_logq(h, scatterExp, R, theta0, sigmaTheta)
%WL_MODEL_LOGQ Logarithm of the water-surface model q_i(h, scatterExp).
%
% q_i = exp(-((asin(h/R_i)-theta0)^2)/sigmaTheta^2) ...
%       * (h/R_i)^scatterExp / (R_i^3 * sqrt(1-(h/R_i)^2))

R = double(R(:)).';
h = double(h);
scatterExp = double(scatterExp);
theta0 = double(theta0);
sigmaTheta = double(sigmaTheta);

if ~(isfinite(h) && h > 0)
    logq = nan(size(R));
    return;
end
if ~(isfinite(scatterExp) && isfinite(theta0) && isfinite(sigmaTheta) && sigmaTheta > 0)
    logq = nan(size(R));
    return;
end

x = h ./ R;
invalid = ~isfinite(R) | R <= 0 | x <= 0 | x >= 1;

xSafe = min(max(x, eps), 1 - eps);
psi = asin(xSafe);

logq = -((psi - theta0).^2) ./ (sigmaTheta.^2) ...
    + scatterExp .* log(xSafe) ...
    - 3 .* log(R) ...
    - 0.5 .* log(1 - xSafe.^2);

logq(invalid) = NaN;
end
