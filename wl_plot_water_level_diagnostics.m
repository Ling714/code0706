function wl_plot_water_level_diagnostics(sample, calib, result, ~)
%WL_PLOT_WATER_LEVEL_DIAGNOSTICS Plot estimation diagnostics.

R = sample.range_m(:).';
mask = result.diagnostics.rangeGateMask;

figure('Name', '单文件估计：距离功率与模型拟合诊断');
subplot(2, 1, 1);
hLegend = [];
legendText = {};
if isfield(sample, 'powerRangeRaw')
    hRaw = semilogy(R, max(sample.powerRangeRaw, eps), 'Color', [0.70 0.70 0.70], 'LineWidth', 1.0); hold on;
else
    hRaw = semilogy(R, max(sample.powerRange, eps), 'Color', [0.70 0.70 0.70], 'LineWidth', 1.0); hold on;
end
hLegend(end+1) = hRaw;
legendText(end+1) = {'原始距离功率'};
if isfield(sample, 'powerRangeDenoised')
    hDenoised = semilogy(R, max(sample.powerRangeDenoised, eps), 'b-', 'LineWidth', 1.1);
    hLegend(end+1) = hDenoised;
    legendText(end+1) = {'扣噪后距离功率'};
end
hFit = semilogy(R(mask), max(exp(sample.logPower(mask)), eps), 'ko', 'MarkerSize', 4);
hModel = semilogy(R(mask), max(exp(result.predLogPower(mask)), eps), 'r-', 'LineWidth', 1.4);
hLegend(end+1:end+2) = [hFit, hModel];
legendText(end+1:end+2) = {'参与拟合的距离门', '模型预测功率'};
if isfield(result, 'fitRange') && all(isfinite(result.fitRange))
    yLimit = ylim;
    hLeft = plot([result.fitRange(1) result.fitRange(1)], yLimit, 'k--');
    plot([result.fitRange(2) result.fitRange(2)], yLimit, 'k--');
    hLegend(end+1) = hLeft;
    legendText(end+1) = {'拟合距离边界'};
end
grid on;
xlabel('斜距 R / m');
ylabel('功率');
title(sprintf('距离向功率与模型拟合，估计高度 h=%.4f m', result.height_m));
legend(hLegend, legendText, 'Location', 'best');

subplot(2, 1, 2);
plot(R(mask), result.residualLog(mask), 'bo-', 'LineWidth', 1.1, 'DisplayName', 'log残差 = 观测log功率 - 模型log功率'); hold on;
plot([min(R(mask)) max(R(mask))], [0 0], 'k--', 'DisplayName', '零残差参考线');
grid on;
xlabel('斜距 R / m');
ylabel('log残差');
title('拟合残差随距离门的变化');
legend('Location', 'best');

figure('Name', '单文件估计：高度目标函数 J(h)');
plot(result.diagnostics.hGrid, result.diagnostics.JGrid, 'b-', 'LineWidth', 1.2, 'DisplayName', '固定定标参数后的 J(h)'); hold on;
plot(result.height_m, result.objectiveValue, 'ro', 'MarkerFaceColor', 'r', 'DisplayName', '估计高度处的最小值');
if isfinite(sample.height_m)
    yLimit = ylim;
    plot([sample.height_m sample.height_m], yLimit, 'm--', 'LineWidth', 1.0, 'DisplayName', '文件中已知真实高度');
end
grid on;
xlabel('高度 h / m');
ylabel('目标函数 J(h)');
title(sprintf('高度搜索目标函数，估计高度 h=%.4f m', result.height_m));
legend('Location', 'best');

if isfield(result.diagnostics, 'objectiveGrid') && ~isempty(result.diagnostics.objectiveGrid)
    gridData = result.diagnostics.objectiveGrid;
    figure('Name', '单文件估计：二维目标函数 J(h,B) 诊断');
    subplot(3, 1, 1);
    JPlot = gridData.J;
    finiteJ = JPlot(isfinite(JPlot));
    if isempty(finiteJ)
        imagesc(gridData.scatterExpGrid, gridData.hGrid, nan(size(JPlot)));
        text(0.5, 0.5, 'J(h,B) 网格没有有限值：请检查有效距离门或高度/B搜索范围', ...
            'Units', 'normalized', 'HorizontalAlignment', 'center', 'Color', 'r', 'FontWeight', 'bold');
    else
        capHigh = percentileLocal(finiteJ, 95);
        if isfinite(capHigh)
            JPlot(JPlot > capHigh) = capHigh;
        end
        imagesc(gridData.scatterExpGrid, gridData.hGrid, JPlot);
        hold on;
        plot(calib.scatterExp, result.height_m, 'wo', 'MarkerFaceColor', 'r', 'MarkerSize', 6, 'DisplayName', '当前估计点');
        plot([calib.scatterExp calib.scatterExp], [min(gridData.hGrid) max(gridData.hGrid)], 'w--', 'LineWidth', 1.0, 'DisplayName', '定标得到的 B');
    end
    set(gca, 'YDir', 'normal');
    colorbar;
    xlabel('散射指数 B / scatterExp');
    ylabel('高度 h / m');
    title('二维目标函数 J(h,B)：颜色越暗/数值越小表示拟合越好');
    legend('Location', 'best');

    subplot(3, 1, 2);
    plot(gridData.hGrid, gridData.minJByH, 'b-', 'LineWidth', 1.2, 'DisplayName', '每个高度下对 B 取最优后的 min_B J(h,B)'); hold on;
    plot(result.height_m, result.objectiveValue, 'ro', 'MarkerFaceColor', 'r', 'DisplayName', '当前估计高度');
    if isfinite(sample.height_m)
        yLimit = ylim;
        plot([sample.height_m sample.height_m], yLimit, 'm--', 'LineWidth', 1.0, 'DisplayName', '文件中已知真实高度');
    end
    grid on;
    xlabel('高度 h / m');
    ylabel('每个高度下的最小 J');
    title('对每个高度 h，在所有 B 中取最优后的目标函数');
    legend('Location', 'best');

    subplot(3, 1, 3);
    plot(gridData.hGrid, gridData.bestBByH, 'g-', 'LineWidth', 1.2, 'DisplayName', '每个高度对应的最优 B'); hold on;
    plot([min(gridData.hGrid) max(gridData.hGrid)], [calib.scatterExp calib.scatterExp], 'r--', 'DisplayName', '定标固定使用的 B');
    grid on;
    xlabel('高度 h / m');
    ylabel('该高度下最优 B');
    title('B-h耦合诊断：不同高度对应的最优散射指数');
    legend('Location', 'best');
end

if isfield(sample, 'cfarInfo') && isfield(sample.cfarInfo, 'rangeDetectionCounts') && any(sample.cfarInfo.rangeDetectionCounts > 0)
    figure('Name', 'CFAR诊断：各距离门检测数量');
    bar(R, sample.cfarInfo.rangeDetectionCounts, 1.0, 'FaceColor', [0.2 0.45 0.85], 'EdgeColor', 'none', 'DisplayName', '每个距离门的CFAR检测数量');
    hold on;
    if isfield(sample, 'cfarRangeMask') && numel(sample.cfarRangeMask) == numel(R) && any(sample.cfarRangeMask)
        yLimit = ylim;
        plot(R(sample.cfarRangeMask), yLimit(2) * ones(1, nnz(sample.cfarRangeMask)), 'r.', 'MarkerSize', 7, 'DisplayName', 'CFAR选中的拟合距离门');
    end
    grid on;
    xlabel('斜距 R / m');
    ylabel('CFAR检测数量');
    title('CFAR按距离门统计的检测数量');
    legend('Location', 'best');
end
end

function p = percentileLocal(x, pct)
x = sort(x(:));
x = x(isfinite(x));
if isempty(x)
    p = nan;
    return;
end
idx = 1 + (numel(x) - 1) * pct / 100;
lo = floor(idx);
hi = ceil(idx);
if lo == hi
    p = x(lo);
else
    p = x(lo) + (idx - lo) * (x(hi) - x(lo));
end
end
