%LEAVE_ONE_OUT_WATER_LEVEL_VALIDATION Leave-one-out height validation.
%
% Select n echo MAT files with the same elevation angle. For each file k,
% this script calibrates scatterExp and h-log(C) using the other n-1 files,
% then estimates the height of file k.

clear; clc;

%% 不开启CFAR
opts = wl_common_options();
opts.enableObjectiveGridDiagnostics = false; % 留一批处理默认关闭每折 J(h,B) 诊断网格，避免过慢

% %% 开启CFAR,不开启则这部分注释掉
% opts = wl_common_options();
% 
% % 留一批处理默认关闭每折 J(h,B) 诊断网格，避免过慢
% opts.enableObjectiveGridDiagnostics = false;
% 
% % 开启CFAR辅助拟合距离门
% opts.enableCfar = true;
% opts.fitRangeMode = 'cfar';
% opts.cfarFallbackToAutoRange = true;
% 
% % CFAR初始建议不要太严格
% opts.cfarMinDetectionsPerRange = 1;
% opts.cfarCountThresholdFraction = 0.05;
% opts.cfarMinContiguousBins = 1;
%%

[files, pathName] = uigetfile('*.mat', '选择相同俯仰角的多个回波 MAT 文件用于留一验证', '数据', 'MultiSelect', 'on');
if isequal(files, 0)
    disp('用户取消文件选择。');
    return;
end
if ischar(files)
    files = {files};
end
if numel(files) < 3
    error('留一验证至少建议选择 3 个文件；每轮需要用 n-1 个文件建立 h-log(C) 曲线。');
end

samples = [];
for k = 1:numel(files)
    fullFile = fullfile(pathName, files{k});
    sampleK = wl_load_echo_mat(fullFile, opts);
    if k == 1
        samples = sampleK;
    else
        samples(k) = sampleK; %#ok<SAGROW>
    end
    fprintf('读取 %s: h=%.4f m, 俯仰=%.4f deg\n', samples(k).fileName, samples(k).height_m, samples(k).el_deg);
end

n = numel(samples);
[~, heightOrder] = sort([samples.height_m]);
samples = samples(heightOrder);
fprintf('\n已按真实高度从低到高重新排序，后续留一验证和画图均按高度顺序进行。\n');
for k = 1:n
    fprintf('%2d) h=%.4f m  %s\n', k, samples(k).height_m, samples(k).fileName);
end
trueH = [samples.height_m];
estH = nan(1, n);
errH = nan(1, n);
absErrH = nan(1, n);
scatterExpEach = nan(1, n);
objectiveEach = nan(1, n);
residualRmsEach = nan(1, n);
numGatesEach = nan(1, n);
warningsEach = cell(1, n);
calibEach = cell(1, n);
resultEach = cell(1, n);

fprintf('\n===== 开始留一验证 =====\n');
for k = 1:n
    trainSamples = samples;
    testSample = trainSamples(k);
    trainSamples(k) = [];

    fprintf('\n[%d/%d] 测试文件: %s\n', k, n, testSample.fileName);
    calibK = wl_calibrate_scatter_model(trainSamples, opts);
    resultK = wl_estimate_height_with_calib(testSample, calibK, opts);

    estH(k) = resultK.height_m;
    errH(k) = estH(k) - trueH(k);
    absErrH(k) = abs(errH(k));
    scatterExpEach(k) = calibK.scatterExp;
    objectiveEach(k) = resultK.objectiveValue;
    residualRmsEach(k) = resultK.residualRms;
    numGatesEach(k) = resultK.diagnostics.numRangeGatesUsed;
    warningsEach{k} = resultK.warnings;
    calibEach{k} = calibK;
    resultEach{k} = resultK;

    fprintf('真实 h = %.6f m, 估计 h = %.6f m, 误差 = %.6f m, scatterExp = %.6g, 有效门 = %d\n', ...
        trueH(k), estH(k), errH(k), scatterExpEach(k), numGatesEach(k));
    if ~isempty(warningsEach{k})
        for iWarn = 1:numel(warningsEach{k})
            fprintf('  - %s\n', warningsEach{k}{iWarn});
        end
    end
end

fileNames = {samples.fileName}.';
warningCountEach = cellfun(@numel, warningsEach(:));
T = table(fileNames, trueH(:), estH(:), errH(:), absErrH(:), scatterExpEach(:), ...
    objectiveEach(:), residualRmsEach(:), numGatesEach(:), warningCountEach(:), ...
    'VariableNames', {'FileName', 'TrueHeight_m', 'EstimatedHeight_m', 'Error_m', ...
    'AbsError_m', 'ScatterExp', 'Objective', 'ResidualRms', 'NumRangeGates', 'WarningCount'});

summary = struct();
finiteAbsErr = absErrH(isfinite(absErrH));
finiteErr = errH(isfinite(errH));
summary.MAE = mean(finiteAbsErr);
summary.RMSE = sqrt(mean(finiteErr.^2));
summary.Bias = mean(finiteErr);
summary.MaxAbsError = max(finiteAbsErr);
summary.NumFiles = n;
summary.NumWarnings = sum(warningCountEach);
summary.NumBoundaryWarnings = nnz(warningCountEach > 0);

fprintf('\n===== 留一验证结果表 =====\n');
disp(T);
fprintf('\n===== 误差统计 =====\n');
fprintf('MAE          = %.6f m\n', summary.MAE);
fprintf('RMSE         = %.6f m\n', summary.RMSE);
fprintf('Bias         = %.6f m\n', summary.Bias);
fprintf('MaxAbsError  = %.6f m\n', summary.MaxAbsError);
fprintf('Warning折数   = %d/%d, Warning总数 = %d\n', summary.NumBoundaryWarnings, n, summary.NumWarnings);

if opts.plotDiagnostics
    validPlot = isfinite(trueH) & isfinite(estH) & isfinite(errH);
    if ~any(validPlot)
        warning('没有有效的留一估计点可用于画图，请检查 EstimatedHeight_m / Error_m 是否为 NaN。');
    else
        [truePlot, plotOrder] = sort(trueH(validPlot));
        estPlotAll = estH(validPlot);
        errPlotAll = errH(validPlot);
        warnPlotAll = warningCountEach(validPlot) > 0;
        estPlot = estPlotAll(plotOrder);
        errPlot = errPlotAll(plotOrder);
        warnPlot = warnPlotAll(plotOrder);
        scatterPlotAll = scatterExpEach(validPlot);
        gatesPlotAll = numGatesEach(validPlot);
        scatterPlot = scatterPlotAll(plotOrder);
        gatesPlot = gatesPlotAll(plotOrder);

        hMin = min([truePlot, estPlot]);
        hMax = max([truePlot, estPlot]);
        if hMax <= hMin
            pad = max(0.1, abs(hMin) * 0.01);
            hMin = hMin - pad;
            hMax = hMax + pad;
        end

        figure('Name', '留一验证：估计高度与真实高度对比');
        hold on;
        normalMask = ~warnPlot;
        if any(normalMask)
            plot(truePlot(normalMask), estPlot(normalMask), 'bo', ...
                'MarkerFaceColor', 'b', 'DisplayName', '正常折');
        end
        if any(warnPlot)
            plot(truePlot(warnPlot), estPlot(warnPlot), 'ro', ...
                'MarkerFaceColor', 'r', 'DisplayName', '有警告/贴边折');
        end
        plot([hMin hMax], [hMin hMax], 'k--', 'LineWidth', 1.2, 'DisplayName', '理想 y=x');
        grid on;
        xlabel('真实高度 / m');
        ylabel('估计高度 / m');
        title(sprintf('留一验证: MAE=%.4f m, RMSE=%.4f m, 有效折=%d/%d', ...
            summary.MAE, summary.RMSE, nnz(validPlot), n));
        legend('Location', 'best');
        axis equal;
        xlim([hMin hMax]);
        ylim([hMin hMax]);

        figure('Name', '留一验证：高度估计误差');
        hold on;
        plot(truePlot, errPlot, 'Color', [0.65 0.65 0.65], 'LineWidth', 1.0, 'DisplayName', '按高度排序连线');
        if any(normalMask)
            plot(truePlot(normalMask), errPlot(normalMask), 'bo', ...
                'MarkerFaceColor', 'b', 'DisplayName', '正常折');
        end
        if any(warnPlot)
            plot(truePlot(warnPlot), errPlot(warnPlot), 'ro', ...
                'MarkerFaceColor', 'r', 'DisplayName', '有警告/贴边折');
        end
        yAbsMax = max(abs(errPlot(isfinite(errPlot))));
        if isempty(yAbsMax) || ~isfinite(yAbsMax) || yAbsMax == 0
            yAbsMax = 0.1;
        end
        plot([hMin hMax], [0 0], 'k--', 'LineWidth', 1.0, 'DisplayName', '零误差');
        grid on;
        xlabel('真实高度 / m');
        ylabel('估计误差 / m');
        title('留一验证误差');
        legend('Location', 'best');
        xlim([hMin hMax]);
        ylim(1.1 * [-yAbsMax yAbsMax]);

        figure('Name', '留一验证：诊断信息');
        subplot(2, 1, 1);
        plot(truePlot, scatterPlot, 'mo-', 'MarkerFaceColor', 'm');
        grid on;
        xlabel('真实高度 / m');
        ylabel('scatterExp');
        title('每折定标得到的 scatterExp');

        subplot(2, 1, 2);
        bar(truePlot, gatesPlot);
        grid on;
        xlabel('真实高度 / m');
        ylabel('有效距离门数量');
        title('每折估计使用的有效距离门数量');
    end
end

stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
outName = sprintf('water_level_leave_one_out_%s.mat', stamp);
outPath = fullfile(pathName, outName);
save(outPath, 'T', 'summary', 'calibEach', 'resultEach', 'warningsEach', 'opts');
fprintf('\n留一验证结果已保存到:\n%s\n', outPath);
