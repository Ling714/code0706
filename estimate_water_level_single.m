%ESTIMATE_WATER_LEVEL_SINGLE Estimate height of one echo MAT file.
%
% First run calibrate_water_level_model.m to save a calibration MAT file.
% This script loads that calibration, fixes scatterExp and h-log(C), then
% estimates the height of one selected echo file.

clear; clc;

[calibFile, calibPath] = uigetfile('*.mat', '选择定标参数 MAT 文件');
if isequal(calibFile, 0)
    disp('用户取消定标参数选择。');
    return;
end
calibMat = load(fullfile(calibPath, calibFile), 'calib');
if ~isfield(calibMat, 'calib')
    error('所选 MAT 文件中没有 calib 结构体。');
end
calib = calibMat.calib;

if isfield(calib, 'options')
    opts = calib.options;
else
    opts = wl_common_options();
end

[echoFile, echoPath] = uigetfile('*.mat', '选择待估计高度的回波 MAT 文件', '数据');
if isequal(echoFile, 0)
    disp('用户取消回波文件选择。');
    return;
end

sample = wl_load_echo_mat(fullfile(echoPath, echoFile), opts);
result = wl_estimate_height_with_calib(sample, calib, opts);

fprintf('\n===== 高度估计结果 =====\n');
fprintf('文件: %s\n', sample.fileName);
fprintf('估计高度 h = %.6f m\n', result.height_m);
fprintf('使用 scatterExp = %.8g\n', result.scatterExp);
fprintf('logC(h) = %.8g\n', result.logC_at_height);
fprintf('目标函数 J = %.8g\n', result.objectiveValue);
fprintf('残差 RMS = %.8g\n', result.residualRms);
if isfinite(sample.height_m)
    fprintf('文件中已知高度 = %.6f m, 误差 = %.6f m\n', sample.height_m, result.height_m - sample.height_m);
end

if opts.plotDiagnostics
    figure('Name', 'Height objective J(h)');
    plot(result.diagnostics.hGrid, result.diagnostics.JGrid, 'b-', 'LineWidth', 1.2);
    hold on;
    plot(result.height_m, result.objectiveValue, 'ro', 'MarkerFaceColor', 'r');
    grid on;
    xlabel('h / m');
    ylabel('J(h)');
    title(sprintf('高度搜索目标函数, h = %.4f m', result.height_m));

    mask = result.diagnostics.rangeGateMask;
    figure('Name', 'Observed vs model log power');
    plot(sample.range_m(mask), sample.logPower(mask), 'k.', 'DisplayName', '观测 log power');
    hold on;
    plot(sample.range_m(mask), result.predLogPower(mask), 'r-', 'LineWidth', 1.2, 'DisplayName', '模型 log power');
    grid on;
    xlabel('R / m');
    ylabel('log power');
    title(sprintf('观测与模型对比, h = %.4f m', result.height_m));
    legend('Location', 'best');
end

stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
outName = sprintf('water_level_estimate_%s.mat', stamp);
outPath = fullfile(echoPath, outName);
save(outPath, 'result', 'sample', 'calib');
fprintf('\n估计结果已保存到:\n%s\n', outPath);
