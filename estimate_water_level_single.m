%ESTIMATE_WATER_LEVEL_SINGLE Estimate height of one echo MAT file.
%
% First run calibrate_water_level_model.m to save a calibration MAT file.
% This script loads that calibration, fixes scatterExp and h-log(C), then
% estimates the height of one selected echo file.

clear; clc;

[calibFile, calibPath] = uigetfile('water_level_calib_*.mat', '先选择定标结果 MAT 文件 water_level_calib_*.mat');
if isequal(calibFile, 0)
    disp('用户取消定标参数选择。');
    return;
end
calibFullPath = fullfile(calibPath, calibFile);
calibMat = load(calibFullPath, 'calib');
if ~isfield(calibMat, 'calib')
    error(['所选 MAT 文件中没有 calib 结构体。请先运行 calibrate_water_level_model.m 生成 ', ...
        'water_level_calib_*.mat；这里不能直接选择 俯仰*_高度*m.mat 原始回波文件。\n当前选择: %s'], calibFullPath);
end
calib = calibMat.calib;

if isfield(calib, 'options')
    opts = calib.options;
else
    opts = wl_common_options();
end

%% 开启CFAR,不开启则这部分注释掉
opts.enableCfar = true;
opts.fitRangeMode = 'cfar';
opts.cfarFallbackToAutoRange = true;
%%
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
fprintf('拟合距离范围 = %.3f ~ %.3f m, 有效距离门 = %d\n', ...
    result.fitRange(1), result.fitRange(2), result.diagnostics.numRangeGatesUsed);
if isfield(sample, 'noiseFloor')
    fprintf('噪声底 = %.8g (%s)\n', sample.noiseFloor, sample.noiseInfo.mode);
end
if ~isempty(result.warnings)
    fprintf('\n警告/提示:\n');
    for iWarn = 1:numel(result.warnings)
        fprintf('- %s\n', result.warnings{iWarn});
    end
end
if isfinite(sample.height_m)
    fprintf('文件中已知高度 = %.6f m, 误差 = %.6f m\n', sample.height_m, result.height_m - sample.height_m);
end

if opts.plotDiagnostics
    wl_plot_water_level_diagnostics(sample, calib, result, opts);
end

stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
outName = sprintf('water_level_estimate_%s.mat', stamp);
outPath = fullfile(echoPath, outName);
save(outPath, 'result', 'sample', 'calib');
fprintf('\n估计结果已保存到:\n%s\n', outPath);
