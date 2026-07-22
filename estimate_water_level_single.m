%ESTIMATE_WATER_LEVEL_SINGLE Estimate height of one side-scan echo file.
%
% First run calibrate_water_level_model.m to save a calibration MAT file.
% This script loads that calibration, fixes scatterExp and h-log(C), then
% estimates the height of one selected echo file. Raw BIN files are read
% using the same processing flow as jiebaoltk05.m.

clear; clc;

[calibFile, calibPath] = uigetfile('water_level_calib_*.mat', ...
    '先选择定标结果 MAT 文件 water_level_calib_*.mat', 'E:\镭通\侧扫水位数据');
if isequal(calibFile, 0)
    disp('用户取消定标参数选择。');
    return;
end
calibFullPath = fullfile(calibPath, calibFile);
calibMat = load(calibFullPath, 'calib');
if ~isfield(calibMat, 'calib')
    error(['所选 MAT 文件中没有 calib 结构体。请先运行 calibrate_water_level_model.m 生成 ', ...
        'water_level_calib_*.mat；这里不能直接选择原始回波文件。\n当前选择: %s'], calibFullPath);
end
calib = calibMat.calib;

if isfield(calib, 'options')
    opts = calib.options;
else
    opts = wl_common_options();
end

% 新侧扫数据俯仰角为固定角度，不再叠加“雷达到目标中心连线”的下压角。
opts.useSimBeamGeometry = false;

% 根据定标高度范围和固定俯仰角自动计算拟合距离窗口：
%   R_water = h / sin(theta)
% 然后在该斜距范围两侧各留 autoFitRangePaddingM 米余量。
% 例如 theta=10.3 deg, h=5.0~5.2 m 时，水面斜距约 28.0~29.1 m；
% padding=3 m 会自动使用约 25.0~32.1 m 的拟合窗口。
opts.fitRangeMode = 'waterline';
opts.autoFitRangePaddingM = 3;

% 排查/实测侧扫数据时，水面回波可能集中在近零多普勒，先不排除近零速度。
opts.minAbsVelocity = 0;

% 如果定标时 scatterExp 曾贴边，可临时放宽；若需要保守使用定标文件原设置，可注释下一行。
opts.scatterExpBounds = [-20, 20];

% 单文件估计默认打开 J(h,B) 诊断，便于观察是否贴边。
opts.enableObjectiveGridDiagnostics = true;

% %% 如需使用 CFAR 辅助拟合距离门，可改用这段。不开启则保持上面的 waterline 模式。
% opts.enableCfar = true;
% opts.fitRangeMode = 'cfar';
% opts.cfarFallbackToAutoRange = true;
%%

[echoFile, echoPath] = uigetfile({'*.bin;*.mat', '回波数据文件 (*.bin, *.mat)'; '*.*', '所有文件 (*.*)'}, ...
    '选择待估计高度的侧扫回波文件', 'E:\镭通\侧扫水位数据');
if isequal(echoFile, 0)
    disp('用户取消回波文件选择。');
    return;
end

sample = wl_load_side_scan_file(fullfile(echoPath, echoFile), opts);
result = wl_estimate_height_with_calib(sample, calib, opts);

fprintf('\n===== 高度估计结果 =====\n');
fprintf('文件: %s\n', sample.fileName);
fprintf('估计高度 h = %.6f m\n', result.height_m);
if isfinite(sample.height_m)
    fprintf('文件中已知高度 = %.6f m, 误差 = %.6f m\n', sample.height_m, result.height_m - sample.height_m);
end
fprintf('使用 scatterExp = %.8g\n', result.scatterExp);
fprintf('logC(h) = %.8g\n', result.logC_at_height);
fprintf('目标函数 J = %.8g\n', result.objectiveValue);
fprintf('残差 RMS = %.8g\n', result.residualRms);
fprintf('拟合距离范围 = %.3f ~ %.3f m, 有效距离门 = %d\n', ...
    result.fitRange(1), result.fitRange(2), result.diagnostics.numRangeGatesUsed);
if isfield(result, 'rangeInfo')
    fprintf('拟合距离模式 = %s\n', result.rangeInfo.mode);
    if isfield(result.rangeInfo, 'mainRangeForHRange') && all(isfinite(result.rangeInfo.mainRangeForHRange))
        fprintf('定标高度范围对应水面斜距 = %.3f ~ %.3f m\n', ...
            result.rangeInfo.mainRangeForHRange(1), result.rangeInfo.mainRangeForHRange(2));
    end
    if isfield(result.rangeInfo, 'waterlineRange') && all(isfinite(result.rangeInfo.waterlineRange))
        fprintf('自动水面拟合窗口 = %.3f ~ %.3f m\n', ...
            result.rangeInfo.waterlineRange(1), result.rangeInfo.waterlineRange(2));
    end
end
if isfield(sample, 'noiseFloor')
    fprintf('噪声底 = %.8g (%s)\n', sample.noiseFloor, sample.noiseInfo.mode);
end
if ~isempty(result.warnings)
    fprintf('\n警告/提示:\n');
    for iWarn = 1:numel(result.warnings)
        fprintf('- %s\n', result.warnings{iWarn});
    end
end

if opts.plotDiagnostics
    wl_plot_water_level_diagnostics(sample, calib, result, opts);
end

stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
outName = sprintf('water_level_estimate_%s.mat', stamp);
outPath = fullfile(echoPath, outName);
save(outPath, 'result', 'sample', 'calib', 'opts');
fprintf('\n估计结果已保存到:\n%s\n', outPath);
