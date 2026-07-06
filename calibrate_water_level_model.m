%CALIBRATE_WATER_LEVEL_MODEL Calibrate scatterExp and h-log(C) curve.
%
% Select several MAT echo files with the same elevation angle. Their known
% heights are read from params.radar_pos(3) or from filenames like
% 俯仰5_高度7m.mat.

clear; clc;

opts = wl_common_options();

[files, pathName] = uigetfile('*.mat', '选择相同俯仰角的多个回波 MAT 文件', '数据', 'MultiSelect', 'on');
if isequal(files, 0)
    disp('用户取消文件选择。');
    return;
end
if ischar(files)
    files = {files};
end
if numel(files) < 2
    error('至少需要选择 2 个不同高度的文件来建立 h-log(C) 曲线。');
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

calib = wl_calibrate_scatter_model(samples, opts);

fprintf('\n===== 定标结果 =====\n');
fprintf('共同 scatterExp(模型 B) = %.8g\n', calib.scatterExp);
fprintf('俯仰角 theta0 = %.4f deg\n', calib.theta0_deg);
fprintf('sigmaTheta = %.4f deg\n', calib.sigmaTheta_deg);
fprintf('有效距离门数量 = %d, 范围 %.3f ~ %.3f m\n', ...
    calib.fitDiagnostics.numRangeGatesUsed, calib.fitDiagnostics.rangeMinUsed, calib.fitDiagnostics.rangeMaxUsed);

T = table(calib.sourceFileNames(:), calib.sourceHeights_m(:), calib.sampleLogC(:), ...
    calib.sampleResidualRms(:), calib.sampleObjective(:), ...
    'VariableNames', {'FileName', 'Height_m', 'LogC', 'ResidualRms', 'Objective'});
disp(T);

if opts.plotDiagnostics
    figure('Name', 'h-log(C) calibration');
    plot(calib.sourceHeights_m, calib.sampleLogC, 'ko', 'MarkerFaceColor', 'k');
    hold on;
    hFine = linspace(min(calib.heights_m), max(calib.heights_m), 300);
    logCFine = interp1(calib.heights_m, calib.logC, hFine, calib.logCInterpMethod);
    plot(calib.heights_m, calib.logC, 'bo', 'MarkerFaceColor', 'b');
    plot(hFine, logCFine, 'r-', 'LineWidth', 1.5);
    grid on;
    xlabel('h / m');
    ylabel('log(C)');
    title(sprintf('h-log(C), scatterExp = %.4g', calib.scatterExp));
    legend('每个文件估计 logC', '去重/平均后 logC', '插值曲线', 'Location', 'best');
end

stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
outName = sprintf('water_level_calib_pitch%.15g_%s.mat', calib.theta0_deg, stamp);
outPath = fullfile(pathName, outName);
save(outPath, 'calib');

fprintf('\n定标参数已保存到:\n%s\n', outPath);
