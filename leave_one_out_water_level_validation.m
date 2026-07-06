%LEAVE_ONE_OUT_WATER_LEVEL_VALIDATION Leave-one-out height validation.
%
% Select n echo MAT files with the same elevation angle. For each file k,
% this script calibrates scatterExp and h-log(C) using the other n-1 files,
% then estimates the height of file k.

clear; clc;

opts = wl_common_options();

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
trueH = [samples.height_m];
estH = nan(1, n);
errH = nan(1, n);
absErrH = nan(1, n);
scatterExpEach = nan(1, n);
objectiveEach = nan(1, n);
residualRmsEach = nan(1, n);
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
    calibEach{k} = calibK;
    resultEach{k} = resultK;

    fprintf('真实 h = %.6f m, 估计 h = %.6f m, 误差 = %.6f m, scatterExp = %.6g\n', ...
        trueH(k), estH(k), errH(k), scatterExpEach(k));
end

fileNames = {samples.fileName}.';
T = table(fileNames, trueH(:), estH(:), errH(:), absErrH(:), scatterExpEach(:), ...
    objectiveEach(:), residualRmsEach(:), ...
    'VariableNames', {'FileName', 'TrueHeight_m', 'EstimatedHeight_m', 'Error_m', ...
    'AbsError_m', 'ScatterExp', 'Objective', 'ResidualRms'});

summary = struct();
finiteAbsErr = absErrH(isfinite(absErrH));
finiteErr = errH(isfinite(errH));
summary.MAE = mean(finiteAbsErr);
summary.RMSE = sqrt(mean(finiteErr.^2));
summary.Bias = mean(finiteErr);
summary.MaxAbsError = max(finiteAbsErr);
summary.NumFiles = n;

fprintf('\n===== 留一验证结果表 =====\n');
disp(T);
fprintf('\n===== 误差统计 =====\n');
fprintf('MAE          = %.6f m\n', summary.MAE);
fprintf('RMSE         = %.6f m\n', summary.RMSE);
fprintf('Bias         = %.6f m\n', summary.Bias);
fprintf('MaxAbsError  = %.6f m\n', summary.MaxAbsError);

if opts.plotDiagnostics
    figure('Name', 'Leave-one-out true vs estimated height');
    plot(trueH, estH, 'bo', 'MarkerFaceColor', 'b');
    hold on;
    hMin = min([trueH, estH]);
    hMax = max([trueH, estH]);
    plot([hMin hMax], [hMin hMax], 'r--', 'LineWidth', 1.2);
    grid on;
    xlabel('真实高度 / m');
    ylabel('估计高度 / m');
    title(sprintf('留一验证: MAE=%.4f m, RMSE=%.4f m', summary.MAE, summary.RMSE));
    axis equal;

    figure('Name', 'Leave-one-out height error');
    plot(trueH, errH, 'ko-', 'MarkerFaceColor', 'k');
    plot([hMin hMax], [0 0], 'r--', 'LineWidth', 1.0);
    grid on;
    xlabel('真实高度 / m');
    ylabel('估计误差 / m');
    title('留一验证误差');
end

stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
outName = sprintf('water_level_leave_one_out_%s.mat', stamp);
outPath = fullfile(pathName, outName);
save(outPath, 'T', 'summary', 'calibEach', 'resultEach', 'opts');
fprintf('\n留一验证结果已保存到:\n%s\n', outPath);
