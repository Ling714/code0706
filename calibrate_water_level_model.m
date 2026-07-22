%CALIBRATE_WATER_LEVEL_MODEL Calibrate scatterExp and h-log(C) curve.
%
% Select several side-scan BIN echo files with the same fixed pitch angle.
% Known heights and fixed pitch angles are read from filenames like
% 5m_10.3_1.bin, using the raw-data reading flow in jiebaoltk05.m.

clear; clc;

opts = wl_common_options();
opts.useSimBeamGeometry = false; % 新侧扫数据俯仰角为固定角度，不再叠加“雷达到目标中心连线”的下压角

%% 开启CFAR,不开启则这部分注释掉
% % 开启CFAR辅助拟合距离门
% opts.enableCfar = true;
% opts.fitRangeMode = 'cfar';
% opts.cfarFallbackToAutoRange = true;
% 
% % CFAR不要一开始设得太严格
% opts.cfarMinDetectionsPerRange = 1;
% opts.cfarCountThresholdFraction = 0.05;
% opts.cfarMinContiguousBins = 1;

%如果你大概知道水面回波在哪个距离范围,可以设置
% opts.enableCfar = true;
% opts.fitRangeMode = 'cfar';
% opts.minFitRange = 50;
% opts.maxFitRange = 150;
% opts.cfarFallbackToAutoRange = true;
%%
[files, pathName] = uigetfile({'*.bin;*.mat', '回波数据文件 (*.bin, *.mat)'; '*.*', '所有文件 (*.*)'}, ...
    '选择相同固定俯仰角的多个侧扫回波文件', 'E:\镭通\侧扫水位数据', 'MultiSelect', 'on');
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
    sampleK = wl_load_side_scan_file(fullFile, opts);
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
fprintf('拟合模式 = %s, 距离范围 = %.3f ~ %.3f m\n', ...
    calib.rangeInfo.mode, calib.fitRange(1), calib.fitRange(2));
fprintf('logC(h) 模型 = %s\n', calib.logCModel.type);
fprintf('有效距离门数量 = %d, 范围 %.3f ~ %.3f m\n', ...
    calib.fitDiagnostics.numRangeGatesUsed, calib.fitDiagnostics.rangeMinUsed, calib.fitDiagnostics.rangeMaxUsed);
if ~isempty(calib.warnings)
    fprintf('\n警告/提示:\n');
    for iWarn = 1:numel(calib.warnings)
        fprintf('- %s\n', calib.warnings{iWarn});
    end
end

T = table(calib.sourceFileNames(:), calib.sourceHeights_m(:), calib.sampleLogC(:), ...
    calib.sampleResidualRms(:), calib.sampleObjective(:), ...
    'VariableNames', {'FileName', 'Height_m', 'LogC', 'ResidualRms', 'Objective'});
disp(T);

if opts.plotDiagnostics
    figure('Name', '定标结果：h-log(C)曲线');
    hold on;
    hFine = linspace(min(calib.heights_m), max(calib.heights_m), 300);
    logCFine = arrayfun(@(h) wl_eval_logC_curve(h, calib.logCModel, opts), hFine);

    hasDuplicateHeights = numel(calib.sourceHeights_m) ~= numel(calib.heights_m);
    plot(calib.heights_m, calib.logC, 'bo', ...
        'MarkerSize', 8, 'LineWidth', 1.3, 'DisplayName', '同一高度合并后的 logC');
    plot(calib.sourceHeights_m, calib.sampleLogC, 'ko', ...
        'MarkerFaceColor', 'k', 'MarkerSize', 4, 'DisplayName', '每个输入文件单独估计的 logC');
    plot(hFine, logCFine, 'r-', 'LineWidth', 1.5, 'DisplayName', '最终用于估计的 logC(h) 曲线');
    grid on;
    xlabel('高度 h / m');
    ylabel('log(C)');
    title(sprintf('定标得到的 h-log(C) 曲线，scatterExp = %.4g', calib.scatterExp));
    if hasDuplicateHeights
        subtitleText = '黑点为每个文件的 logC；蓝圈为相同高度样本合并/平均后的 logC';
    else
        subtitleText = '当前输入高度没有重复：黑点和蓝圈代表同一批高度点，位置会完全重合';
    end
    text(0.02, 0.98, subtitleText, 'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'EdgeColor', [0.8 0.8 0.8]);
    legend('Location', 'best');
end

stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
outName = sprintf('water_level_calib_pitch%.15g_%s.mat', calib.theta0_deg, stamp);
outPath = fullfile(pathName, outName);
save(outPath, 'calib');

fprintf('\n定标参数已保存到:\n%s\n', outPath);
