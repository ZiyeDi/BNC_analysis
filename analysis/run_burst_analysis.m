function metrics = run_burst_analysis(fileName, outputDir, config)

if nargin < 3, config = struct(); end
defaults = struct('DetectValleys', true, 'FixedNormalizedThreshold', 0.5000, ...
    'EnableAdaptiveThreshold', false, 'MaxISIWithinBurstSeconds', 0.04, ...
    'BurstingMeanSizeThreshold', 3.0, 'DatasetLabel', 'Signal');
names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(config, names{k}), config.(names{k}) = defaults.(names{k}); end
end
if ~isfolder(outputDir), mkdir(outputDir); end
if config.DetectValleys
    metrics = analyzeBio(fileName, outputDir, config);
else
    metrics = analyzeHardware(fileName, outputDir, config);
end
end

function metrics = analyzeBio(fileName, outputDir, config)
detectValleys = config.DetectValleys;
fixedNormalizedThreshold = config.FixedNormalizedThreshold;
maxISI_withinBurst = config.MaxISIWithinBurstSeconds;
cluster_threshold = config.BurstingMeanSizeThreshold;
saveFigName = 'Bio_Analysis_Result.png';

fprintf('🧬 生物脑电信号分析\n');
fprintf('====================\n');

% Read data and select the analysis window
fprintf('📂 读取数据: %s\n', fileName);
if ~isfile(fileName)
    error('❌ 找不到文件！');
end

try
    T = readtable(fileName);
    rawTime = T{:, 1};
    rawSig = T.Extra_uV; % The CA1 CSV already stores extracellular voltage in microvolts.
catch ME
    error('❌ 数据读取失败: %s', ME.message);
end

window30 = rawTime >= rawTime(1) & rawTime < rawTime(1) + 30;
rawTime = rawTime(window30);
rawSig = rawSig(window30);
nan_mask = isnan(rawSig);
if any(nan_mask)
    fprintf('⚠️  发现 %d 个NaN值，使用线性插值处理\n', sum(nan_mask));
    rawSig = fillmissing(rawSig, 'linear');
end

fprintf('📊 原始信号统计:\n');
fprintf('   时长: %.2f s, 采样点数: %d\n', rawTime(end)-rawTime(1), length(rawSig));
fprintf('   幅值范围: [%.2f, %.2f] uV\n', min(rawSig), max(rawSig));
fprintf('   均值: %.2f uV, 标准差: %.2f uV\n', mean(rawSig), std(rawSig));

% Normalize the signal
fprintf('\n🔧 信号预处理...\n');
signal_median = median(rawSig);
sig_no_dc = rawSig - signal_median;
sig_std = std(sig_no_dc);
sig_mad = median(abs(sig_no_dc - median(sig_no_dc))) / 0.6745;
noise_level = min(sig_std, sig_mad);

if range(sig_no_dc) > 10 * noise_level
    p_low = prctile(sig_no_dc, 0.1);
    p_high = prctile(sig_no_dc, 99.9);
    if (p_high - p_low) > 0
        sig_normalized = (sig_no_dc - p_low) / (p_high - p_low) - 0.5;
    else
        sig_normalized = sig_no_dc / (3 * noise_level);
    end
else
    sig_normalized = sig_no_dc / (3 * noise_level);
end

if detectValleys
    processSig = -sig_normalized;
    raw_for_plot = sig_normalized;
    fprintf('⬇️ 检测负向脉冲 (波谷检测)\n');
else
    processSig = sig_normalized;
    raw_for_plot = sig_normalized;
    fprintf('⬆️ 检测正向脉冲 (波峰检测)\n');
end

% Detect spikes
fprintf('\n🎯 阈值计算...\n');
abs_signal = abs(processSig - median(processSig));
MAD = median(abs_signal);
if MAD > 0
    noise_estimate = MAD / 0.6745;
else
    noise_estimate = std(processSig);
end
threshold_relative = fixedNormalizedThreshold;
threshold_absolute = threshold_relative;
fprintf('   噪声估计: %.4f\n', noise_estimate);
fprintf('   相对阈值: %.4f\n', threshold_relative);
fprintf('   检测阈值: %.4f (归一化单位)\n', threshold_absolute);

fprintf('\n⚡ 脉冲检测...\n');
if length(rawTime) > 1
    fs = 1 / mean(diff(rawTime));
else
    fs = 1000;
end
minPeakDist_samples = max(1, round(0.002 * fs));
[pks, locs] = findpeaks(processSig, 'MinPeakHeight', threshold_relative, ...
    'MinPeakDistance', minPeakDist_samples);
SpikeTimes = rawTime(locs);
if detectValleys
    RealAmps = -pks;
else
    RealAmps = pks;
end
fprintf('   检测到脉冲数: %d\n', length(SpikeTimes));
fprintf('   平均脉冲频率: %.2f Hz\n', length(SpikeTimes)/(rawTime(end)-rawTime(1)));

% Compute metrics and group bursts
fprintf('\n📈 量化指标计算...\n');
if length(SpikeTimes) >= 5
    ISIs = diff(SpikeTimes);
    mean_ISI = mean(ISIs);
    std_ISI = std(ISIs);
    cv_ISI = std_ISI / mean_ISI;

    SpikesPerBurst = []; BurstStartTimes = []; currentSpikes = 1; burst_start = SpikeTimes(1);
    for i = 1:length(ISIs)
        if ISIs(i) <= maxISI_withinBurst
            currentSpikes = currentSpikes + 1;
        else
            if currentSpikes > 1
                SpikesPerBurst = [SpikesPerBurst; currentSpikes];
                BurstStartTimes = [BurstStartTimes; burst_start];
            end
            currentSpikes = 1;
            if i < length(SpikeTimes), burst_start = SpikeTimes(i+1); end
        end
    end
    if currentSpikes > 1
        SpikesPerBurst = [SpikesPerBurst; currentSpikes];
        BurstStartTimes = [BurstStartTimes; burst_start];
    end

    num_bursts = length(SpikesPerBurst);
    if num_bursts > 0
        mean_burst_size = mean(SpikesPerBurst);
        burst_frequency = num_bursts / (rawTime(end) - rawTime(1));
        intra_burst_isis = ISIs(ISIs <= maxISI_withinBurst);
        intra_burst_freq = custom_ifelse(~isempty(intra_burst_isis), mean(1./intra_burst_isis), 0);
        inter_burst_isis = ISIs(ISIs > maxISI_withinBurst);
        inter_burst_interval = custom_ifelse(~isempty(inter_burst_isis), mean(inter_burst_isis), 0);
    else
        mean_burst_size = 0; burst_frequency = 0; intra_burst_freq = 0; inter_burst_interval = 0;
    end

    mean_amplitude = mean(RealAmps);
    std_amplitude = std(RealAmps);
    median_amplitude = median(RealAmps);

    fprintf('🔬 量化指标:\n');
    fprintf('   脉冲总数: %d\n', length(SpikeTimes));
    fprintf('   脉冲簇数量: %d\n', num_bursts);

    is_bursting = (mean_burst_size >= cluster_threshold) && (cv_ISI > 1.0);
else
    warning('脉冲数量不足，无法进行完整分析');
    ISIs = []; SpikesPerBurst = []; BurstStartTimes = [];
    mean_burst_size = 0; cv_ISI = 0; mean_amplitude = 0; std_amplitude = 0; median_amplitude = 0;
    num_bursts = 0; burst_frequency = 0; intra_burst_freq = 0; inter_burst_interval = 0; is_bursting = false; mean_ISI = 0;
end

% Plot the six panels
fprintf('\n🎨 生成可视化结果...\n');
fig = figure('Name', '生物脑电信号簇发放分析', 'Color', 'w', 'Position', [100, 100, 1400, 800]);

subplot(2, 3, 1);
start_time = rawTime(1); end_time = min(start_time + 10, rawTime(end));
time_mask = rawTime >= start_time & rawTime <= end_time;
plot_time = rawTime(time_mask); plot_sig = raw_for_plot(time_mask);
plot(plot_time, plot_sig, 'b', 'LineWidth', 0.8); hold on;
valid_spikes = SpikeTimes >= start_time & SpikeTimes <= end_time;
plot(SpikeTimes(valid_spikes), RealAmps(valid_spikes), 'ro', 'MarkerSize', 6, 'MarkerFaceColor', 'r', 'DisplayName', '脉冲');
yline(custom_ifelse(detectValleys, -threshold_absolute, threshold_absolute), 'r--', 'LineWidth', 1.5, 'DisplayName', '阈值');
title(['A. 归一化信号与脉冲检测 (显示10s)']); xlabel('时间 (s)'); ylabel('归一化幅值'); xlim([start_time, end_time]); legend('Location', 'best'); grid on; axis tight;

subplot(2, 3, 2);
if length(ISIs) >= 10
    histogram(ISIs, 50, 'Normalization', 'pdf', 'FaceColor', [0.2, 0.4, 0.8], 'EdgeColor', 'none'); hold on;
    xline(maxISI_withinBurst, 'r--', 'LineWidth', 1.5);
    if mean_ISI > 0, xline(mean_ISI, 'g--', 'LineWidth', 1.5); end
    set(gca, 'XScale', 'log'); title(['B. ISI分布 (CV=' num2str(cv_ISI, '%.2f') ')']); xlabel('ISI (s, 对数坐标)'); ylabel('概率密度'); grid on;
end

subplot(2, 3, 3);
if length(ISIs) >= 3
    scatter(ISIs(1:end-1), ISIs(2:end), 20, 'k', 'filled', 'MarkerFaceAlpha', 0.3); hold on;
    plot([min(ISIs), max(ISIs)], [min(ISIs), max(ISIs)], 'b--', 'LineWidth', 1);
    rectangle('Position', [0, 0, maxISI_withinBurst, maxISI_withinBurst], 'EdgeColor', 'r', 'LineWidth', 1, 'LineStyle', '--');
    set(gca, 'XScale', 'log', 'YScale', 'log'); xlabel('ISI_n (s)'); ylabel('ISI_{n+1} (s)'); title('C. 返回图'); axis equal; grid on;
end

subplot(2, 3, 4);
if ~isempty(SpikesPerBurst)
    histogram(SpikesPerBurst, 'BinMethod', 'integers', 'FaceColor', [0.8, 0.2, 0.2], 'EdgeColor', 'black'); hold on;
    if mean_burst_size > 0, xline(mean_burst_size, 'b--', 'LineWidth', 2); xline(cluster_threshold, 'r--', 'LineWidth', 2); end
    title(['D. 脉冲簇大小分布 (N=' num2str(num_bursts) ')']); xlabel('每个簇的脉冲数'); ylabel('频数'); grid on;
end

subplot(2, 3, 5);
if ~isempty(SpikeTimes)
    plot(SpikeTimes, 1:length(SpikeTimes), 'k.', 'MarkerSize', 8); xlabel('时间 (s)'); ylabel('脉冲序号'); title('E. 脉冲时间序列'); grid on;
end

subplot(2, 3, 6);
if ~isempty(RealAmps)
    histogram(RealAmps, 30, 'FaceColor', [0.5, 0.2, 0.8], 'EdgeColor', 'none', 'Normalization', 'pdf'); hold on;
    if mean_amplitude ~= 0, xline(mean_amplitude, 'r--', 'LineWidth', 2); xline(median_amplitude, 'g--', 'LineWidth', 2); end
    title('F. 脉冲幅值分布'); xlabel('归一化幅值'); ylabel('概率密度'); grid on;
end

sgtitle(sprintf('生物脑电信号分析 | 脉冲数: %d | 簇数: %d | 平均簇大小: %.2f | ISI变异系数: %.2f', length(SpikeTimes), num_bursts, mean_burst_size, cv_ISI), 'FontSize', 12, 'FontWeight', 'bold');

% Save tables, metrics and figures
fprintf('\n💾 保存结果文件到: %s\n', outputDir);

figA_sig_table = table(plot_time, plot_sig, 'VariableNames', {'Time_s', 'Normalized_Signal'});
writetable(figA_sig_table, fullfile(outputDir, 'FigA_Signal_10s.csv'));
if ~isempty(SpikeTimes)
    figA_spike_table = table(SpikeTimes(valid_spikes), RealAmps(valid_spikes), 'VariableNames', {'SpikeTime_s', 'Amplitude'});
    writetable(figA_spike_table, fullfile(outputDir, 'FigA_DetectedSpikes_10s.csv'));
end

if ~isempty(ISIs)
    figB_table = table(ISIs, 'VariableNames', {'ISI_s'});
    writetable(figB_table, fullfile(outputDir, 'FigB_ISI_Distribution.csv'));
end

if length(ISIs) >= 3
    figC_table = table(ISIs(1:end-1), ISIs(2:end), 'VariableNames', {'ISI_n', 'ISI_n_plus_1'});
    writetable(figC_table, fullfile(outputDir, 'FigC_ReturnMap.csv'));
end

if ~isempty(SpikesPerBurst)
    figD_table = table(SpikesPerBurst, 'VariableNames', {'Spikes_in_Burst'});
    writetable(figD_table, fullfile(outputDir, 'FigD_BurstSize_Distribution.csv'));
end

if ~isempty(SpikeTimes)
    figE_table = table(SpikeTimes, (1:length(SpikeTimes))', 'VariableNames', {'SpikeTime_s', 'Spike_Index'});
    writetable(figE_table, fullfile(outputDir, 'FigE_SpikeTimeSeries.csv'));
end

if ~isempty(RealAmps)
    figF_table = table(RealAmps, 'VariableNames', {'Amplitude_Normalized'});
    writetable(figF_table, fullfile(outputDir, 'FigF_Amplitude_Distribution.csv'));
end

writetable(table(SpikeTimes, RealAmps, 'VariableNames', {'Time_s', 'Amplitude_Normalized'}), fullfile(outputDir, 'Global_Full_Pulse_Data.csv'));
writetable(table(rawTime, raw_for_plot, 'VariableNames', {'Time_s', 'Normalized_Signal'}), fullfile(outputDir, 'Global_Normalized_Signal_Full.csv'));
if ~isempty(SpikesPerBurst)
    writetable(table((1:num_bursts)', SpikesPerBurst, BurstStartTimes, 'VariableNames', {'Burst_ID', 'Spikes_in_Burst', 'Start_Time_s'}), fullfile(outputDir, 'Global_Burst_Data.csv'));
end

quant_metrics = struct('Total_Spikes', length(SpikeTimes), 'Mean_ISI', mean_ISI, 'CV_ISI', cv_ISI, 'Num_Bursts', num_bursts, 'Mean_Burst_Size', mean_burst_size);
save(fullfile(outputDir, 'Bio_Quantitative_Metrics.mat'), 'quant_metrics');

fid = fopen(fullfile(outputDir, 'Bio_Analysis_Report.txt'), 'w');
fprintf(fid, '生物脑电信号簇发放分析报告\n================================\n');
fprintf(fid, '脉冲总数: %d\n脉冲簇数量: %d\n平均簇大小: %.2f\n', length(SpikeTimes), num_bursts, mean_burst_size);
fclose(fid);

try
    set(fig, 'PaperPositionMode', 'auto', 'InvertHardcopy', 'off', 'Renderer', 'painters');
    print(fig, fullfile(outputDir, saveFigName), '-dpng', '-r300', '-opengl');
    savefig(fig, fullfile(outputDir, 'Bio_Analysis_Result.fig'));
catch ME
    warning('App:SaveError', '保存图表时出错: %s', ME.message);
    saveas(fig, fullfile(outputDir, 'Bio_Analysis_Result.jpg'));
end
fprintf('🎉 生物脑电信号分析完成！全部文件保存在: %s\n', outputDir);

metrics = struct('datasetLabel', config.DatasetLabel, 'dataFile', fileName, ...
    'samplingRateHz', fs, 'durationSeconds', rawTime(end) - rawTime(1), ...
    'totalSpikes', quant_metrics.Total_Spikes, ...
    'meanFiringRateHz', length(SpikeTimes) / (rawTime(end) - rawTime(1)), ...
    'meanISISeconds', quant_metrics.Mean_ISI, 'cvISI', quant_metrics.CV_ISI, ...
    'numberOfBursts', quant_metrics.Num_Bursts, ...
    'meanBurstSize', quant_metrics.Mean_Burst_Size, 'burstFrequencyHz', burst_frequency, ...
    'intraBurstFrequencyHz', intra_burst_freq, 'interBurstIntervalSeconds', inter_burst_interval, ...
    'meanNormalizedAmplitude', mean_amplitude, 'standardDeviationAmplitude', std_amplitude, ...
    'detectionThreshold', threshold_relative, 'thresholdFactorUsed', NaN, ...
    'isBursting', is_bursting);
end

function metrics = analyzeHardware(fileName, outputDir, config)
detectValleys = config.DetectValleys;
fixedNormalizedThreshold = config.FixedNormalizedThreshold;
enableAdaptiveThreshold = config.EnableAdaptiveThreshold;
maxISI_withinBurst = config.MaxISIWithinBurstSeconds;
cluster_threshold = config.BurstingMeanSizeThreshold;
saveFigName = 'Hardware_Analysis_Result.png';

fprintf('🔧 硬件输出信号分析\n');
fprintf('====================\n');

% Read data and select the analysis window
fprintf('📂 读取数据: %s\n', fileName);
if ~isfile(fileName)
    error('❌ 找不到文件！');
end

try
    data = readmatrix(fileName);
    rawTime = data(:, 1);
    rawSig = data(:, 2);
catch
    try
        T = readtable(fileName);
        rawTime = T{:, 1};
        rawSig = T{:, 2};
    catch ME
        error('❌ 数据读取失败: %s', ME.message);
    end
end

window30 = rawTime >= rawTime(1) & rawTime < rawTime(1) + 30;
rawTime = rawTime(window30);
rawSig = rawSig(window30);
nan_mask = isnan(rawSig);
nan_count = sum(nan_mask);
if nan_count > 0
    fprintf('⚠️  发现 %d 个NaN值 (%.1f%%)\n', nan_count, 100*nan_count/length(rawSig));
    for i = 1:length(rawSig)
        if isnan(rawSig(i))
            j = i;
            while j <= length(rawSig) && isnan(rawSig(j))
                j = j + 1;
            end
            forward_val = NaN;
            if j <= length(rawSig)
                forward_val = rawSig(j);
            end

            k = i;
            while k >= 1 && isnan(rawSig(k))
                k = k - 1;
            end
            backward_val = NaN;
            if k >= 1
                backward_val = rawSig(k);
            end

            if ~isnan(forward_val) && ~isnan(backward_val)
                rawSig(i) = (forward_val + backward_val) / 2;
            elseif ~isnan(forward_val)
                rawSig(i) = forward_val;
            elseif ~isnan(backward_val)
                rawSig(i) = backward_val;
            else
                rawSig(i) = mean(rawSig, 'omitnan');
            end
        end
    end
end

if any(isnan(rawSig))
    error('❌ NaN值处理失败！');
end

fprintf('📊 原始信号统计:\n');
fprintf('   时长: %.2f s, 采样点数: %d\n', rawTime(end)-rawTime(1), length(rawSig));
fprintf('   幅值范围: [%.6f, %.6f] V\n', min(rawSig), max(rawSig));
fprintf('   均值: %.6f V, 标准差: %.6f V\n', mean(rawSig), std(rawSig));

% Normalize the signal
fprintf('\n🔧 信号预处理...\n');
signal_median = median(rawSig);
sig_no_dc = rawSig - signal_median;

sig_std = std(sig_no_dc);
sig_mad = median(abs(sig_no_dc - median(sig_no_dc))) / 0.6745;
noise_level = min(sig_std, sig_mad);

if range(sig_no_dc) > 10 * noise_level
    p_low = prctile(sig_no_dc, 0.1);
    p_high = prctile(sig_no_dc, 99.9);
    if (p_high - p_low) > 0
        sig_normalized = (sig_no_dc - p_low) / (p_high - p_low) - 0.5;
    else
        sig_normalized = sig_no_dc / (3 * noise_level);
    end
else
    sig_normalized = sig_no_dc / (3 * noise_level);
end

if detectValleys
    processSig = -sig_normalized;
    raw_for_plot = sig_normalized;
    fprintf('⬇️ 检测负向脉冲\n');
else
    processSig = sig_normalized;
    raw_for_plot = sig_normalized;
    fprintf('⬆️ 检测正向脉冲\n');
end

% Detect spikes
fprintf('\n🎯 阈值计算...\n');
abs_signal = abs(processSig - median(processSig));
MAD = median(abs_signal);
if MAD > 0
    noise_estimate = MAD / 0.6745;
else
    noise_estimate = std(processSig);
end

background_signal = processSig(abs(processSig) < 2 * noise_estimate);
if ~isempty(background_signal)
    noise_estimate2 = std(background_signal);
    noise_estimate = min(noise_estimate, noise_estimate2);
end

if noise_estimate == 0
    noise_estimate = 0.01 * range(processSig);
    fprintf('⚠️  使用启发式噪声估计: %.6f\n', noise_estimate);
end

threshold_relative = fixedNormalizedThreshold;
threshold_absolute = threshold_relative;
fprintf('   噪声估计: %.6f\n', noise_estimate);
fprintf('   相对阈值: %.6f\n', threshold_relative);
fprintf('   检测阈值: %.6f (归一化单位)\n', threshold_absolute);

fprintf('\n⚡ 脉冲检测...\n');
if length(rawTime) > 1
    fs = 1 / mean(diff(rawTime));
else
    fs = 1000;
end
minPeakDist_samples = max(1, round(0.002 * fs));

[pks, locs] = findpeaks(processSig, 'MinPeakHeight', threshold_relative, ...
    'MinPeakDistance', minPeakDist_samples);
SpikeTimes = rawTime(locs);

if detectValleys
    RealAmps = -pks;
else
    RealAmps = pks;
end

fprintf('   检测到脉冲数: %d\n', length(SpikeTimes));
fprintf('   平均脉冲频率: %.2f Hz\n', length(SpikeTimes)/(rawTime(end)-rawTime(1)));

if enableAdaptiveThreshold && length(SpikeTimes) < 50
    fprintf('⚠️  脉冲较少，尝试调整阈值...\n');

    threshold_factors = [2.0, 1.5, 1.2, 1.0, 0.8, 0.6];
    spike_counts = zeros(size(threshold_factors));

    for i = 1:length(threshold_factors)
        temp_threshold = threshold_factors(i) * noise_estimate;
        [temp_pks, temp_locs] = findpeaks(processSig, ...
            'MinPeakHeight', temp_threshold, ...
            'MinPeakDistance', minPeakDist_samples);
        spike_counts(i) = length(temp_pks);
    end

    valid_idx = find(spike_counts >= 50 & spike_counts <= 1000);
    if ~isempty(valid_idx)
        best_idx = valid_idx(1);
        threshold_relative = threshold_factors(best_idx) * noise_estimate;
        [pks, locs] = findpeaks(processSig, ...
            'MinPeakHeight', threshold_relative, ...
            'MinPeakDistance', minPeakDist_samples);
        SpikeTimes = rawTime(locs);

        if detectValleys
            RealAmps = -pks;
        else
            RealAmps = pks;
        end

        fprintf('✅ 使用新阈值因子 %.1f，检测到 %d 个脉冲\n', ...
            threshold_factors(best_idx), length(SpikeTimes));
    end
end

% Compute metrics and group bursts
fprintf('\n📈 量化指标计算...\n');
if length(SpikeTimes) >= 5
    ISIs = diff(SpikeTimes);
    mean_ISI = mean(ISIs);
    std_ISI = std(ISIs);
    cv_ISI = std_ISI / mean_ISI;

    SpikesPerBurst = [];
    BurstStartTimes = [];
    currentSpikes = 1;
    burst_start = SpikeTimes(1);

    for i = 1:length(ISIs)
        if ISIs(i) <= maxISI_withinBurst
            currentSpikes = currentSpikes + 1;
        else
            if currentSpikes > 1
                SpikesPerBurst = [SpikesPerBurst; currentSpikes];
                BurstStartTimes = [BurstStartTimes; burst_start];
            end
            currentSpikes = 1;
            if i < length(SpikeTimes)
                burst_start = SpikeTimes(i+1);
            end
        end
    end

    if currentSpikes > 1
        SpikesPerBurst = [SpikesPerBurst; currentSpikes];
        BurstStartTimes = [BurstStartTimes; burst_start];
    end

    num_bursts = length(SpikesPerBurst);
    if num_bursts > 0
        mean_burst_size = mean(SpikesPerBurst);
        burst_frequency = num_bursts / (rawTime(end) - rawTime(1));
        intra_burst_isis = ISIs(ISIs <= maxISI_withinBurst);
        if ~isempty(intra_burst_isis)
            intra_burst_freq = mean(1./intra_burst_isis);
        else
            intra_burst_freq = 0;
        end
        inter_burst_isis = ISIs(ISIs > maxISI_withinBurst);
        if ~isempty(inter_burst_isis)
            inter_burst_interval = mean(inter_burst_isis);
        else
            inter_burst_interval = 0;
        end
    else
        mean_burst_size = 0;
        burst_frequency = 0;
        intra_burst_freq = 0;
        inter_burst_interval = 0;
    end

    mean_amplitude = mean(RealAmps);
    std_amplitude = std(RealAmps);
    median_amplitude = median(RealAmps);

    fprintf('🔬 量化指标:\n');
    fprintf('   脉冲总数: %d\n', length(SpikeTimes));
    fprintf('   平均ISI: %.6f s\n', mean_ISI);
    fprintf('   ISI变异系数: %.4f\n', cv_ISI);
    fprintf('   脉冲簇数量: %d\n', num_bursts);
    fprintf('   平均簇大小: %.2f\n', mean_burst_size);
    fprintf('   簇内平均频率: %.2f Hz\n', intra_burst_freq);
    fprintf('   簇间平均间隔: %.6f s\n', inter_burst_interval);
    fprintf('   平均幅值: %.4f (归一化单位)\n', mean_amplitude);
    fprintf('   幅值标准差: %.4f\n', std_amplitude);

    is_bursting = (mean_burst_size >= cluster_threshold) && (cv_ISI > 1.0);
    if is_bursting
        fprintf('✅ 检测到簇发放模式！\n');
    else
        fprintf('⚠️  未检测到典型的簇发放模式\n');
    end

else
    warning('脉冲数量不足，无法进行完整分析');
    ISIs = [];
    SpikesPerBurst = [];
    BurstStartTimes = [];
    mean_burst_size = 0;
    cv_ISI = 0;
    mean_amplitude = 0;
    std_amplitude = 0;
    median_amplitude = 0;
    num_bursts = 0;
    burst_frequency = 0;
    intra_burst_freq = 0;
    inter_burst_interval = 0;
    is_bursting = false;
    mean_ISI = 0;
end

% Plot the six panels
fprintf('\n🎨 生成可视化结果...\n');
fig = figure('Name', '硬件输出信号簇发放分析', 'Color', 'w', ...
    'Position', [100, 100, 1400, 800]);

subplot(2, 3, 1);
start_time = rawTime(1);
end_time = min(start_time + 10, rawTime(end));
time_mask = rawTime >= start_time & rawTime <= end_time;
plot_time = rawTime(time_mask);
plot_sig = raw_for_plot(time_mask);

plot(plot_time, plot_sig, 'b', 'LineWidth', 0.8);
hold on;

valid_spikes = SpikeTimes >= start_time & SpikeTimes <= end_time;
plot(SpikeTimes(valid_spikes), RealAmps(valid_spikes), 'ro', ...
    'MarkerSize', 6, 'MarkerFaceColor', 'r', 'DisplayName', '脉冲');

% Burst starts are spike timestamps from this same sampling grid.
isBurstStart = ismember(plot_time, BurstStartTimes);
if any(isBurstStart)
    plot(plot_time(isBurstStart), plot_sig(isBurstStart), 'g^', ...
        'MarkerSize', 10, 'MarkerFaceColor', 'g', 'DisplayName', '簇起始');
end

if detectValleys
    yline(-threshold_absolute, 'r--', 'LineWidth', 1.5, 'DisplayName', '阈值');
else
    yline(threshold_absolute, 'r--', 'LineWidth', 1.5, 'DisplayName', '阈值');
end
title(['A. 归一化信号与脉冲检测 (N=' num2str(length(SpikeTimes)) ', 显示10s)']);
xlabel('时间 (s)'); ylabel('归一化幅值');
xlim([start_time, end_time]);
legend('Location', 'best', 'NumColumns', 3);
grid on; axis tight;

subplot(2, 3, 2);
if length(ISIs) >= 10
    histogram(ISIs, 50, 'Normalization', 'pdf', 'FaceColor', [0.2, 0.4, 0.8], 'EdgeColor', 'none'); hold on;
    xline(maxISI_withinBurst, 'r--', 'LineWidth', 1.5, 'DisplayName', sprintf('簇阈值=%.3fs', maxISI_withinBurst));
    if mean_ISI > 0
        xline(mean_ISI, 'g--', 'LineWidth', 1.5, 'DisplayName', sprintf('均值=%.6fs', mean_ISI));
    end
    set(gca, 'XScale', 'log');
    title(['B. ISI分布 (CV=' num2str(cv_ISI, '%.2f') ')']);
    xlabel('ISI (s, 对数坐标)'); ylabel('概率密度');
    legend('Location', 'best'); grid on;
else
    text(0.5, 0.5, 'ISI数据不足', 'HorizontalAlignment', 'center'); title('B. ISI分布'); axis off;
end

subplot(2, 3, 3);
if length(ISIs) >= 3
    scatter(ISIs(1:end-1), ISIs(2:end), 20, 'k', 'filled', 'MarkerFaceAlpha', 0.3); hold on;
    xlims = [min(ISIs), max(ISIs)];
    plot(xlims, xlims, 'b--', 'LineWidth', 1);
    rectangle('Position', [0, 0, maxISI_withinBurst, maxISI_withinBurst], 'EdgeColor', 'r', 'LineWidth', 1, 'LineStyle', '--');
    set(gca, 'XScale', 'log', 'YScale', 'log');
    xlabel('ISI_n (s)'); ylabel('ISI_{n+1} (s)');
    title('C. 返回图 (L型表示簇发放)'); axis equal; grid on;
else
    text(0.5, 0.5, 'ISI数据不足', 'HorizontalAlignment', 'center'); title('C. 返回图'); axis off;
end

subplot(2, 3, 4);
if ~isempty(SpikesPerBurst)
    histogram(SpikesPerBurst, 'BinMethod', 'integers', 'FaceColor', [0.8, 0.2, 0.2], 'EdgeColor', 'black'); hold on;
    if mean_burst_size > 0
        xline(mean_burst_size, 'b--', 'LineWidth', 2, 'DisplayName', sprintf('均值=%.2f', mean_burst_size));
        xline(cluster_threshold, 'r--', 'LineWidth', 2, 'DisplayName', sprintf('阈值=%.1f', cluster_threshold));
    end
    title(['D. 脉冲簇大小分布 (N=' num2str(num_bursts) ')']);
    xlabel('每个簇的脉冲数'); ylabel('频数');
    legend('Location', 'best'); grid on;
else
    text(0.5, 0.5, '未检测到脉冲簇', 'HorizontalAlignment', 'center'); title('D. 脉冲簇大小分布'); axis off;
end

subplot(2, 3, 5);
if ~isempty(SpikeTimes)
    plot(SpikeTimes, 1:length(SpikeTimes), 'k.', 'MarkerSize', 8);
    xlabel('时间 (s)'); ylabel('脉冲序号'); title('E. 脉冲时间序列'); grid on;
else
    text(0.5, 0.5, '无脉冲数据', 'HorizontalAlignment', 'center'); title('E. 脉冲时间序列'); axis off;
end

subplot(2, 3, 6);
if ~isempty(RealAmps)
    histogram(RealAmps, 30, 'FaceColor', [0.5, 0.2, 0.8], 'EdgeColor', 'none', 'Normalization', 'pdf'); hold on;
    if mean_amplitude ~= 0
        xline(mean_amplitude, 'r--', 'LineWidth', 2, 'DisplayName', sprintf('均值=%.3f', mean_amplitude));
        xline(median_amplitude, 'g--', 'LineWidth', 2, 'DisplayName', sprintf('中值=%.3f', median_amplitude));
    end
    if detectValleys
        xline(-threshold_absolute, 'k--', 'LineWidth', 2, 'DisplayName', sprintf('阈值=%.3f', -threshold_absolute));
    else
        xline(threshold_absolute, 'k--', 'LineWidth', 2, 'DisplayName', sprintf('阈值=%.3f', threshold_absolute));
    end
    title('F. 脉冲幅值分布'); xlabel('归一化幅值'); ylabel('概率密度');
    legend('Location', 'best'); grid on;
else
    text(0.5, 0.5, '无脉冲幅值数据', 'HorizontalAlignment', 'center'); title('F. 脉冲幅值分布'); axis off;
end

sgtitle(sprintf('硬件输出信号分析 | 脉冲数: %d | 簇数: %d | 平均簇大小: %.2f | ISI变异系数: %.2f', ...
    length(SpikeTimes), num_bursts, mean_burst_size, cv_ISI), 'FontSize', 12, 'FontWeight', 'bold');

% Save tables, metrics and figures
fprintf('\n💾 保存结果文件到: %s\n', outputDir);

try
    time_10s = plot_time(:);
    sig_10s = plot_sig(:);
    writetable(table(time_10s, sig_10s, 'VariableNames', {'Time_s', 'Normalized_Signal'}), ...
        fullfile(outputDir, 'FigA_Signal_10s.csv'));

    if ~isempty(SpikeTimes)
        spike_t_10s = SpikeTimes(valid_spikes); spike_t_10s = spike_t_10s(:);
        spike_amp_10s = RealAmps(valid_spikes); spike_amp_10s = spike_amp_10s(:);
        if ~isempty(spike_t_10s)
            writetable(table(spike_t_10s, spike_amp_10s, 'VariableNames', {'SpikeTime_s', 'Amplitude'}), ...
                fullfile(outputDir, 'FigA_DetectedSpikes_10s.csv'));
        end
    end
catch ME; warning('图A数据导出失败: %s', ME.message); end

try
    if ~isempty(ISIs)
        isi_col = ISIs(:);
        writetable(table(isi_col, 'VariableNames', {'ISI_s'}), ...
            fullfile(outputDir, 'FigB_ISI_Distribution.csv'));
    end
catch ME; warning('图B数据导出失败: %s', ME.message); end

try
    if length(ISIs) >= 3
        isi_n = ISIs(1:end-1); isi_n = isi_n(:);
        isi_n_plus_1 = ISIs(2:end); isi_n_plus_1 = isi_n_plus_1(:);
        writetable(table(isi_n, isi_n_plus_1, 'VariableNames', {'ISI_n', 'ISI_n_plus_1'}), ...
            fullfile(outputDir, 'FigC_ReturnMap.csv'));
    end
catch ME; warning('图C数据导出失败: %s', ME.message); end

try
    if ~isempty(SpikesPerBurst)
        spb_col = SpikesPerBurst(:);
        writetable(table(spb_col, 'VariableNames', {'Spikes_in_Burst'}), ...
            fullfile(outputDir, 'FigD_BurstSize_Distribution.csv'));
    end
catch ME; warning('图D数据导出失败: %s', ME.message); end

try
    if ~isempty(SpikeTimes)
        st_col = SpikeTimes(:);
        idx_col = (1:length(SpikeTimes))';
        writetable(table(st_col, idx_col, 'VariableNames', {'SpikeTime_s', 'Spike_Index'}), ...
            fullfile(outputDir, 'FigE_SpikeTimeSeries.csv'));
    end
catch ME; warning('图E数据导出失败: %s', ME.message); end

try
    if ~isempty(RealAmps)
        amp_col = RealAmps(:);
        writetable(table(amp_col, 'VariableNames', {'Amplitude_Normalized'}), ...
            fullfile(outputDir, 'FigF_Amplitude_Distribution.csv'));
    end
catch ME; warning('图F数据导出失败: %s', ME.message); end

try
    if ~isempty(SpikeTimes)
        global_st = SpikeTimes(:); global_amp = RealAmps(:);
        writetable(table(global_st, global_amp, 'VariableNames', {'Time_s', 'Amplitude_Normalized'}), ...
            fullfile(outputDir, 'Global_Full_Pulse_Data.csv'));
    end

    rawTime_col = rawTime(:); raw_for_plot_col = raw_for_plot(:);
    writetable(table(rawTime_col, raw_for_plot_col, 'VariableNames', {'Time_s', 'Normalized_Signal'}), ...
        fullfile(outputDir, 'Global_Normalized_Signal_Full.csv'));

    if ~isempty(SpikesPerBurst)
        b_id = (1:num_bursts)'; b_spb = SpikesPerBurst(:); b_start = BurstStartTimes(:);
        writetable(table(b_id, b_spb, b_start, 'VariableNames', {'Burst_ID', 'Spikes_in_Burst', 'Start_Time_s'}), ...
            fullfile(outputDir, 'Global_Burst_Data.csv'));
    end
catch ME; warning('全局数据导出时发生错误: %s', ME.message); end

quant_metrics = struct(...
    'Total_Spikes', length(SpikeTimes), 'Mean_ISI', mean_ISI, 'CV_ISI', cv_ISI, ...
    'Num_Bursts', num_bursts, 'Mean_Burst_Size', mean_burst_size);
save(fullfile(outputDir, 'Hardware_Quantitative_Metrics.mat'), 'quant_metrics');

try
    set(fig, 'PaperPositionMode', 'auto');
    set(fig, 'InvertHardcopy', 'off');
    set(fig, 'Renderer', 'painters');
    print(fig, fullfile(outputDir, saveFigName), '-dpng', '-r300', '-opengl');
    savefig(fig, fullfile(outputDir, 'Hardware_Analysis_Result.fig'));
catch ME
    warning('App:SaveError', '保存图表时出错 - %s', ME.message);
    try
        saveas(fig, fullfile(outputDir, 'Hardware_Analysis_Result.jpg'));
    catch
    end
end

fprintf('🎉 硬件信号分析完成！全部文件保存在: %s\n', outputDir);

metrics = struct('datasetLabel', config.DatasetLabel, 'dataFile', fileName, ...
    'samplingRateHz', fs, 'durationSeconds', rawTime(end) - rawTime(1), ...
    'totalSpikes', quant_metrics.Total_Spikes, ...
    'meanFiringRateHz', length(SpikeTimes) / (rawTime(end) - rawTime(1)), ...
    'meanISISeconds', quant_metrics.Mean_ISI, 'cvISI', quant_metrics.CV_ISI, ...
    'numberOfBursts', quant_metrics.Num_Bursts, ...
    'meanBurstSize', quant_metrics.Mean_Burst_Size, 'burstFrequencyHz', burst_frequency, ...
    'intraBurstFrequencyHz', intra_burst_freq, 'interBurstIntervalSeconds', inter_burst_interval, ...
    'meanNormalizedAmplitude', mean_amplitude, 'standardDeviationAmplitude', std_amplitude, ...
    'detectionThreshold', threshold_relative, 'thresholdFactorUsed', NaN, ...
    'isBursting', is_bursting);
end

function result = custom_ifelse(condition, true_val, false_val)
    if condition, result = true_val; else, result = false_val; end
end
