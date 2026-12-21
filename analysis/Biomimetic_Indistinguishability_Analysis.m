% =========================================================================
% Energy-envelope analysis.




% =========================================================================
clear; clc; close all;

%%

disp('>>> 正在加载数据源并对齐采样率 (Bio:50, HW:50)...');


projectRoot = fileparts(fileparts(mfilename('fullpath')));
dataDir = fullfile(projectRoot, 'data', 'raw');
file_bio = fullfile(dataDir, 'Gamma_1s_segments_output1.xlsx');
file_hw  = fullfile(dataDir, 'hardware_segments.xlsx');

data_bio = readmatrix(file_bio);
data_hw  = readmatrix(file_hw);

t_bio = data_bio(:, 1); 
t_hw_orig = data_hw(:, 1);
fs_bio = 1 / mean(diff(t_bio));      
fs_hw  = 1 / mean(diff(t_hw_orig));  



num_samples = 50; 
sigs_bio = data_bio(:, 2:num_samples+1); 
sigs_hw_orig = data_hw(:, 2:num_samples+1);   


disp('>>> 正在进行硬件信号重采样以对齐数学空间...');
sigs_hw = zeros(size(sigs_bio, 1), num_samples);
for i = 1:num_samples
    sigs_hw(:, i) = interp1(t_hw_orig, sigs_hw_orig(:, i), t_bio, 'spline');
end
fs = fs_bio; t_1s = t_bio;


disp('>>> 正在应用生理频段宽带滤波 (1-150Hz)...');
[b_base, a_base] = butter(4, [1, 150] / (fs / 2), 'bandpass');
for i = 1:num_samples
    sigs_bio(:, i) = filtfilt(b_base, a_base, sigs_bio(:, i)); 
    sigs_hw(:, i)  = filtfilt(b_base, a_base, sigs_hw(:, i));  
end


sigs_bio_norm = zscore(sigs_bio, 0, 1);
sigs_hw_norm  = zscore(sigs_hw, 0, 1);

sigs_bio_norm(isnan(sigs_bio_norm)) = 0;
sigs_hw_norm(isnan(sigs_hw_norm))   = 0;

%%
disp('>>> 正在提取能量包络动力学特征向量...');

features_bio = zeros(num_samples, 3); 
features_hw  = zeros(num_samples, 3);

for i = 1:num_samples
    features_bio(i, :) = extract_dynamics_features(sigs_bio_norm(:, i), fs); 
    features_hw(i, :)  = extract_dynamics_features(sigs_hw_norm(:, i), fs);  
end


features_bio(isnan(features_bio)) = 0; 
features_hw(isnan(features_hw)) = 0;

%%
disp('>>> 正在构建线性 SVM 分类器并进行 10 折交叉验证...');

X = [features_bio; features_hw];
Y = [ones(num_samples,1); zeros(num_samples,1)]; % Bio=1, HW=0



figure('Name', 'Classification & Feature Space', 'Position', [100, 100, 1100, 480]);


subplot(1, 2, 1);

X_std = zscore(X, 0, 1);
scatter3(X_std(Y==1, 1), X_std(Y==1, 2), X_std(Y==1, 3), 40, 'b', 'filled', ...
    'MarkerEdgeColor', 'k', 'MarkerFaceAlpha', 0.6); hold on;
scatter3(X_std(Y==0, 1), X_std(Y==0, 2), X_std(Y==0, 3), 40, 'r', '^', 'filled', ...
    'MarkerEdgeColor', 'k', 'MarkerFaceAlpha', 0.6);

grid on; axis tight;
xlabel('Std. Skewness', 'FontWeight', 'bold');
ylabel('Std. PSD Slope', 'FontWeight', 'bold');
zlabel('Std. Fano Factor', 'FontWeight', 'bold');
title('A: standardized 3D Feature Space', 'FontSize', 12);
legend('Biological (PFC)', 'Hardware (Biomimetic)', 'Location', 'northeast');
view(35, 25);



SVMModel = fitcsvm(X, Y, 'Standardize', true, 'KernelFunction', 'linear');
ScoreSVMModel = fitSVMPosterior(SVMModel); 
CVSVMModel = crossval(ScoreSVMModel, 'KFold', 10);
[~, scores] = kfoldPredict(CVSVMModel);
[X_roc, Y_roc, ~, AUC] = perfcurve(Y, scores(:,2), 1);


subplot(1, 2, 2);
plot(X_roc, Y_roc, 'LineWidth', 3, 'Color', '#D95319'); hold on;
plot([0 1], [0 1], 'k--', 'LineWidth', 1.5);
xlabel('False Positive Rate (FPR)', 'FontWeight', 'bold');
ylabel('True Positive Rate (TPR)', 'FontWeight', 'bold');
title('B: SVM Classification Performance', 'FontSize', 12);
text(0.5, 0.3, sprintf('AUC = %.3f', AUC), 'FontSize', 14, 'FontWeight', 'bold', 'Color', '#D95319');
legend('Linear SVM ROC', 'Random Guess (AUC=0.5)', 'Location', 'southeast');
set(gca, 'FontSize', 11, 'LineWidth', 1.2); grid on;

%%

disp('>>> 正在生成小提琴统计分布图 (带 Swarm 散点)...');


group_labels = [repmat({'Bio'}, num_samples, 1); repmat({'HW'}, num_samples, 1)];

data_skew = [features_bio(:, 1); features_hw(:, 1)];
data_psd  = [features_bio(:, 2); features_hw(:, 2)];
data_fano = [features_bio(:, 3); features_hw(:, 3)];


p_skew = ranksum(features_bio(:, 1), features_hw(:, 1));
p_psd  = ranksum(features_bio(:, 2), features_hw(:, 2));
p_fano = ranksum(features_bio(:, 3), features_hw(:, 3));

figure('Name', 'Statistical Distributions', 'Position', [150, 150, 1200, 450]);



subplot(1, 3, 1);
boxchart(categorical(group_labels), data_skew, 'BoxFaceColor', '#7E2F8E', 'MarkerStyle', 'none'); hold on;
swarmchart(categorical(group_labels), data_skew, 20, 'k', 'filled', 'MarkerFaceAlpha', 0.4, 'XJitterWidth', 0.5);
ylabel('Envelope Skewness', 'FontWeight', 'bold');
title(sprintf('A: Asymmetry\n(P = %.4f)', p_skew));
set(gca, 'FontSize', 12, 'LineWidth', 1.2); grid on;


subplot(1, 3, 2);
boxchart(categorical(group_labels), data_psd, 'BoxFaceColor', '#0072BD', 'MarkerStyle', 'none'); hold on;
swarmchart(categorical(group_labels), data_psd, 20, 'k', 'filled', 'MarkerFaceAlpha', 0.4, 'XJitterWidth', 0.5);
ylabel('Envelope PSD Slope (1/f)', 'FontWeight', 'bold');
title(sprintf('B: Long-range Scaling\n(P = %.4f)', p_psd));
set(gca, 'FontSize', 12, 'LineWidth', 1.2); grid on;


subplot(1, 3, 3);
boxchart(categorical(group_labels), data_fano, 'BoxFaceColor', '#77AC30', 'MarkerStyle', 'none'); hold on;
swarmchart(categorical(group_labels), data_fano, 20, 'k', 'filled', 'MarkerFaceAlpha', 0.4, 'XJitterWidth', 0.5);
ylabel('Burst Fano Factor', 'FontWeight', 'bold');
title(sprintf('C: Spiking Variability\n(P = %.4f)', p_fano));
set(gca, 'FontSize', 12, 'LineWidth', 1.2); grid on;

%%
disp('=========================================================');
disp('          动力学本质版：3D 物理特征均值对比诊断');
disp('=========================================================');
fprintf('1. 能量包络偏度 (Skewness): Bio = %7.4f,  HW = %7.4f (P=%.4f)\n', mean(features_bio(:,1)), mean(features_hw(:,1)), p_skew);
fprintf('2. 包络临界斜率 (PSD Slope): Bio = %7.4f,  HW = %7.4f (P=%.4f)\n', mean(features_bio(:,2)), mean(features_hw(:,2)), p_psd);
fprintf('3. 爆发变异性 (Fano Factor): Bio = %7.4f,  HW = %7.4f (P=%.4f)\n', mean(features_bio(:,3)), mean(features_hw(:,3)), p_fano);
disp('=========================================================');


outputFolder = fullfile(projectRoot, 'results', 'biomimetic_indistinguishability');
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

disp('>>> 正在导出绘图数据至 CSV 文件...');


table_roc = table(X_roc, Y_roc, 'VariableNames', {'FalsePositiveRate', 'TruePositiveRate'});
writetable(table_roc, fullfile(outputFolder, 'PlotData_Figure1B_ROC.csv'));


std_features_table = table(categorical(group_labels), X_std(:,1), X_std(:,2), X_std(:,3), ...
    'VariableNames', {'GroupLabel', 'StdSkewness', 'StdPSDSlope', 'StdFanoFactor'});
writetable(std_features_table, fullfile(outputFolder, 'PlotData_Figure1A_3DScatter.csv'));


raw_features_table = table(categorical(group_labels), [features_bio(:,1); features_hw(:,1)], ...
    [features_bio(:,2); features_hw(:,2)], [features_bio(:,3); features_hw(:,3)], ...
    'VariableNames', {'GroupLabel', 'Skewness', 'PSDSlope', 'FanoFactor'});
writetable(raw_features_table, fullfile(outputFolder, 'PlotData_Figure2_Distributions.csv'));

disp('>>> 所有分析、绘图与数据导出(CSV)完美结束！');
%%
disp('>>> 正在导出标准化信号数据为 Excel 文件...');


if ~exist('outputFolder', 'var')
    outputFolder = 'E:';
    if ~exist(outputFolder, 'dir'), mkdir(outputFolder); end
end


bio_data4export = [t_1s, sigs_bio_norm];
T_bio = array2table(bio_data4export, ...
    'VariableNames', ['Time', strcat('BioCh', string(1:num_samples))]);
writetable(T_bio, fullfile(outputFolder, 'Processed_BioSignals_Normalized.xlsx'));


hw_data4export = [t_1s, sigs_hw_norm];
T_hw = array2table(hw_data4export, ...
    'VariableNames', ['Time', strcat('HWCh', string(1:num_samples))]);
writetable(T_hw, fullfile(outputFolder, 'Processed_HWSignals_Normalized.xlsx'));

disp('>>> Excel 文件已保存至：');
disp(fullfile(outputFolder, 'Processed_BioSignals_Normalized.xlsx'));
disp(fullfile(outputFolder, 'Processed_HWSignals_Normalized.xlsx'));


figure('Name', 'Normalized Signal Waveforms (All Channels)', 'Position', [200, 200, 1200, 600]);


subplot(1,2,1);
plot(t_1s, sigs_bio_norm, 'LineWidth', 0.5, 'Color', [0, 0.4470, 0.7410, 0.3]);
xlabel('Time (s)'); ylabel('Normalized Amplitude');
title('Biological Signals (50 channels, normalized)');
grid on; axis tight; xlim([0, 1]);


subplot(1,2,2);
plot(t_1s, sigs_hw_norm, 'LineWidth', 0.5, 'Color', [0.8500, 0.3250, 0.0980, 0.3]);
xlabel('Time (s)'); ylabel('Normalized Amplitude');
title('Hardware Signals (50 channels, normalized)');
grid on; axis tight; xlim([0, 1]);


saveas(gcf, fullfile(outputFolder, 'Normalized_Signal_Waveforms.png'));
disp('>>> 波形图已保存至：');
disp(fullfile(outputFolder, 'Normalized_Signal_Waveforms.png'));
%% =========================================================



% =========================================================
function feats = extract_dynamics_features(sig, fs)
    feats = zeros(1, 3);
    

    env_raw = abs(hilbert(sig));
    
    % =========================================================





    % =========================================================
    tau_m = round(fs * 0.02);
    env_integrated = smoothdata(env_raw, 'gaussian', tau_m);
    

    feats(1) = skewness(env_integrated); 
    
    % =========================================================


    % =========================================================
    env_macro = smoothdata(env_raw, 'gaussian', round(fs * 0.05)); 
    

    env_ac = env_macro - mean(env_macro);
    psd_window = hamming(length(env_ac));
    [pxx, f] = pwelch(env_ac, psd_window, [], length(env_ac), fs);
    
   
    fit_mask = f >= 2 & f <= 18; 
    f_fit = f(fit_mask); p_fit = pxx(fit_mask);
    if length(f_fit) > 3
        b_coeff = robustfit(log10(f_fit), log10(p_fit)); 
        feats(2) = b_coeff(2);
    else
        feats(2) = 0;
    end
    

    burst_threshold = prctile(env_macro, 80); 
    min_dist = fs * 0.05; 
    
    [~, locs] = findpeaks(env_macro, 'MinPeakHeight', burst_threshold, 'MinPeakDistance', min_dist);
    
    fano_window = round(0.25 * fs);
    num_wins = floor(length(env_macro) / fano_window);
    spike_counts = zeros(num_wins, 1);
    
    for w = 1:num_wins
        win_start = (w-1)*fano_window + 1;
        win_end = w*fano_window;
        spike_counts(w) = sum(locs >= win_start & locs <= win_end);
    end
    
    if mean(spike_counts) > 0
        feats(3) = var(spike_counts) / mean(spike_counts); 
    else
        feats(3) = 0; 
    end
end