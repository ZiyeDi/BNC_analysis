%% Burst analysis for a BNC hardware output signal
clear; clc; close all;

scriptDirectory = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDirectory);
addpath(scriptDirectory);

dataFile = fullfile(projectRoot, 'data', 'raw', ...
    'bnc_hardware_bursting.xlsx');
outputDirectory = fullfile(projectRoot, 'results', 'Hardware_Output');

config = struct();
config.DetectValleys = false;
config.FixedNormalizedThreshold = 0.5000;
config.EnableAdaptiveThreshold = false;
config.MaxISIWithinBurstSeconds = 0.04;
config.BurstingMeanSizeThreshold = 3.0;
config.DatasetLabel = 'BNC hardware output signal';

metrics = run_burst_analysis(dataFile, outputDirectory, config);
disp(metrics);
