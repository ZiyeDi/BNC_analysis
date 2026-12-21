%% Burst analysis for an in vivo CA1 extracellular recording
clear; clc; close all;

scriptDirectory = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDirectory);
addpath(scriptDirectory);

dataFile = fullfile(projectRoot, 'data', 'raw', ...
    'ca1_in_vivo_recording.csv');
outputDirectory = fullfile(projectRoot, 'results', 'Bio_Output');

config = struct();
config.DetectValleys = true;
config.FixedNormalizedThreshold = 0.5000;
config.MaxISIWithinBurstSeconds = 0.04;
config.BurstingMeanSizeThreshold = 3.0;
config.DatasetLabel = 'In vivo CA1 extracellular signal';

metrics = run_burst_analysis(dataFile, outputDirectory, config);
disp(metrics);
