%Figure 2 B C new 1/08/2025
%% Load in SWR structures and create one universal structure
% clc; close all; clear; %
% !! Load in tracking files in command window !!

%% Initialize an empty array to hold the aggregated channel data
allSWRResults = [];
% Define the template fields based on your data structure's expected format
templateFields = {'voltage','Bandpass','SharpWavepass' ,'Indices','SWR_Ripple_Indices','SWR_SW_Indices','SWBP', 'RippleBP', 'SWRLFP', 'Ripplecenters', 'Category', 'MoveCategory', 'Samplingrate','Features'};
% 
% % Prompt user to select SWR results files (multiple selections enabled)
% [swrFiles, swrPath] = uigetfile({'*.mat', 'MAT-files (*.mat)'}, 'Select SWR Results Files', 'MultiSelect', 'on');
% 
% % Check if the user selected any file(s)
% if isequal(swrFiles, 0)
%     disp('User selected Cancel.');
% else
%     % Ensure swrFiles is a cell array even if only one file is selected
%     if ischar(swrFiles)
%         swrFiles = {swrFiles};
%     end
% 
% Assuming swrFiles and swrPath are defined from uigetfile
for i = 1:numel(swrFiles)
    loadedData = load(fullfile(swrPath, swrFiles{i}));
    if isfield(loadedData, 'SWR_results')
        for ch = 1:length(loadedData.SWR_results)
            % Align the structure fields with the template
            alignedChannelData = alignStructureFields(loadedData.SWR_results(ch), templateFields);
            
            % Append the aligned structure
            if isempty(allSWRResults)
                allSWRResults = alignedChannelData;
            else
                allSWRResults(end+1) = alignedChannelData;
            end
        end
    else
        warning(['SWR_results not found in ', swrFiles{i}]);
    end
end
% end


%% Assuming 'Features' field in allSWRResults
% Now, universalSWRResults contains all channels from all selected files
% Continue with the rest of your script, using allSWRResults instead of SWR_results
num_channels = length(allSWRResults);
Fs = allSWRResults(1).Samplingrate; % Adjust this if necessary

featureNames = {'SW_Power', 'SW_mean_freq', 'SW_Duration','BP_Power', 'BP_mean_freq', 'Ripple_Duration','MVL','time_diffs'};

%% Initialize vectors for aggregated feature data
% Using a struct where each field corresponds to a feature and will hold a concatenated vector of that feature across all channels
aggregatedFeatures = struct();

% Pre-initialize each feature field in the struct with an empty vector
for iFeature = 1:length(featureNames)
    featureName = featureNames{iFeature};
    aggregatedFeatures.(featureName) = [];
end

% Iterate through all entries (channels) in allSWRResults
for iEntry = 1:length(allSWRResults)
    % For each feature, check if it exists and is not empty, then concatenate
    for iFeature = 1:length(featureNames)
        featureName = featureNames{iFeature};
        
        if isfield(allSWRResults(iEntry).Features, featureName)
            % Extract the feature vector for the current channel
            currentFeatureVector = allSWRResults(iEntry).Features.(featureName);
            
            % Validate the feature vector to exclude any NaN values or empty entries
            validFeatureVector = currentFeatureVector(~isnan(currentFeatureVector));
            
            % Concatenate the valid feature vector with the aggregated one
            aggregatedFeatures.(featureName) = [aggregatedFeatures.(featureName); validFeatureVector];
        end
    end
end


%% Construct Universal Matrix
% Number of events - assuming all feature vectors are now of equal length
numEvents = length(aggregatedFeatures.(featureNames{1}));

% Initialize the universal feature matrix
universalFeatureMatrix = zeros(numEvents, length(featureNames));

% Populate the matrix with data from aggregatedFeatures
for iFeature = 1:length(featureNames)
    featureName = featureNames{iFeature};
    universalFeatureMatrix(:, iFeature) = aggregatedFeatures.(featureName);
end
% Ensure that SW mean frequency is positive since unwrapping may lead to
% negative values near zero
universalFeatureMatrix(:, 2) = abs(universalFeatureMatrix(:, 2)); % SW mean frequency needs to be the second value
universalFeatureMatrix(universalFeatureMatrix(:,6) < 50, :) = [];
%% Histograms and Distribution Fitting for Mean Frequency and Duration
figure;
tiles = 1;
numbins = 50;

% Specify indices for frequency and duration features
freqIndex = [2, 5];   % Frequency features for SW and Ripple
durIndex = [3, 6];     % Duration features for SW and Ripple

% Define custom x-axis labels
xLabelsTopRow = {'SW & Ripple mean frequency (Hz)', 'SW & Ripple duration (ms)'};

% Initialize arrays to store fitting parameters and statistics
fitParams = struct();
featureStats = struct();

% Set uniform x and y limits for plots
xLimitsFreq = [0, 200]; % Adjust this range based on your data
xLimitsDur = [0, 400];
yLimits_freq = [0, 0.2]; % Adjust this range based on your PDF values
yLimits_duration = [0, 0.02]; % Adjust this range based on your PDF values

% Plot Frequency (Combined SW and Ripple)
subplot(2, 1, tiles);
hold on;
for row = 1:2
    freqData = universalFeatureMatrix(:, freqIndex(row));
    
    % Calculate basic statistics
    meanFreq = mean(freqData, 'omitnan');
    medianFreq = median(freqData, 'omitnan');
    stdFreq = std(freqData, 'omitnan');
    
    % Fit stable distribution
    stableParams = fitdist(freqData, 'stable'); % Fit stable distribution
    x = linspace(min(freqData), max(freqData), 500);
    stable_pdf = pdf(stableParams, x);
    
    % Save statistics and fitting parameters
    fitParams.freq(row).Stable = stableParams.Params;
    featureStats.freq(row) = struct('mean', meanFreq, 'median', medianFreq, 'std', stdFreq);
    
    % Plot normalized histogram and fit
    if row == 1
        histogram(freqData, 'Normalization', 'pdf', 'FaceColor', [0 0 0.5], 'EdgeColor', 'black'); % Dark Blue for SW
        plot(x, stable_pdf, 'LineWidth', 2, 'Color', [0 0 0.5], 'DisplayName', 'SW Stable Fit'); % Dark Blue for SW
    else
        histogram(freqData, 'Normalization', 'pdf', 'FaceColor', [0.5 0 0.13], 'EdgeColor', 'black'); % Burgundy for Ripple
        plot(x, stable_pdf, 'LineWidth', 2, 'Color', [0.5 0 0.13], 'DisplayName', 'Ripple Stable Fit'); % Burgundy for Ripple
    end
end

% Format plot
xlabel(xLabelsTopRow{1}, 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Probability Density', 'FontSize', 12, 'FontWeight', 'bold');
legend({'SW mean frequency', 'SW Stable Fit', 'Ripple mean frequency', 'Ripple Stable Fit'}, ...
    'FontSize', 10, 'Location', 'Best');
xlim(xLimitsFreq);
ylim(yLimits_freq);
set(gca, 'FontSize', 12); % Set font size for axes
hold off;
tiles = tiles + 1;

% Plot Duration (Combined SW and Ripple)
subplot(2, 1, tiles);
hold on;
for row = 1:2
    durData = universalFeatureMatrix(:, durIndex(row));
    
    % Calculate basic statistics
    meanDur = mean(durData, 'omitnan');
    medianDur = median(durData, 'omitnan');
    stdDur = std(durData, 'omitnan');
    
    % Fit Gamma distribution
    if row == 2  % Ripple: Adjust by subtracting 50 ms before fitting
        adjustedDurData = durData - 50;
        gammaParams = fitdist(adjustedDurData, 'Gamma'); % Fit Gamma on adjusted data
        x = linspace(min(adjustedDurData) + 50, max(durData), 100);
        gamma_pdf = pdf(gammaParams, x - 50);
    else  % SW: Fit directly without adjustment
        gammaParams = fitdist(durData, 'Gamma'); % Fit Gamma distribution directly
        x = linspace(min(durData), max(durData), 100);
        gamma_pdf = pdf(gammaParams, x);
    end
    
    % Save statistics and fitting parameters
    fitParams.dur(row).Gamma = [gammaParams.a, gammaParams.b];
    featureStats.dur(row) = struct('mean', meanDur, 'median', medianDur, 'std', stdDur);
    
    % Plot normalized histogram and fit
    if row == 1
        histogram(durData, 'Normalization', 'pdf', 'FaceColor', [0 0 0.5], 'EdgeColor', 'black'); % Dark Blue for SW
        plot(x, gamma_pdf, 'LineWidth', 2, 'Color', [0 0 0.5], 'DisplayName', 'SW Gamma Fit'); % Dark Blue for SW
    else
        histogram(durData, 'Normalization', 'pdf', 'FaceColor', [0.5 0 0.13], 'EdgeColor', 'black'); % Burgundy for Ripple
        plot(x, gamma_pdf, 'LineWidth', 2, 'Color', [0.5 0 0.13], 'DisplayName', 'Ripple Gamma Fit'); % Burgundy for Ripple
    end
end

% Format plot
xlabel(xLabelsTopRow{2}, 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Probability Density', 'FontSize', 12, 'FontWeight', 'bold');
legend({'SW duration', 'SW gamma Fit', 'Ripple duration', 'Ripple gamma Fit'}, ...
    'FontSize', 10, 'Location', 'Best');
xlim(xLimitsDur);
ylim(yLimits_duration);
set(gca, 'FontSize', 12); % Set font size for axes
hold off;

% Set figure title
sgtitle('SWR component frequency and duration', 'FontSize', 14, 'FontWeight', 'bold');

% Display results in Command Window
disp('Fitting Parameters and Feature Statistics:');
for row = 1
    fprintf('SW Mean Frequency (Stable): α=%.2f, β=%.2f, γ=%.2f, δ=%.2f\n', fitParams.freq(row).Stable);
    fprintf('SW Duration (Gamma): k=%.2f, θ=%.2f\n', fitParams.dur(row).Gamma);
    fprintf('Statistics (SW Frequency) - Mean: %.2f, Median: %.2f, StdDev: %.2f\n', ...
        featureStats.freq(row).mean, featureStats.freq(row).median, featureStats.freq(row).std);
    fprintf('Statistics (SW Duration) - Mean: %.2f, Median: %.2f, StdDev: %.2f\n\n', ...
        featureStats.dur(row).mean, featureStats.dur(row).median, featureStats.dur(row).std);
end
for row = 2
    fprintf('Ripple Mean Frequency (Stable): α=%.2f, β=%.2f, γ=%.2f, δ=%.2f\n', fitParams.freq(row).Stable);
    fprintf('Ripple Duration (Gamma): k=%.2f, θ=%.2f\n', fitParams.dur(row).Gamma);
    fprintf('Statistics (Ripple Frequency) - Mean: %.2f, Median: %.2f, StdDev: %.2f\n', ...
        featureStats.freq(row).mean, featureStats.freq(row).median, featureStats.freq(row).std);
    fprintf('Statistics (Ripple Duration) - Mean: %.2f, Median: %.2f, StdDev: %.2f\n\n', ...
        featureStats.dur(row).mean, featureStats.dur(row).median, featureStats.dur(row).std);
end
%% Seperated durations plot
% -------- SW Duration --------
durData = universalFeatureMatrix(:, durIndex(1));
durData = durData(~isnan(durData) & durData > 0);

meanDur   = mean(durData, 'omitnan');
medianDur = median(durData, 'omitnan');
stdDur    = std(durData, 'omitnan');

gammaParams = fitdist(durData, 'Gamma');
x = linspace(min(durData), max(durData), 100);
gamma_pdf = pdf(gammaParams, x);

fitParams.dur(1).Gamma = [gammaParams.a, gammaParams.b];
featureStats.dur(1) = struct('mean', meanDur, 'median', medianDur, 'std', stdDur);

figure; hold on;
histogram(durData, 'Normalization', 'pdf', ...
    'FaceColor', [0 0 0.5], 'EdgeColor', 'black');
plot(x, gamma_pdf, 'LineWidth', 2, 'Color', [0 0 0.5]);
xlabel('SW Duration (ms)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Probability Density', 'FontSize', 12, 'FontWeight', 'bold');
title('Sharp Wave Duration', 'FontSize', 14, 'FontWeight', 'bold');
legend({'SW duration', 'SW gamma fit'}, 'FontSize', 10, 'Location', 'best');
xlim(xLimitsDur);
ylim(yLimits_duration);
set(gca, 'FontSize', 12);
hold off;

% -------- Ripple Duration --------
durData = universalFeatureMatrix(:, durIndex(2));
durData = durData(~isnan(durData) & durData > 50);

meanDur   = mean(durData, 'omitnan');
medianDur = median(durData, 'omitnan');
stdDur    = std(durData, 'omitnan');

adjustedDurData = durData - 50;
gammaParams = fitdist(adjustedDurData, 'Gamma');
x = linspace(min(durData), max(durData), 100);
gamma_pdf = pdf(gammaParams, x - 50);

fitParams.dur(2).Gamma = [gammaParams.a, gammaParams.b];
featureStats.dur(2) = struct('mean', meanDur, 'median', medianDur, 'std', stdDur);

figure; hold on;
histogram(durData, 'Normalization', 'pdf', ...
    'FaceColor', [0.5 0 0.13], 'EdgeColor', 'black');
plot(x, gamma_pdf, 'LineWidth', 2, 'Color', [0.5 0 0.13]);
xlabel('Ripple Duration (ms)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Probability Density', 'FontSize', 12, 'FontWeight', 'bold');
title('Ripple Duration', 'FontSize', 14, 'FontWeight', 'bold');
legend({'Ripple duration', 'Ripple gamma fit'}, 'FontSize', 10, 'Location', 'best');
xlim(xLimitsDur);
ylim(yLimits_duration);
set(gca, 'FontSize', 12);
hold off;
%% Scatter Plot of SW vs Ripple Durations with Pearson Correlation
% Compute Pearson correlation coefficient
swDurations = universalFeatureMatrix(:, 3);
rippleDurations = universalFeatureMatrix(:, 6);
[r, pValue] = corr(swDurations, rippleDurations); % Pearson correlation

% Determine axis limits for alignment
minLimit = min(min(swDurations), min(rippleDurations));
maxLimit = max(max(swDurations), max(rippleDurations));
axisLimits = [minLimit, maxLimit];

% Plot Scatter
figure;
hold on;

% Scatter plot
scatter(swDurations, rippleDurations, 3, 'filled', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');

% Annotate the plot
xlabel('SW Duration (ms)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Ripple Duration (ms)', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Scatter Plot: SW vs Ripple Durations (r = %.2f, p = %.2e)', r, pValue), ...
    'FontSize', 14, 'FontWeight', 'bold');
grid on;

% Set axis limits and make the plot square
xlim(axisLimits);
ylim(axisLimits);
axis square;

set(gca, 'FontSize', 12);

% Display correlation results
fprintf('Pearson Correlation Coefficient: r = %.2f\n', r);
fprintf('P-value: p = %.2e\n', pValue);

hold off;