%% Initialize
% clc; close all; clear;
% !! Load in tracking files in command window !!
global allSWRResults eventIdx totalEvents;

% Initialize an empty array to hold the aggregated channel data
% allSWRResults = [];
sessionChannelInfo = {};
templateFields = {'voltage', 'Bandpass', 'SharpWavepass', 'Indices', 'SWR_Ripple_Indices', 'SWR_SW_Indices', 'SWBP', 'RippleBP', 'SWRLFP', 'Ripplecenters', 'Category', 'MoveCategory', 'Samplingrate', 'Features', 'ChannelNum'};

% Prompt user to select SWR results files (multiple selections enabled)
% [swrFiles, swrPath] = uigetfile({'*.mat', 'MAT-files (*.mat)'}, 'Select SWR Results Files', 'MultiSelect', 'on');

% if isequal(swrFiles, 0)
%     disp('User selected Cancel.');
% else
%     if ischar(swrFiles)
%         swrFiles = {swrFiles};
%     end
    
for i = 1:numel(swrFiles)
    loadedData = load(fullfile(swrPath, swrFiles{i}));
    if isfield(loadedData, 'SWR_results')
        for ch = 1:length(loadedData.SWR_results)
            alignedChannelData = alignStructureFields(loadedData.SWR_results(ch), templateFields);
            channelCount = length(loadedData.SWR_results);
            sessionChannelCount(i) = channelCount;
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

%% Define Parameters
% Set spectrogram parameters
samplingRate = 1000;
timeWindow = [-200, 200]; % Time window in ms
timeWindowSamples = timeWindow * (samplingRate / 1000); 
signalLength = timeWindowSamples(2) - timeWindowSamples(1) + 1;
minFreq = samplingRate / signalLength;
maxFreq = 250; 

% Initialize matrices for SW and Ripple events
swMatrix = []; 
swFrequencies = [];
rippleMatrix = [];
rippleFrequencies = [];

%% Process SW-centered events
swCounter = 1;
for ch = 1:size(allSWRResults,2)
    numEvents = height(allSWRResults(ch).SWR_SW_Indices);
    
    for event = 1:numEvents
        % SW Event-specific indices
        swStartIdx = allSWRResults(ch).SWR_SW_Indices(event, 1);
        swEndIdx = allSWRResults(ch).SWR_SW_Indices(event, 2);
        sharpWaveSegment = allSWRResults(ch).SharpWavepass(swStartIdx:swEndIdx);
        
        % SW Peak
        [~, maxIdxInSegment] = max(sharpWaveSegment);
        swPeakIdx = swStartIdx + (maxIdxInSegment - 1); 
        eventStartIdx = swPeakIdx + timeWindowSamples(1);
        eventEndIdx = swPeakIdx + timeWindowSamples(2);
        
        if eventStartIdx < 1 || eventEndIdx > length(allSWRResults(ch).voltage)
            continue;
        end
        
        % Extract SW-centered signal
        eventSignal = allSWRResults(ch).voltage(eventStartIdx:eventEndIdx);
        
        % Spectrogram for SW
        windowLength = round(samplingRate * 0.1); % 100 ms window
        overlap = round(0.8 * windowLength); % 80% overlap
        [~, f, ~, ps] = spectrogram(double(eventSignal), hamming(windowLength), ...
                                    overlap, 1:250, samplingRate, 'yaxis');
        
        % Store coefficients
        swMatrix(swCounter, :, :) = ps;
        swFrequencies(swCounter, :) = f;
        
        swCounter = swCounter + 1;
    end
end

%% Process Ripple-centered events
rippleCounter = 1;
for ch = 1:size(allSWRResults,2)
    numEvents = height(allSWRResults(ch).SWR_SW_Indices);
    
    for event = 1:numEvents
        % Ripple Event-specific indices
        rippleStartIdx = allSWRResults(ch).SWR_SW_Indices(event, 1);
        rippleEndIdx = allSWRResults(ch).SWR_SW_Indices(event, 2);
        rippleSegment = allSWRResults(ch).Bandpass(rippleStartIdx:rippleEndIdx);
        
        % Ripple Peak
        [~, maxIdxInSegment] = max(rippleSegment);
        ripplePeakIdx = rippleStartIdx + (maxIdxInSegment - 1); 
        eventStartIdx = ripplePeakIdx + timeWindowSamples(1);
        eventEndIdx = ripplePeakIdx + timeWindowSamples(2);
        
        if eventStartIdx < 1 || eventEndIdx > length(allSWRResults(ch).voltage)
            continue;
        end
        
        % Extract Ripple-centered signal
        eventSignal = allSWRResults(ch).voltage(eventStartIdx:eventEndIdx);
        
        % Spectrogram for Ripple
        windowLength = round(samplingRate * 0.1); 
        overlap = round(0.8 * windowLength);
        [~, f, ~, ps] = spectrogram(double(eventSignal), hamming(windowLength), ...
                                    overlap, 1:250, samplingRate, 'yaxis');
        
        % Store coefficients
        rippleMatrix(rippleCounter, :, :) = ps;
        rippleFrequencies(rippleCounter, :) = f;
        
        rippleCounter = rippleCounter + 1;
    end
end

%% Plot SW-centered Spectrogram
avgSwSpectrogram = squeeze(mean(swMatrix, 1));
timeVector = linspace(timeWindow(1), timeWindow(2), length(avgSwSpectrogram(1,:)));
% Apply a mild Gaussian filter to smooth the spectrogram
sigma = 1; % Standard deviation for Gaussian kernel (adjust as needed for more or less smoothing)
smoothedAvgSwSpectrogram = imgaussfilt(10*log(avgSwSpectrogram), sigma);

figure('Position', [1000, 711.6666666666666, 508.3333333333333, 525.9999999999999]);
imagesc(timeVector, swFrequencies(1,:), smoothedAvgSwSpectrogram);
axis xy;

% Set font size for axis labels
xlabel('Time (ms)', 'FontSize', 18);
ylabel('Frequency (Hz)', 'FontSize', 18);

% Set font size for title
title({'SW Peak Centered', 'Average Spectrogram'}, 'FontSize', 18);

% Set font size for color bar label
c = colorbar;
c.Label.String = 'Power (dB)';
c.Label.FontSize = 18;

% Optionally, you can also adjust tick label font sizes
set(gca, 'FontSize', 18);
%% Plot Ripple-centered Spectrogram with Different Power Scaling Options
avgRippleSpectrogram = squeeze(mean(rippleMatrix, 1));
% Apply a mild Gaussian filter to smooth the spectrogram
sigma = 1; % Standard deviation for Gaussian kernel (adjust as needed for more or less smoothing)
smoothedAvgRippleSpectrogram = imgaussfilt(avgRippleSpectrogram, sigma);

% Define original and log-transformed frequency vectors
origFrequencies = rippleFrequencies(1,:); % Original linear frequency scale
logFrequencies = logspace(log10(min(origFrequencies)), log10(max(origFrequencies)), length(origFrequencies)); % New log frequency scale

% Interpolate the spectrogram data to match the log frequency scale
smoothedAvgRippleSpectrogramLog = interp1(origFrequencies, smoothedAvgRippleSpectrogram, logFrequencies, 'linear', 'extrap');

% Choose the power scaling method
scalingChoice = 'dB'; % Options: 'natural', 'log10', 'dB'

% Apply the selected scaling to the spectrogram data
switch scalingChoice
    case 'natural'
        chosenSpectrogram = log(smoothedAvgRippleSpectrogramLog); % Natural log
        colorbarLabel = 'Log Power (Natural Log)';
    case 'log10'
        chosenSpectrogram = log10(smoothedAvgRippleSpectrogramLog); % Base-10 log
        colorbarLabel = 'Log Power (Base-10)';
    case 'dB'
        chosenSpectrogram = 10 * log10(smoothedAvgRippleSpectrogramLog); % dB scaling
        colorbarLabel = 'Power (dB)';
    otherwise
        error('Invalid scaling choice. Options are ''natural'', ''log10'', or ''dB''.');
end

% Create the figure and subplots
figure('Position', [100, 100, 1200, 600]);
% May need to add bilinear interpolation to smoothen spectrogram
% Left subplot: Full frequency range
subplot(1, 2, 1);
imagesc(timeVector, log10(logFrequencies), chosenSpectrogram);
axis xy;
xlabel('Time (ms)', 'FontSize', 18);
ylabel('Frequency (Hz)', 'FontSize', 18);
title('Ripple Peak Centered - Full Frequency Range', 'FontSize', 18);
c = colorbar;
c.Label.String = colorbarLabel;
c.Label.FontSize = 18;
yticks = log10([1, 10, 30, 100, 250]);
yticklabels = {'1 Hz', '10 Hz', '30 Hz', '100 Hz', '250 Hz'};
set(gca, 'YTick', yticks, 'YTickLabel', yticklabels);
set(gca, 'FontSize', 18);
% figure;
% Top-right subplot: High-frequency range (100–250 Hz)
subplot(2, 2, 2);
imagesc(timeVector, log10(logFrequencies), chosenSpectrogram);
axis xy;
ylim([log10(100), log10(250)]);
xlabel('Time (ms)', 'FontSize', 14);
ylabel('Frequency (Hz)', 'FontSize', 14);
title('High-Frequency Range (100-250 Hz)', 'FontSize', 16);
c = colorbar;
c.Label.String = colorbarLabel;
c.Label.FontSize = 14;
yticks = log10([100, 150, 200, 250]);
yticklabels = {'100 Hz', '150 Hz', '200 Hz', '250 Hz'};
set(gca, 'YTick', yticks, 'YTickLabel', yticklabels);
set(gca, 'FontSize', 14);

% Bottom-right subplot: Low-frequency range (0–30 Hz)
subplot(2, 2, 4);
imagesc(timeVector, log10(logFrequencies), chosenSpectrogram);
axis xy;
ylim([log10(1), log10(30)]);
xlabel('Time (ms)', 'FontSize', 14);
ylabel('Frequency (Hz)', 'FontSize', 14);
title('Low-Frequency Range (0-30 Hz)', 'FontSize', 16);
c = colorbar;
c.Label.String = colorbarLabel;
c.Label.FontSize = 14;
yticks = log10([1, 5, 10, 20, 30]);
yticklabels = {'1 Hz', '5 Hz', '10 Hz', '20 Hz', '30 Hz'};
set(gca, 'YTick', yticks, 'YTickLabel', yticklabels);
set(gca, 'FontSize', 14);




%% SW Surface Plot
figure;
surf(timeVector, swFrequencies(1,:), avgSwSpectrogram, 'EdgeColor', 'none');
xlabel('Time (ms)', 'FontSize', 18);
ylabel('Frequency (Hz)', 'FontSize', 18);
zlabel('Power (dB)', 'FontSize', 18);
title('Surface Plot of SW-Centered Spectrogram', 'FontSize', 18);
colormap(hot);
colorbar;
view([-45 30]);
xlim([timeWindow(1), timeWindow(2)]);
ylim([1 250]);
zlim([0,150])
shading interp; % Smooths out the color transitions on the surface
grid on;

%% Ripple Surface Plot
figure;
surf(timeVector, rippleFrequencies(1,:), 10*log10(avgRippleSpectrogram), 'EdgeColor', 'none');
xlabel('Time (ms)', 'FontSize', 18);
ylabel('Frequency (Hz)', 'FontSize', 18);
zlabel('Power (dB)', 'FontSize', 18);
title('Surface Plot of Ripple-Centered Spectrogram', 'FontSize', 18);
colormap(hot);
colorbar;
view([-45 30]);
xlim([timeWindow(1), timeWindow(2)]);
ylim([1 250]);
shading interp; % Smooths out the color transitions on the surface
grid on;

%% Frequency vs Power with Average dB Values
% Average power across events (dimension 1) for each frequency and time point
meanPower = mean(rippleMatrix, 1); % Resulting size is 1 x 250 x 96
stdPower = std(rippleMatrix, 0, 1); % Standard deviation across events, size 1 x 250 x 96

% Squeeze to remove singleton dimensions
meanPower = squeeze(meanPower); % Size is now 250 x 96
stdPower = squeeze(stdPower); % Size is now 250 x 96

% Convert to dB
meanPower_dB = 10 * log10(meanPower);
stdPower_dB = 10 * log10(stdPower);

% Calculate 95% Confidence Interval (CI)
nEvents = size(rippleMatrix, 1); % Number of events
SEM = stdPower ./ sqrt(nEvents); % Standard Error of the Mean
CI95 = SEM * 1.96; % 95% CI for normal distribution

% Convert CI to dB
CI95_dB = 10 * log10(CI95 + meanPower) - meanPower_dB;

%% Compute and Display Average Power and STD in dB
frequencies = rippleFrequencies(1, :); % Frequency vector with size 250

% Full frequency range (1-250 Hz)
avgFullFreqPower_dB = mean(meanPower_dB, 'all');
stdFullFreqPower_dB = std(meanPower_dB, 0, 'all'); % STD for full range

% High-frequency range (100-250 Hz)
highFreqIdx = find(frequencies >= 100 & frequencies <= 250);
avgHighFreqPower_dB = mean(meanPower_dB(highFreqIdx, :), 'all');
stdHighFreqPower_dB = std(meanPower_dB(highFreqIdx, :), 0, 'all'); % STD for high-frequency range

% Low-frequency range (1-30 Hz)
lowFreqIdx = find(frequencies >= 1 & frequencies <= 30);
avgLowFreqPower_dB = mean(meanPower_dB(lowFreqIdx, :), 'all');
stdLowFreqPower_dB = std(meanPower_dB(lowFreqIdx, :), 0, 'all'); % STD for low-frequency range

% Display results in the command window
fprintf('Average Power in dB for Different Frequency Ranges:\n');
fprintf('Full Frequency Range (1-250 Hz): %.2f dB (STD: %.2f dB)\n', avgFullFreqPower_dB, stdFullFreqPower_dB);
fprintf('High Frequency Range (100-250 Hz): %.2f dB (STD: %.2f dB)\n', avgHighFreqPower_dB, stdHighFreqPower_dB);
fprintf('Low Frequency Range (1-30 Hz): %.2f dB (STD: %.2f dB)\n', avgLowFreqPower_dB, stdLowFreqPower_dB);

%% Plot Frequency vs Power with 95% Confidence Interval in Subplots

% Calculate the upper and lower bounds for the 95% CI
upperBound = mean(meanPower_dB, 2) + mean(CI95_dB, 2);
lowerBound = mean(meanPower_dB, 2) - mean(CI95_dB, 2);

% Define frequency ticks for log scale
yticks = log10([1, 10, 30, 100, 250]);
yticklabels = {'1 Hz', '10 Hz', '30 Hz', '100 Hz', '250 Hz'};

% Create the figure and subplots
figure('Position', [100, 100, 1200, 600]);

% Subplot 1: Full frequency range
subplot(1, 2, 1);
plot(log10(frequencies), mean(meanPower_dB, 2), '-k', 'LineWidth', 1.5);
hold on;
fill([log10(frequencies), fliplr(log10(frequencies))], [upperBound', fliplr(lowerBound')], 'k', ...
    'FaceAlpha', 0.2, 'EdgeColor', 'none');
xline(log10(10), '--k', 'LineWidth', 1);
xline(log10(100), '--k', 'LineWidth', 1);
xline(log10(250), '--k', 'LineWidth', 1);
fill([log10(1), log10(10), log10(10), log10(1)], [min(lowerBound), min(lowerBound), max(upperBound), max(upperBound)], 'y', ...
    'FaceAlpha', 0.1, 'EdgeColor', 'none');
fill([log10(100), log10(250), log10(250), log10(100)], [min(lowerBound), min(lowerBound), max(upperBound), max(upperBound)], 'b', ...
    'FaceAlpha', 0.1, 'EdgeColor', 'none');
xlabel('Frequency (Hz)', 'FontSize', 18);
ylabel('Power (dB)', 'FontSize', 18);
title('Full Frequency Range', 'FontSize', 24);
set(gca, 'XTick', yticks, 'XTickLabel', yticklabels, 'FontSize', 18);
ylim([min(lowerBound), max(upperBound)]); % Match y-limits with fill region
grid on;
hold off;

% Subplot 2: High-frequency range (100–250 Hz)
subplot(2, 2, 2);
plot(log10(frequencies), mean(meanPower_dB, 2), '-k', 'LineWidth', 1.5);
hold on;
fill([log10(frequencies), fliplr(log10(frequencies))], [upperBound', fliplr(lowerBound')], 'k', ...
    'FaceAlpha', 0.2, 'EdgeColor', 'none');
xline(log10(100), '--k', 'LineWidth', 1);
xline(log10(250), '--k', 'LineWidth', 1);
fill([log10(100), log10(250), log10(250), log10(100)], [min(lowerBound), min(lowerBound), max(upperBound), max(upperBound)], 'b', ...
    'FaceAlpha', 0.1, 'EdgeColor', 'none');
xlabel('Frequency (Hz)', 'FontSize', 18);
ylabel('Power (dB)', 'FontSize', 18);
title('High Frequency Range (100-250 Hz)', 'FontSize', 18);
set(gca, 'XTick', yticks, 'XTickLabel', yticklabels, 'XLim', [log10(100) log10(250)], 'FontSize', 18);
ylim([min(lowerBound), max(upperBound)]); % Set y-limits to -15 to 15
grid on;
hold off;

% Subplot 3: Low-frequency range (0–30 Hz)
subplot(2, 2, 4);
plot(log10(frequencies), mean(meanPower_dB, 2), '-k', 'LineWidth', 1.5);
hold on;
fill([log10(frequencies), fliplr(log10(frequencies))], [upperBound', fliplr(lowerBound')], 'k', ...
    'FaceAlpha', 0.2, 'EdgeColor', 'none');
xline(log10(10), '--k', 'LineWidth', 1);

% Light yellow shading from 1 Hz to 10 Hz (log scale)
fill([log10(1), log10(10), log10(10), log10(1)], [min(lowerBound), min(lowerBound), max(upperBound), max(upperBound)], 'y', ...
    'FaceAlpha', 0.1, 'EdgeColor', 'none');

xlabel('Frequency (Hz)', 'FontSize', 18);
ylabel('Power (dB)', 'FontSize', 18);
title('Low Frequency Range (1-30 Hz)', 'FontSize', 18);
set(gca, 'XTick', yticks, 'XTickLabel', yticklabels, 'XLim', [log10(1) log10(30)], 'FontSize', 18);
ylim([min(lowerBound), max(upperBound)]); % Match y-limits with fill region
grid on;
hold off;
