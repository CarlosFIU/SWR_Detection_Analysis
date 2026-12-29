% Unified SWR Analysis Script - Movement Heat Map & Feature Extraction
tic;
clc; close all; clear;

% Define the path to the processed SWR data structure
[swrFile, swrPath] = uigetfile({'*.mat','MAT-files (*.mat)'}, 'Select the SWR Results File');
if isequal(swrFile, 0)
    disp('User selected Cancel for SWR results.');
else
    SWRresultpath = fullfile(swrPath, swrFile);
    load(SWRresultpath); % Load the SWR results data structure
end
% Prompt user to select the tracking data file with a custom window title
[trackingFile, trackingPath] = uigetfile({'*.mat','MAT-files (*.mat)'}, 'Select the Tracking Data File');
if isequal(trackingFile, 0)
    disp('User selected Cancel for tracking data.');
else
    trackingdatapath = fullfile(trackingPath, trackingFile);
    disp(['User selected ', trackingdatapath]);
    load(trackingdatapath); % Load the tracking data
end
%% Event class cleaner
%% Which event classes to keep
goodClasses = [1]; %1-Classical,2-arbitray SW,3-ripple only, 4-none
%% Check the counts of events classified by user
% Assuming SWR_results is your structure with multiple channels
numChannels = length(SWR_results); % Number of channels in your structure
numGroups = 4; % Assuming there are 4 groups
sampleThreshold = 400; % Threshold for determining coincidences

% Initialize a vector to store the total count of each group across all channels
totalGroupCounts = zeros(1, numGroups);

% Iterate over each channel
for ch = 1:numChannels
    % Get the indices of events for the current channel
    eventIndices = SWR_results(ch).Indices; % Assuming this is a two-column matrix [start, end]

    % Determine non-coincident events
    nonCoincidentEvents = true(size(eventIndices, 1), 1); % Initialize all events as non-coincident
    for i = 1:size(eventIndices, 1)
        for j = 1:size(eventIndices, 1)
            if i ~= j && abs(eventIndices(i, 1) - eventIndices(j, 1)) < sampleThreshold
                nonCoincidentEvents(i) = false; % Mark event as coincident
                break;
            end
        end
    end

    % Filter classifications for non-coincident events
    classifications = SWR_results(ch).Classifications(nonCoincidentEvents);

    % Count occurrences of each group and sum them up
    for group = 1:numGroups
        totalGroupCounts(group) = totalGroupCounts(group) + sum(classifications == group);
    end
end

% Calculate the total number of events
totalEvents = sum(totalGroupCounts);

% Creating the bar chart for total counts
barHandle = bar(totalGroupCounts);
title(sprintf('Total Non-Coincident Classification Counts (n = %d)', totalEvents));
xlabel('Group');
ylabel('Count');
xticks(1:numGroups);
xticklabels({'Classical SWR', 'SWR (Arbitrary SW)', 'Ripple Only', 'None'});

% Annotating each bar with its count
for i = 1:numGroups
    count = totalGroupCounts(i);
    x = barHandle.XData(i);
    y = barHandle.YData(i);
    text(x, y, sprintf('%d', count), 'vert', 'bottom', 'horiz', 'center');
end

%% Plots class 1 and 2 events
% Assuming SWR_results is your structure with multiple channels
numChannels = length(SWR_results); % Number of channels in your structure

% Initialize a matrix to store the count of class 1 and class 2 for each channel
classCounts = zeros(numChannels, 2); % Two columns for class 1 and class 2

% Iterate over each channel
for ch = 1:numChannels
    % Assuming Classifications is a vector within each channel
    classifications = SWR_results(ch).Classifications;
    
    % Count occurrences of class 1 and class 2
    classCounts(ch, 1) = sum(classifications == 1); % Count for class 1
    classCounts(ch, 2) = sum(classifications == 2); % Count for class 2
end

% Creating the bar chart
figure
bar(classCounts, 'grouped');
title('SWR Event Counts per Channel');
xlabel('Channel');
ylabel('Count');
legend('Classical', 'Arbitrary SW');
xticks(1:numChannels);
%% Plots class 1, 2, 3, and 4 events
% Assuming SWR_results is your structure with multiple channels
numChannels = length(SWR_results); % Number of channels in your structure

% Initialize a matrix to store the count of classes 1, 2, 3, and 4 for each channel
classCounts = zeros(numChannels, 4); % Four columns for classes 1, 2, 3, and 4

% Iterate over each channel
for ch = 1:numChannels
    % Assuming Classifications is a vector within each channel
    classifications = SWR_results(ch).Classifications;
    
    % Count occurrences of class 1, 2, 3, and 4
    classCounts(ch, 1) = sum(classifications == 1); % Count for class 1
    classCounts(ch, 2) = sum(classifications == 2); % Count for class 2
    classCounts(ch, 3) = sum(classifications == 3); % Count for class 3
    classCounts(ch, 4) = sum(classifications == 4); % Count for class 4
end

% Creating the bar chart
figure
bar(classCounts, 'grouped');
title('SWR Event Counts per Channel');
xlabel('Channel');
ylabel('Count');
legend('Class 1', 'Class 2', 'Class 3', 'Class 4');
xticks(1:numChannels);

%% Iterate Over each channel
% Iterate over each channel in SWR_results
for ch = 1:length(SWR_results)
    % Get the classifications for the current channel
    classifications = SWR_results(ch).Classifications;

    % Find the indices of events that belong to the good classes
    goodIndices = ismember(classifications, goodClasses);

    % Update Classifications to keep only good classes
    SWR_results(ch).Classifications = classifications(goodIndices);

    % Update other variables in the structure
    % Assuming these are vectors or matrices with the same length as Classifications
    if isfield(SWR_results, 'Indices')
        SWR_results(ch).Indices = SWR_results(ch).Indices(goodIndices,:);
    end
    if isfield(SWR_results, 'SWRLFP')
        SWR_results(ch).SWRLFP = SWR_results(ch).SWRLFP(goodIndices);
    end
    if isfield(SWR_results, 'RippleBP')
        SWR_results(ch).RippleBP = SWR_results(ch).RippleBP(goodIndices);
    end
    if isfield(SWR_results, 'SWBP')
        SWR_results(ch).SWBP = SWR_results(ch).SWBP(goodIndices);
    end
    if isfield(SWR_results, 'Ripplecenters')
        SWR_results(ch).Ripplecenters = SWR_results(ch).Ripplecenters(goodIndices);
    end
    if isfield(SWR_results, 'SWR_SW_Indices')
    SWR_results(ch).SWR_SW_Indices = SWR_results(ch).SWR_SW_Indices(goodIndices,:);
    end
    if isfield(SWR_results, 'SWR_Ripple_Indices')
    SWR_results(ch).SWR_Ripple_Indices = SWR_results(ch).SWR_Ripple_Indices(goodIndices,:);
    end
end

% SWR_results is now updated to include only events from the good classes
%% Include overlapping ripples
% Create a new structure for storing results
filtered_results = struct();

% Loop through the SWR_results
for i = 1:length(SWR_results)
    currentIndices = SWR_results(i).Indices;
    
    % Skip if currentIndices is empty
    if isempty(currentIndices)
        continue;
    end
    
    % Initialize structures to store overlapping information
    overlapInfo = repmat(struct('Indices', [], 'Channels', []), size(currentIndices, 1), 1);
    
    % Compare with other SWR_results
    for k = 1:length(SWR_results)
        if k == i % Skip comparison with the same channel
            continue;
        end

   otherIndices = SWR_results(k).Indices;
    
    % Skip if otherIndices is empty
    if isempty(otherIndices)
        continue;
    end

    for j = 1:size(currentIndices, 1)
        for m = 1:size(otherIndices, 1)
            % Check if start or end indices of events are within -50 ms to +50 ms range
            isStartInRange = abs(currentIndices(j, 1) - otherIndices(m, 1)) <= 50 || abs(currentIndices(j, 1) - otherIndices(m, 2)) <= 50;
            isEndInRange = abs(currentIndices(j, 2) - otherIndices(m, 1)) <= 50 || abs(currentIndices(j, 2) - otherIndices(m, 2)) <= 50;

            % Check if any part of the event falls within the range of the other event
            isWithinEvent = (currentIndices(j, 1) >= otherIndices(m, 1) && currentIndices(j, 1) <= otherIndices(m, 2)) || (currentIndices(j, 2) >= otherIndices(m, 1) && currentIndices(j, 2) <= otherIndices(m, 2));

            if isStartInRange || isEndInRange || isWithinEvent
                flag(j) = false;
                break; % Break if any overlap is found
            end
           end
    end
    end

    % Update the structure with overlapping info
    filtered_results(i).OverlapInfo = overlapInfo;
    SWR_results(i).OverlapInfo = overlapInfo;
end
%% First feature extraction

num_channels = length(SWR_results);
Fs = SWR_results(1).Samplingrate; % Sampling frequency in Hz

% Main loop to iterate over channels and vectors
for ch = 1:num_channels
    num_vectors = length(SWR_results(ch).SWBP);
    
    % Initialize arrays to store features for the current channel
    SWR_results(ch).Features.SW_Power = zeros(num_vectors, 1);
    SWR_results(ch).Features.SW_mean_freq = zeros(num_vectors, 1);
    SWR_results(ch).Features.BP_Power = zeros(num_vectors, 1);
    SWR_results(ch).Features.BP_mean_freq = zeros(num_vectors, 1);
    SWR_results(ch).Features.Ripple_Duration = zeros(num_vectors, 1);
    SWR_results(ch).Features.SW_Duration = zeros(num_vectors, 1);
    SWR_results(ch).Features.MVL = zeros(num_vectors, 1);
    SWR_results(ch).Features.time_diffs = zeros(num_vectors, 1);

    for vec = 1:num_vectors
        % Extract data for current vector
        data_BP = SWR_results(ch).RippleBP{1, vec};
        data_SW = SWR_results(ch).SWBP{1, vec};

        % Compute the analytic signal using Hilbert transform
        analytic_signal_BP = hilbert(data_BP);
        analytic_signal_SW = hilbert(data_SW);

        % Calculate power and mean frequency
        SWR_results(ch).Features.SW_Power(vec) = mean(abs(analytic_signal_SW).^2);
        SWR_results(ch).Features.BP_Power(vec) = mean(abs(analytic_signal_BP).^2);
        
        phase_BP = unwrap(angle(analytic_signal_BP));
        phase_SW = unwrap(angle(analytic_signal_SW));
        inst_freq_BP = abs(Fs/(2*pi)*diff(phase_BP));
        inst_freq_SW = abs(Fs/(2*pi)*diff(phase_SW));
        
        SWR_results(ch).Features.SW_mean_freq(vec) = mean(inst_freq_SW);
        SWR_results(ch).Features.BP_mean_freq(vec) = mean(inst_freq_BP);

        % Calculate and store duration-related features
        SWIndices = SWR_results(ch).SWR_SW_Indices(vec,:);
        RippleIndices = SWR_results(ch).SWR_Ripple_Indices(vec,:);
        SWR_results(ch).Features.SW_Duration(vec) = ((SWIndices(2) - SWIndices(1)) / Fs) * 1000;
        SWR_results(ch).Features.Ripple_Duration(vec) = ((RippleIndices(2) - RippleIndices(1)) / Fs) * 1000;

        % Assuming calculate_MI is defined for PAC calculation
        event_SW = SWR_results(ch).SWBP{1, vec};
        event_BP = SWR_results(ch).RippleBP{1, vec};
        Indices = SWR_results(ch).Indices(vec,:);
        analytic_sw = hilbert(SWR_results(ch).SharpWavepass(Indices(1):Indices(2)));
        analytic_bp = abs(hilbert(SWR_results(ch).Bandpass(Indices(1):Indices(2)))).^2;
        phases = angle(analytic_sw);
        amplitudes = abs(analytic_bp);
        
        [MVangle, MVL_current] = calculate_MI(phases, amplitudes); % Assuming calculate_MI is defined
        SWR_results(ch).Features.MVL(vec) = MVL_current;

        % Calculate time difference between peak amplitudes of BP and SW
        SW_indices = linspace(SWR_results(ch).SWR_SW_Indices(vec,1), SWR_results(ch).SWR_SW_Indices(vec,2), (Indices(2)-Indices(1)+1));
        R_Indices = linspace(SWR_results(ch).SWR_Ripple_Indices(vec,1), SWR_results(ch).SWR_Ripple_Indices(vec,2), (Indices(2)-Indices(1)+1));
        analytic_sw = hilbert(event_SW);
        analytic_bp = abs(hilbert(event_BP)).^2;

        [~, max_amp_idx_sw] = max(abs(analytic_sw));
        [~, max_amp_idx_bp] = max(analytic_bp);
        SWR_results(ch).Features.time_diffs(vec) = ((R_Indices(max_amp_idx_bp) - SW_indices(max_amp_idx_sw)) / Fs) * 1000; % Time difference in milliseconds
    end
end

%% inititate Move vs rest
heatm=Head_Orientation_No_floors(TrackingData);
time = SWR_results(1).time/1000; %converting ms to s

%% Extract the movement epochs

[mov rest start_end_mov  peaks_mov start_end_rest  peaks_rest locs amp_mov ] = movrestepoch(TrackingData);
start_end_mov = start_end_mov';
start_end_rest = start_end_rest';

%% Align SWR EEG time with Behavior tracking time
%Align the timing of sharpwave riples 
TrackingTime = TrackingData.neural_time;

%% Attribute epoch with ripple

% Assuming start_end_mov and start_end_rest are indices
mov_times = [TrackingData.neural_time(start_end_mov(:, 1)), TrackingData.neural_time(start_end_mov(:, 2))];
rest_times = [TrackingData.neural_time(start_end_rest(:, 1)), TrackingData.neural_time(start_end_rest(:, 2))];
% Convert indices to seconds outside the loop for efficiency
allrippleindices = [];
for ii = 1:length(SWR_results)
    currentRippleIndices = SWR_results(ii).Indices;
    allrippleindices = [allrippleindices; currentRippleIndices];
end
allrippleindicesseconds = allrippleindices / 1000; % Convert from ms to seconds assuming a 1000 Hz sampling rate

% Correct the initialization based on the actual number of SWR events
total_SWREvents = size(allrippleindicesseconds, 1);
SWR_category = strings(total_SWREvents, 1);
SWR_category = repmat("Unknown", total_SWREvents, 1);
matchingIndices = NaN(total_SWREvents, 2); % Initialize with NaN
tracking_start = min(TrackingData.neural_time);
tracking_end = max(TrackingData.neural_time);

% Correct loop iteration to use total_SWREvents
for i = 1:total_SWREvents
    ripple_start = allrippleindicesseconds(i, 1);
    ripple_end = allrippleindicesseconds(i, 2);

    % Skip the ripple if it starts before the tracking period begins or ends after the tracking period ends
    if ripple_start < tracking_start || ripple_end > tracking_end
        continue; % This ripple is outside the tracking period
    end

    % Initialize overlap durations
    overlap_mov = 0;
    overlap_rest = 0;

    % Check overlap with movement and rest times
    for j = 1:size(mov_times, 1)
        if ~(ripple_end < mov_times(j, 1) || ripple_start > mov_times(j, 2))
            start_overlap = max(ripple_start, mov_times(j, 1));
            end_overlap = min(ripple_end, mov_times(j, 2));
            overlap_mov = overlap_mov + (end_overlap - start_overlap);
        end
    end

    for j = 1:size(rest_times, 1)
        if ~(ripple_end < rest_times(j, 1) || ripple_start > rest_times(j, 2))
            start_overlap = max(ripple_start, rest_times(j, 1));
            end_overlap = min(ripple_end, rest_times(j, 2));
            overlap_rest = overlap_rest + (end_overlap - start_overlap);
        end
    end

    % Determine the predominant category for mixed events
    if overlap_mov > 0 || overlap_rest > 0
        if overlap_mov > overlap_rest
            SWR_category(i) = "Movement";
        elseif overlap_rest > overlap_mov
            SWR_category(i) = "Rest";
        else
            SWR_category(i) = "Mixed";
        end
    else
        SWR_category(i) = "Unknown";
    end

    % Update matchingIndices with valid tracking indices if within tracking period
    start_idx = find(TrackingData.neural_time <= ripple_start, 1, 'last');
    end_idx = find(TrackingData.neural_time >= ripple_end, 1, 'first');
    if ~isempty(start_idx) && ~isempty(end_idx)
        matchingIndices(i, :) = [start_idx, end_idx];
    end
end

disp(SWR_category);

%% Bar graph for counts
% Count occurrences of each category
count_move = sum(strcmp(SWR_category, 'Movement'));
count_rest = sum(strcmp(SWR_category, 'Rest'));
count_mixed = sum(strcmp(SWR_category, 'Mixed'));
count_unknown = sum(strcmp(SWR_category, 'Unknown'));

% Create a bar graph
figure
categories = {'Movement', 'Rest', 'Mixed', 'Unknown'};
counts = [count_move, count_rest, count_mixed, count_unknown];
bar(counts);
title('SWR Categorization');
xlabel('Category');
ylabel('Count');
set(gca, 'XTickLabel', categories);

%% Computing each rate at each state
figure
% Calculate total duration for movement and rest epochs
total_time_move = sum(mov_times(:, 2) - mov_times(:, 1));
total_time_rest = sum(rest_times(:, 2) - rest_times(:, 1));

% Calculate the rates
rate_move = count_move / total_time_move;
rate_rest = count_rest / total_time_rest;

% Note: Rates for mixed and unknown might require additional handling
% For simplicity, we'll set them to NaN for now (since we don't have a defined duration for them).
rate_mixed = NaN;
rate_unknown = NaN;
% Create a bar graph for rates
categories_with_durations = {sprintf('Movement (%.2f s)', total_time_move), ...
                             sprintf('Rest (%.2f s)', total_time_rest)};
rates = [rate_move, rate_rest];
bar(rates);
title('SWR Rates for Each State');
xlabel('State');
ylabel('Rate (SWRs/second)');
set(gca, 'XTickLabel', categories_with_durations);

%% Plotting State for visualization along with location
% Extract tracking data
X = TrackingData.XPosition;
Y = TrackingData.YPosition;
Z = TrackingData.ZPosition;

% Initialize a new figure
figure;
gym();
% Plot the points for rest state using green dots
for i = 1:size(start_end_rest, 1)
    scatter3(X(start_end_rest(i, 1):start_end_rest(i, 2)), Y(start_end_rest(i, 1):start_end_rest(i, 2)), Z(start_end_rest(i, 1):start_end_rest(i, 2)), 15, 'g', 'filled');
    hold on;
end

% Plot the trajectory for movement state using blue lines
for i = 1:size(start_end_mov, 1)
    plot3(X(start_end_mov(i, 1):start_end_mov(i, 2)), Y(start_end_mov(i, 1):start_end_mov(i, 2)), Z(start_end_mov(i, 1):start_end_mov(i, 2)), 'b-');
    hold on;
end
% Create dummy plots for the legend
h1 = scatter3(NaN, NaN, NaN, 15, 'g', 'filled'); % Dummy scatter for rest
h2 = plot3(NaN, NaN, NaN, 'b-'); % Dummy plot for movement

xlabel('X Position');
ylabel('Y Position');
zlabel('Z Position');
title('Animal Movement & Rest Locations');
legend([h1, h2], {'Rest', 'Movement'});

%% Plotting rest SWR vs Moving SWR
% Extract tracking data
X = TrackingData.XPosition;
Y = TrackingData.YPosition;
Z = TrackingData.ZPosition;
% Initialize a new figure
figure;
gym();
% Loop through each SWR event
for i = 1:size(matchingIndices, 1)
    swr_start_idx = matchingIndices(i, 1);%seonds;
    swr_end_idx = matchingIndices(i, 2); %seconds;
    if isnan(swr_start_idx) || isnan(swr_end_idx)
        continue; % Skip this iteration and go to the next one
    end

    % Determine the SWR category based on SWR_category array
    if strcmp(SWR_category(i), 'Rest')
        % SWR during rest
        scatter3(X(swr_start_idx:swr_end_idx), Y(swr_start_idx:swr_end_idx), Z(swr_start_idx:swr_end_idx), 15, 'r','filled');
    elseif strcmp(SWR_category(i), 'Movement')
        % SWR during movement
        scatter3(X(swr_start_idx:swr_end_idx), Y(swr_start_idx:swr_end_idx), Z(swr_start_idx:swr_end_idx), 15, 'b', 'filled');
    end
    hold on;
end
xlabel('X Position');
ylabel('Y Position');
zlabel('Z Position');
title('SWR Locations during Rest & Movement');
% Create dummy plots for the legend
h1 = scatter3(NaN, NaN, NaN, 15, 'r', 'filled'); % Dummy scatter for rest
h2 = scatter3(NaN, NaN, NaN, 15, 'b', 'filled'); % Dummy scatter for movement
legend([h1, h2], {'SWR during Rest', 'SWR during Movement'});


%% RR calculation over time
% Define the time window for SWR rate calculation
window_start = 5; % Start of the window (in s)
window_end = 5; % End of the window (s)
% Calculate the SWR rate for each point in projectedHeatm within the time window
swr_rate_projected_loc = zeros(size(TrackingTime, 1), 1);

for i = 1:size(swr_rate_projected_loc, 1)
    current_time = TrackingTime(i);

    matching_start = current_time - window_start;
    matching_end = current_time + window_end;  % Assuming you want a positive window end value

    % Ensure only valid indices are considered
    valid_indices = find(~isnan(matchingIndices(:, 1)) & ~isnan(matchingIndices(:, 2)));

    % Then find which of these valid indices fall within the specified window
    window_valid_indices = valid_indices(TrackingTime(matchingIndices(valid_indices, 1)) >= matching_start & TrackingTime(matchingIndices(valid_indices, 2)) <= matching_end);

    if ~isempty(window_valid_indices)
        total_swr_duration = sum(TrackingTime(matchingIndices(window_valid_indices, 2)) - TrackingTime(matchingIndices(window_valid_indices, 1)));

        swr_rate_projected_loc(i) = length(window_valid_indices) / max(1, (window_end - window_start));  % Avoid division by zero
    else
        swr_rate_projected_loc(i) = 0;
    end
end

%% Plotting
figure;
gym()
scatter3(TrackingData.XPosition, TrackingData.YPosition, TrackingData.ZPosition, 2, swr_rate_projected_loc, 'filled');
cb = colorbar;
cb.Title.String = sprintf('Ripple Rate (Window:10s)');
xlabel('X Position');
ylabel('Y Position');
zlabel('Z Position');
title('Location colored by Ripple Rate');
caxis([min(swr_rate_projected_loc) max(swr_rate_projected_loc)]);
%% Histogram
% Number of bins
num_bins = 20; % You can change this value as needed
% Creating the histogram
figure;
% Setting the color of the histogram bars
h = histogram(swr_rate_projected_loc, num_bins);
h.FaceColor = "#0072BD"	
title('Histograme of SWR rate for each eye gaze')
ylabel('counts')
xlabel('SWR rate event/second (1s window)')
%% Appending Category back into SWR_result structure
% Initialize the index for SWR_category
category_idx = 1;

% Loop through each set of results in SWR_results
for xx = 1:numel(SWR_results)
    current_results = SWR_results(xx);
    num_events = length(current_results.Features.SW_Power); % Assuming all features have the same length

    % Loop through each event in the current set of results
    for i = 1:num_events
        if category_idx > length(SWR_category)
            break; % Exit if there are no more categories to process
        end

        % Append the SWR category to the SWR_results structure
        SWR_results(xx).MoveCategory(i) = SWR_category(category_idx);

        % Increment the SWR_category index
        category_idx = category_idx + 1;
    end
end

%% Boxplot feature comparisons
% Initialize arrays to store aggregated features for Movement and Rest
mov_SW_Power = []; rest_SW_Power = [];
mov_SW_Mean_Freq = []; rest_SW_Mean_Freq = [];
mov_BP_Power = []; rest_BP_Power = [];
mov_BP_Mean_Freq = []; rest_BP_Mean_Freq = [];
mov_Ripple_Duration = []; rest_Ripple_Duration = [];
mov_SW_Duration = []; rest_SW_Duration = [];
mov_MVL = []; rest_MVL = [];
mov_Time_Diffs = []; rest_Time_Diffs = [];
% Initialize a counter for the SWR_category index
category_idx = 1;
% Loop through each set of results in SWR_results
for xx = 1:numel(SWR_results)
    current_results = SWR_results(xx);
    num_events = length(current_results.Features.SW_Power); % Assuming all features have the same length

    for i = 1:num_events
        if category_idx > length(SWR_category)
            break; % Exit if there are no more categories to process
        end
        current_category = current_results.MoveCategory(i);
        current_features = current_results.Features;
        
        % Aggregate features based on category
        switch current_category
            case 'Movement'
                % Append features to Movement arrays
                mov_SW_Power = [mov_SW_Power, current_features.SW_Power(i)];
                mov_SW_Mean_Freq = [mov_SW_Mean_Freq, current_features.SW_mean_freq(i)];
                mov_BP_Power = [mov_BP_Power, current_features.BP_Power(i)];
                mov_BP_Mean_Freq = [mov_BP_Mean_Freq, current_features.BP_mean_freq(i)];
                mov_Ripple_Duration = [mov_Ripple_Duration, current_features.Ripple_Duration(i)];
                mov_SW_Duration = [mov_SW_Duration, current_features.SW_Duration(i)];
                mov_MVL = [mov_MVL, current_features.MVL(i)];
                mov_Time_Diffs = [mov_Time_Diffs, current_features.time_diffs(i)];
            case 'Rest'
                % Append features to Rest arrays
                rest_SW_Power = [rest_SW_Power, current_features.SW_Power(i)];
                rest_SW_Mean_Freq = [rest_SW_Mean_Freq, current_features.SW_mean_freq(i)];
                rest_BP_Power = [rest_BP_Power, current_features.BP_Power(i)];
                rest_BP_Mean_Freq = [rest_BP_Mean_Freq, current_features.BP_mean_freq(i)];
                rest_Ripple_Duration = [rest_Ripple_Duration, current_features.Ripple_Duration(i)];
                rest_SW_Duration = [rest_SW_Duration, current_features.SW_Duration(i)];
                rest_MVL = [rest_MVL, current_features.MVL(i)];
                rest_Time_Diffs = [rest_Time_Diffs, current_features.time_diffs(i)];
        end
        % Increment the SWR_category index
        category_idx = category_idx + 1;
    end
end

% Create boxplots for each feature
figure;

% Boxplot for SW Power
subplot(2, 4, 1);
data_SW_Power = [mov_SW_Power, rest_SW_Power];
groups_SW_Power = [repmat({'Movement'}, size(mov_SW_Power)), repmat({'Rest'}, size(rest_SW_Power))];
boxplot(data_SW_Power, groups_SW_Power);
title('SW Power');

% Repeat the boxplot creation for other features
% SW Mean Frequency
subplot(2, 4, 2);
data_SW_Mean_Freq = [mov_SW_Mean_Freq, rest_SW_Mean_Freq];
groups_SW_Mean_Freq = [repmat({'Movement'}, size(mov_SW_Mean_Freq)), repmat({'Rest'}, size(rest_SW_Mean_Freq))];
boxplot(data_SW_Mean_Freq, groups_SW_Mean_Freq);
title('SW Mean Frequency');

% BP Power
subplot(2, 4, 3);
data_BP_Power = [mov_BP_Power, rest_BP_Power];
groups_BP_Power = [repmat({'Movement'}, size(mov_BP_Power)), repmat({'Rest'}, size(rest_BP_Power))];
boxplot(data_BP_Power, groups_BP_Power);
title('BP Power');

% BP Mean Frequency
subplot(2, 4, 4);
data_BP_Mean_Freq = [mov_BP_Mean_Freq, rest_BP_Mean_Freq];
groups_BP_Mean_Freq = [repmat({'Movement'}, size(mov_BP_Mean_Freq)), repmat({'Rest'}, size(rest_BP_Mean_Freq))];
boxplot(data_BP_Mean_Freq, groups_BP_Mean_Freq);
title('BP Mean Frequency');

% Ripple Duration
subplot(2, 4, 5);
data_Ripple_Duration = [mov_Ripple_Duration, rest_Ripple_Duration];
groups_Ripple_Duration = [repmat({'Movement'}, size(mov_Ripple_Duration)), repmat({'Rest'}, size(rest_Ripple_Duration))];
boxplot(data_Ripple_Duration, groups_Ripple_Duration);
title('Ripple Duration');

% SW Duration
subplot(2, 4, 6);
data_SW_Duration = [mov_SW_Duration, rest_SW_Duration];
groups_SW_Duration = [repmat({'Movement'}, size(mov_SW_Duration)), repmat({'Rest'}, size(rest_SW_Duration))];
boxplot(data_SW_Duration, groups_SW_Duration);
title('SW Duration');

% MVL
subplot(2, 4, 7);
data_MVL = [mov_MVL, rest_MVL];
groups_MVL = [repmat({'Movement'}, size(mov_MVL)), repmat({'Rest'}, size(rest_MVL))];
boxplot(data_MVL, groups_MVL);
title('MVL');

% Time Differences
subplot(2, 4, 8);
data_Time_Diffs = [mov_Time_Diffs, rest_Time_Diffs];
groups_Time_Diffs = [repmat({'Movement'}, size(mov_Time_Diffs)), repmat({'Rest'}, size(rest_Time_Diffs))];
boxplot(data_Time_Diffs, groups_Time_Diffs);
title('Time Differences');

% Adjust the layout for better visibility
set(gcf, 'Position', [100, 100, 1200, 600]); % Resize figure


%% Finding the fixation and saccades
time = SWR_results(1).time/1000; %converting ms to s
heatm=Head_Orientation_No_floors(TrackingData);
[fix, start_end_sac, peaks_sac, start_end_fix, peaks_fix, locss, amplitudesac] = fixsacepoch(TrackingData);
start_end_sac = start_end_sac;
start_end_fix = start_end_fix;

%% Attribute epoch with ripple
% Assuming start_end_mov and start_end_rest are indices
sac_times = [TrackingData.neural_time(start_end_sac(:, 1)), TrackingData.neural_time(start_end_sac(:, 2))];
fix_times = [TrackingData.neural_time(start_end_fix(:, 1)), TrackingData.neural_time(start_end_fix(:, 2))];
% Calculate the total number of SWR events across all results
total_SWREvents = sum(arrayfun(@(x) size(x.Indices, 1), SWR_results));

% Initialize SWR_category to "Unknown" for every detected SWR event
SWR_category = repmat("Unknown", total_SWREvents, 1);
matchingIndices = NaN(total_SWREvents, 2); % Initialize with NaN

% Assuming TrackingData.neural_time represents the period during which behavior is tracked
% Find the start and end of the behavior tracking period
tracking_start = min(TrackingData.neural_time);
tracking_end = max(TrackingData.neural_time);
allrippleindices =[]
for ii = 1:length(SWR_results)
    currentrippleindices = SWR_results(ii).Indices  
    allrippleindices = [allrippleindices;currentrippleindices];
end
allrippleindicesseconds = allrippleindices/1000
% Loop through each SWR
for i = 1:total_SWREvents
    ripple_start = allrippleindicesseconds(i, 1);
    ripple_end = allrippleindicesseconds(i, 2);
    
    % Skip the ripple if it starts before the tracking period begins or ends after the tracking period ends
    if ripple_start < tracking_start || ripple_end > tracking_end
        continue; % Skip this iteration and move to the next ripple
    end

    % Check if the ripple is within the tracking period
    if ripple_start >= tracking_start && ripple_end <= tracking_end
        % Initialize variables for tracking overlaps
        overlap_sac = 0;
        overlap_fix = 0;

        % Find indices in TrackingData.neural_time that match ripple times
        start_idx = find(TrackingData.neural_time <= ripple_start, 1, 'last');
        end_idx = find(TrackingData.neural_time >= ripple_end, 1, 'first');

        % Update matchingIndices if valid indices are found
        if ~isempty(start_idx) && ~isempty(end_idx)
            matchingIndices(i, :) = [start_idx, end_idx];
        end
    % Check overlap with saccade times
    for j = 1:size(sac_times, 1)
        if ripple_end < sac_times(j, 1) || ripple_start > sac_times(j, 2)
            continue; % No overlap
        else
            % Calculate overlap duration
            start_overlap = max(ripple_start, sac_times(j, 1));
            end_overlap = min(ripple_end, sac_times(j, 2));
            overlap_sac = overlap_sac + (end_overlap - start_overlap);
        end
    end

    % Check overlap with fixation times
    for j = 1:size(fix_times, 1)
        if ripple_end < fix_times(j, 1) || ripple_start > fix_times(j, 2)
            continue; % No overlap
        else
            % Calculate overlap duration
            start_overlap = max(ripple_start, fix_times(j, 1));
            end_overlap = min(ripple_end, fix_times(j, 2));
            overlap_fix = overlap_fix + (end_overlap - start_overlap);
        end
    end
    
    % Categorize based on the predominant overlap
    if overlap_sac > 0 || overlap_fix > 0 % If there's any overlap
        if overlap_sac > overlap_fix
            SWR_category(i) = "Saccade";
        elseif overlap_fix > overlap_sac
            SWR_category(i) = "Fixation";
        else % Equal or no clear majority - could handle as a special case if needed
            SWR_category(i) = "Mixed"; % Or another strategy for tie-break
        end
    else
        SWR_category(i) = "Unknown";
    end
    end
end


disp(SWR_category);
%% Bar graph for counts
% Count occurrences of each category
count_sac = sum(strcmp(SWR_category, 'Saccade'));
count_fix = sum(strcmp(SWR_category, 'Fixation'));
count_mixed = sum(strcmp(SWR_category, 'Mixed'));
count_unknown = sum(strcmp(SWR_category, 'Unknown'));

% Create a bar graph
figure;
categories = {'Saccade', 'Fixation', 'Mixed', 'Unknown'};
counts = [count_sac, count_fix, count_mixed, count_unknown];
bar(counts);
title('SWR Categorization');
xlabel('Category');
ylabel('Count');
set(gca, 'XTickLabel', categories);

%% Computing each rate at each state
figure;
% Calculate total duration for movement and rest epochs
total_time_sac = sum(sac_times(:, 2) - sac_times(:, 1));
total_time_fix = sum(fix_times(:, 2) - fix_times(:, 1));

% Calculate the rates
rate_sac = count_sac / total_time_sac;
rate_fix = count_fix / total_time_fix;

% Note: Rates for mixed and unknown might require additional handling
% For simplicity, we'll set them to NaN for now (since we don't have a defined duration for them).
rate_mixed = NaN;
rate_unknown = NaN;

% Construct new xtick labels
categories_with_durations = {sprintf('Saccade (%.2f s)', total_time_sac), ...
                             sprintf('Fixation (%.2f s)', total_time_fix)};

% Create the bar graph
rates = [rate_sac,rate_fix];
bar(rates);
title('SWR Rates for Each State');
xlabel('State');
ylabel('Rate (SWRs/second)');
set(gca, 'XTickLabel', categories_with_durations);

%% 3D plots of saccades versus fixation

% Initialize arrays to store fixation and saccade coordinates

figure;
subplot(1,2,2)
gym();
% Plotting saccades in green
for i = 1:size(start_end_sac, 1)
    indices = start_end_sac(i, 1):start_end_sac(i, 2);
    X = heatm(indices, 1);
    Y = heatm(indices, 2);
    Z = heatm(indices, 3);
    plot3(X, Y, Z, 'g.-', 'MarkerSize', .2,'Linewidth',.2);
    hold on;
end
title('Fixations');
subplot(1,2,1)
gym();
% Plotting fixations in red
for i = 1:size(start_end_fix, 1)
    indices = start_end_fix(i, 1):start_end_fix(i, 2);
    X = heatm(indices, 1);
    Y = heatm(indices, 2);
    Z = heatm(indices, 3);
    plot3(X, Y, Z, 'k.','MarkerSize', 1);
    hold on;
end
% h1 = plot3(NaN, NaN, NaN, 'b.-'); % Dummy for rest legend
% h2 = plot3(NaN, NaN, NaN, 'r.'); % Dummy for movement legend
% 
% legend([h1, h2], {'Saccade', 'Fizations'});
title('Saccades');

%% Plot all Fixations and Sccades with sharpwave ripples
figure;
subplot(1,2,1)
gym();
% Looping through SWR_category
for i = 1:length(SWR_category)
    if strcmp(SWR_category(i), 'Fixation') % Assuming 'Rest' represents fixation in SWR_category
        % Getting the corresponding indices from included_ripples
        ripple_start_idx = matchingIndices(i, 1);
        ripple_end_idx = matchingIndices(i, 2);

        % Retrieving X, Y, Z coordinates
        X = heatm(ripple_start_idx:ripple_end_idx, 1);
        Y = heatm(ripple_start_idx:ripple_end_idx, 2);
        Z = heatm(ripple_start_idx:ripple_end_idx, 3);

        % Plotting using scatter3
        plot3(X, Y, Z, 'r.');
        hold on;
    end
end

xlabel('X');
ylabel('Y');
zlabel('Z');
title('Gaze Projections with SWRs during Fixation');

subplot(1,2,2)
gym();
% Looping through SWR_category
for i = 1:length(SWR_category)
    if strcmp(SWR_category(i), 'Saccade') % Assuming 'Rest' represents fixation in SWR_category
        % Getting the corresponding indices from included_ripples
        ripple_start_idx = matchingIndices(i, 1);
        ripple_end_idx = matchingIndices(i, 2);

        % Retrieving X, Y, Z coordinates
        X = heatm(ripple_start_idx:ripple_end_idx, 1);
        Y = heatm(ripple_start_idx:ripple_end_idx, 2);
        Z = heatm(ripple_start_idx:ripple_end_idx, 3);

        % Plotting using scatter3
        plot3(X, Y, Z, 'b-');
        hold on;
    end
end
%% feature comparisons
% Initialize arrays to store aggregated features for saccades and fixations
sac_SW_Power = [];
fix_SW_Power = [];
sac_SW_Mean_Freq = [];
fix_SW_Mean_Freq = [];
sac_BP_Power = [];
fix_BP_Power = [];
sac_BP_Mean_Freq = [];
fix_BP_Mean_Freq = [];
sac_Ripple_Duration = [];
fix_Ripple_Duration = [];
sac_SW_Duration = [];
fix_SW_Duration = [];
sac_MVL = [];
fix_MVL = [];
sac_Time_Diffs = [];
fix_Time_Diffs = [];

% Initialize a counter for the SWR_category index
category_idx = 1;

% Loop through each set of results in SWR_results
for xx = 1:numel(SWR_results)
    current_results = SWR_results(xx);
    num_events = length(current_results.Features.SW_Power); % Assuming all features have the same length

    % Loop through each event in the current set of results
    for i = 1:num_events
        if category_idx > length(SWR_category)
            break; % Exit if there are no more categories to process
        end
        
        % Fetch the features for the current SWR
        current_features = current_results.Features;

        if strcmp(SWR_category(category_idx), 'Saccade')
            % Append features to saccade arrays
            sac_SW_Power = [sac_SW_Power, current_features.SW_Power(i)];
            sac_SW_Mean_Freq = [sac_SW_Mean_Freq, current_features.SW_mean_freq(i)];
            sac_BP_Power = [sac_BP_Power, current_features.BP_Power(i)];
            sac_BP_Mean_Freq = [sac_BP_Mean_Freq, current_features.BP_mean_freq(i)];
            sac_Ripple_Duration = [sac_Ripple_Duration, current_features.Ripple_Duration(i)];
            sac_SW_Duration = [sac_SW_Duration, current_features.SW_Duration(i)];
            sac_MVL = [sac_MVL, current_features.MVL(i)];
            sac_Time_Diffs = [sac_Time_Diffs, current_features.time_diffs(i)];
        elseif strcmp(SWR_category(category_idx), 'Fixation')
            % Append features to fixation arrays
            fix_SW_Power = [fix_SW_Power, current_features.SW_Power(i)];
            fix_SW_Mean_Freq = [fix_SW_Mean_Freq, current_features.SW_mean_freq(i)];
            fix_BP_Power = [fix_BP_Power, current_features.BP_Power(i)];
            fix_BP_Mean_Freq = [fix_BP_Mean_Freq, current_features.BP_mean_freq(i)];
            fix_Ripple_Duration = [fix_Ripple_Duration, current_features.Ripple_Duration(i)];
            fix_SW_Duration = [fix_SW_Duration, current_features.SW_Duration(i)];
            fix_MVL = [fix_MVL, current_features.MVL(i)];
            fix_Time_Diffs = [fix_Time_Diffs, current_features.time_diffs(i)];
        end

        % Increment the SWR_category index
        category_idx = category_idx + 1;
    end
end

% Calculate mean values for each feature for saccades
mean_sac_SW_Power = mean(sac_SW_Power);
mean_sac_SW_Mean_Freq = mean(sac_SW_Mean_Freq);
mean_sac_BP_Power = mean(sac_BP_Power);
mean_sac_BP_Mean_Freq = mean(sac_BP_Mean_Freq);
mean_sac_Ripple_Duration = mean(sac_Ripple_Duration);
mean_sac_SW_Duration = mean(sac_SW_Duration);
mean_sac_MVL = mean(sac_MVL);
mean_sac_Time_Diffs = mean(sac_Time_Diffs);

% Calculate mean values for each feature for fixations
mean_fix_SW_Power = mean(fix_SW_Power);
mean_fix_SW_Mean_Freq = mean(fix_SW_Mean_Freq);
mean_fix_BP_Power = mean(fix_BP_Power);
mean_fix_BP_Mean_Freq = mean(fix_BP_Mean_Freq);
mean_fix_Ripple_Duration = mean(fix_Ripple_Duration);
mean_fix_SW_Duration = mean(fix_SW_Duration);
mean_fix_MVL = mean(fix_MVL);
mean_fix_Time_Diffs = mean(fix_Time_Diffs);

% Create cell arrays to hold the data for boxplots
data_SW_Power = {sac_SW_Power, fix_SW_Power};
data_SW_Mean_Freq = {sac_SW_Mean_Freq, fix_SW_Mean_Freq};
data_BP_Power = {sac_BP_Power, fix_BP_Power};
data_BP_Mean_Freq = {sac_BP_Mean_Freq, fix_BP_Mean_Freq};
data_Ripple_Duration = {sac_Ripple_Duration, fix_Ripple_Duration};
data_SW_Duration = {sac_SW_Duration, fix_SW_Duration};
data_MVL = {sac_MVL, fix_MVL};
data_Time_Diffs = {sac_Time_Diffs, fix_Time_Diffs};

% Create arrays for data and group labels for each feature

% SW Power
data_SW_Power = [sac_SW_Power, fix_SW_Power];
groups_SW_Power = [repmat({'Saccade'}, size(sac_SW_Power)), repmat({'Fixation'}, size(fix_SW_Power))];

% SW Mean Frequency
data_SW_Mean_Freq = [sac_SW_Mean_Freq, fix_SW_Mean_Freq];
groups_SW_Mean_Freq = [repmat({'Saccade'}, size(sac_SW_Mean_Freq)), repmat({'Fixation'}, size(fix_SW_Mean_Freq))];

% BP Power
data_BP_Power = [sac_BP_Power, fix_BP_Power];
groups_BP_Power = [repmat({'Saccade'}, size(sac_BP_Power)), repmat({'Fixation'}, size(fix_BP_Power))];

% BP Mean Frequency
data_BP_Mean_Freq = [sac_BP_Mean_Freq, fix_BP_Mean_Freq];
groups_BP_Mean_Freq = [repmat({'Saccade'}, size(sac_BP_Mean_Freq)), repmat({'Fixation'}, size(fix_BP_Mean_Freq))];

% Ripple Duration
data_Ripple_Duration = [sac_Ripple_Duration, fix_Ripple_Duration];
groups_Ripple_Duration = [repmat({'Saccade'}, size(sac_Ripple_Duration)), repmat({'Fixation'}, size(fix_Ripple_Duration))];

% SW Duration
data_SW_Duration = [sac_SW_Duration, fix_SW_Duration];
groups_SW_Duration = [repmat({'Saccade'}, size(sac_SW_Duration)), repmat({'Fixation'}, size(fix_SW_Duration))];

% MVL
data_MVL = [sac_MVL, fix_MVL];
groups_MVL = [repmat({'Saccade'}, size(sac_MVL)), repmat({'Fixation'}, size(fix_MVL))];

% Time Differences
data_Time_Diffs = [sac_Time_Diffs, fix_Time_Diffs];
groups_Time_Diffs = [repmat({'Saccade'}, size(sac_Time_Diffs)), repmat({'Fixation'}, size(fix_Time_Diffs))];

% Create boxplots for each feature
figure;

subplot(2, 4, 1);
boxplot(data_SW_Power, groups_SW_Power);
title('SW Power');

subplot(2, 4, 2);
boxplot(data_SW_Mean_Freq, groups_SW_Mean_Freq);
title('SW Mean Frequency');

subplot(2, 4, 3);
boxplot(data_BP_Power, groups_BP_Power);
title('BP Power');

subplot(2, 4, 4);
boxplot(data_BP_Mean_Freq, groups_BP_Mean_Freq);
title('BP Mean Frequency');

subplot(2, 4, 5);
boxplot(data_Ripple_Duration, groups_Ripple_Duration);
title('Ripple Duration');

subplot(2, 4, 6);
boxplot(data_SW_Duration, groups_SW_Duration);
title('SW Duration');

subplot(2, 4, 7);
boxplot(data_MVL, groups_MVL);
title('MVL');

subplot(2, 4, 8);
boxplot(data_Time_Diffs, groups_Time_Diffs);
title('Time Differences');

% Adjusting the layout for better visibility
set(gcf, 'Position', [100, 100, 1200, 600]); % Resize figure
%% Appending Category back into SWR_result structure
% Initialize the index for SWR_category
category_idx = 1;

% Loop through each set of results in SWR_results
for xx = 1:numel(SWR_results)
    current_results = SWR_results(xx);
    num_events = height(current_results.Classifications); % Assuming all features have the same length

    % Debug: Print current channel and number of events
    disp(['Processing channel: ', num2str(xx), ' with ', num2str(num_events), ' events.']);

    % Loop through each event in the current set of results
    for i = 1:num_events
        if category_idx > length(SWR_category)
            % Debug: Print when exiting loop
            disp(['Exiting loop at channel: ', num2str(xx), ' event index: ', num2str(i)]);
            break; % Exit if there are no more categories to process
        end

        % Append the SWR category to the SWR_results structure
        SWR_results(xx).Category(i) = SWR_category(category_idx);

        % Increment the SWR_category index
        category_idx = category_idx + 1;
    end
end

% Save updated SWR_results structure
% Prompt user to choose a location and filename for saving the SWR_results structure
[saveFile, savePath] = uiputfile({'*.mat','MAT-files (*.mat)'}, 'Save SWR Results As');
if isequal(saveFile, 0)
    disp('User selected Cancel for saving.');
else
    saveFilePath = fullfile(savePath, saveFile);
    save(saveFilePath, 'SWR_results'); % Save the SWR_results structure to the chosen location
    disp(['SWR_results saved to ', saveFilePath]);
end
toc;
