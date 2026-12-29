%% Initialize
% !! Load in tracking files in command window !!

global allSWRResults eventIdx totalEvents; % Declare them as global to use inside callbacks

% Initialize an empty array to hold the aggregated channel data
allSWRResults = [];
sessionChannelInfo = {};
interEventIntervalsAllSessions = {}; % To store inter-event intervals for each session

% Define the template fields based on your data structure's expected format
templateFields = {'voltage','Bandpass','SharpWavepass' ,'Indices','SWR_Ripple_Indices','SWR_SW_Indices','SWBP', 'RippleBP', 'SWRLFP', 'Ripplecenters', 'Category', 'MoveCategory', 'Samplingrate','Features','ChannelNum'};

%% ============================================================
% STORAGE FOR VERIFYING UNIQUE-EVENT COLLAPSING
%% ============================================================
rawDetectionsPerSession    = zeros(numel(swrFiles),1);
uniqueEventsPerSession     = zeros(numel(swrFiles),1);
duplicateDetectionsSession = zeros(numel(swrFiles),1);
ieiPerSession              = zeros(numel(swrFiles),1);
sessionChannelCount        = zeros(numel(swrFiles),1);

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

%% ============================================================
% LOOP OVER SESSIONS
%% ============================================================
for i = 1:numel(swrFiles)

    loadedData = load(fullfile(swrPath, swrFiles{i}));
    sessionEventTimes = []; % To store all event start and end times for this session

    if isfield(loadedData, 'SWR_results')

        for ch = 1:length(loadedData.SWR_results)

            % Align the structure fields with the template
            alignedChannelData = alignStructureFields(loadedData.SWR_results(ch), templateFields);

            % Number of channels in the current session
            channelCount = length(loadedData.SWR_results);
            sessionChannelCount(i) = channelCount;

            % Extract event indices: first column = start, second column = end
            eventIndices = alignedChannelData.Indices;

            if ~isempty(eventIndices) && size(eventIndices,2) >= 2
                sessionEventTimes = [sessionEventTimes; eventIndices(:,1:2)];
            end
        end

        %% Raw channel-level detections before collapsing
        rawDetectionsPerSession(i) = size(sessionEventTimes, 1);

        %% Find unique events by eliminating overlapping events within this session
        % Sort events based on the start time for the session
        sessionEventTimes = sortrows(sessionEventTimes, 1);

        % Initialize an array to hold unique events for the session
        uniqueEvents = [];

        % Loop through all events in the session and find non-overlapping unique events
        for j = 1:size(sessionEventTimes, 1)
            if isempty(uniqueEvents) || sessionEventTimes(j, 1) > uniqueEvents(end, 2)
                % If the event does not overlap with the previous unique event, add it
                uniqueEvents = [uniqueEvents; sessionEventTimes(j, :)];
            end
        end

        %% Store unique-event verification numbers
        uniqueEventsPerSession(i) = size(uniqueEvents, 1);
        duplicateDetectionsSession(i) = rawDetectionsPerSession(i) - uniqueEventsPerSession(i);

        %% Compute the inter-event intervals for this session
        if size(uniqueEvents,1) >= 2
            interEventIntervals = diff(uniqueEvents(:, 1)) / loadedData.SWR_results(1).Samplingrate;
        else
            interEventIntervals = [];
        end

        % Store the inter-event intervals for this session
        interEventIntervalsAllSessions{i} = interEventIntervals;

        % IEIs should equal unique events - 1 for each session with events
        if uniqueEventsPerSession(i) >= 1
            ieiPerSession(i) = uniqueEventsPerSession(i) - 1;
        else
            ieiPerSession(i) = 0;
        end

        % Display the total number of unique events for this session
        disp(['Session ', num2str(i), ': Total number of unique events = ', num2str(size(uniqueEvents, 1))]);

    else
        warning(['SWR_results not found in ', swrFiles{i}]);
        interEventIntervalsAllSessions{i} = [];
    end
end

% end

%% Concatenate inter-event intervals from all sessions and plot the distribution
allInterEventIntervals = []; % Initialize an empty array to store all intervals

% Loop through the cell array and concatenate each session's intervals
for i = 1:numel(interEventIntervalsAllSessions)
    allInterEventIntervals = [allInterEventIntervals; interEventIntervalsAllSessions{i}];
end

%% ============================================================
% VERIFY IEI COUNTING / UNIQUE EVENT COLLAPSING
%% ============================================================
totalRawDetections = sum(rawDetectionsPerSession);
totalUniqueEvents  = sum(uniqueEventsPerSession);
totalDuplicates    = sum(duplicateDetectionsSession);
totalIEIs_expected = sum(ieiPerSession);
totalIEIs_actual   = numel(allInterEventIntervals);
nSessionsWithEvents = sum(uniqueEventsPerSession > 0);

fprintf('\n===== IEI / UNIQUE EVENT VERIFICATION =====\n');
fprintf('Raw channel-level detections:          %d\n', totalRawDetections);
fprintf('Unique SWR events after collapsing:    %d\n', totalUniqueEvents);
fprintf('Collapsed duplicate detections:        %d\n', totalDuplicates);

if totalRawDetections > 0
    fprintf('Percent collapsed duplicates:          %.2f%%\n', ...
        100 * totalDuplicates / totalRawDetections);
else
    fprintf('Percent collapsed duplicates:          NaN\n');
end

fprintf('\nExpected IEIs from unique events:       %d\n', totalIEIs_expected);
fprintf('Actual IEIs in allInterEventIntervals: %d\n', totalIEIs_actual);

fprintf('\nCheck: total unique events - sessions with events = IEIs\n');
fprintf('%d - %d = %d\n', ...
    totalUniqueEvents, nSessionsWithEvents, totalUniqueEvents - nSessionsWithEvents);

if totalIEIs_expected == totalIEIs_actual
    fprintf('\nPASS: IEI count matches unique-event logic.\n');
else
    fprintf('\nWARNING: IEI count does not match expected unique-event logic.\n');
end

summaryTable = table( ...
    (1:numel(swrFiles))', ...
    sessionChannelCount(:), ...
    rawDetectionsPerSession(:), ...
    uniqueEventsPerSession(:), ...
    duplicateDetectionsSession(:), ...
    ieiPerSession(:), ...
    'VariableNames', {'Session','NumChannels','RawDetections','UniqueEvents','CollapsedDuplicates','IEIs'} ...
);

disp(summaryTable);

%% Optional: print study-ready summary line
fprintf('\n===== study-READY COUNT SUMMARY =====\n');
fprintf(['Across %d sessions, %d channel-level SWR detections were reduced to %d unique SWR events ', ...
         'after collapsing overlapping detections across channels.\n'], ...
    numel(swrFiles), totalRawDetections, totalUniqueEvents);

fprintf(['Thus, %d detections (%.2f%%) reflected overlapping detections across channels rather than independent SWRs.\n'], ...
    totalDuplicates, 100 * totalDuplicates / totalRawDetections);

fprintf(['Because the first unique event in each session does not have a preceding event, ', ...
         'these unique events yielded %d IEIs.\n'], totalIEIs_actual);

%% Calculate statistics
meanValue = mean(allInterEventIntervals);
medianValue = median(allInterEventIntervals);
stdValue = std(allInterEventIntervals);

%% Plot the histogram of inter-event intervals
figure;
histogram(allInterEventIntervals, 2000, 'Normalization', 'pdf', 'FaceColor', [0.5 0.5 0.5]); % Grey bars

% Add lines for mean, median, and standard deviation
hold on;
% xline(medianValue, 'b-', 'LineWidth', 2, 'DisplayName', ['Median = ' num2str(medianValue, '%.2f') ' s']);
% xline(meanValue, 'r-', 'LineWidth', 2, 'DisplayName', ['Mean = ' num2str(meanValue, '%.2f') ' s']);
% xline(meanValue + stdValue, 'k--', 'LineWidth', 2, 'DisplayName', ['+1 Std = ' num2str(meanValue + stdValue, '%.2f') ' s']);
% xline(meanValue - stdValue, 'k--', 'LineWidth', 2, 'DisplayName', ['-1 Std = ' num2str(meanValue - stdValue, '%.2f') ' s']);

% Add title and labels
title('Distribution of IEIs');
xlabel('Inter-Event Interval (seconds)');
ylabel('Probability Density');
legend show;
xlim([0,101]);

% Display the total number of inter-event intervals
disp(['Total number of inter-event intervals across all sessions: ', num2str(length(allInterEventIntervals))]);
disp(['Min inter-event interval: ', num2str(min(allInterEventIntervals)), ' seconds']);
disp(['Max inter-event interval: ', num2str(max(allInterEventIntervals)), ' seconds']);
disp(['Mean inter-event interval: ', num2str(meanValue), ' seconds']);
disp(['Median inter-event interval: ', num2str(medianValue), ' seconds']);
disp(['Standard deviation of inter-event intervals: ', num2str(stdValue), ' seconds']);

%% Count IEIs under 10 seconds for study reporting
nIEI_under10 = sum(allInterEventIntervals < 10);
pctIEI_under10 = 100 * nIEI_under10 / numel(allInterEventIntervals);

disp(['Total number of inter-event intervals under 10 seconds: ', num2str(nIEI_under10)]);
disp(['Percent of inter-event intervals under 10 seconds: ', num2str(pctIEI_under10, '%.2f'), '%']);

%% Create a new figure focusing on IEI under 5 seconds
figure;

% Filter inter-event intervals to include only those less than or equal to 5 seconds
filteredIEI = allInterEventIntervals(allInterEventIntervals <= 5);

% Plot the histogram for the filtered IEI with 100 bins between 0 and 5 seconds
histogram(filteredIEI, 100, 'Normalization', 'pdf', 'FaceColor', [0.3, 0.7, 0.9]);

% Add lines for mean, median, and standard deviation of the filtered IEI
hold on;
meanFiltered = mean(filteredIEI);
medianFiltered = median(filteredIEI);
stdFiltered = std(filteredIEI);

% xline(medianFiltered, 'b-', 'LineWidth', 2, 'DisplayName', ['Median = ' num2str(medianFiltered, '%.2f') ' s']);
% xline(meanFiltered, 'r-', 'LineWidth', 2, 'DisplayName', ['Mean = ' num2str(meanFiltered, '%.2f') ' s']);
% xline(meanFiltered + stdFiltered, 'k--', 'LineWidth', 2, 'DisplayName', ['+1 Std = ' num2str(meanFiltered + stdFiltered, '%.2f') ' s']);
% xline(meanFiltered - stdFiltered, 'k--', 'LineWidth', 2, 'DisplayName', ['-1 Std = ' num2str(meanFiltered - stdFiltered, '%.2f') ' s']);

% Add title and labels for the filtered IEI histogram
title('Distribution of IEIs Under 5 Seconds');
xlabel('Inter-Event Interval (seconds)');
ylabel('Probability Density');
xlim([0,5]);
legend show;

% Output key statistics for the filtered IEI to the console
disp(['Total number of inter-event intervals under 5 seconds: ', num2str(length(filteredIEI))]);
disp(['Min inter-event interval under 5 seconds: ', num2str(min(filteredIEI)), ' seconds']);
disp(['Max inter-event interval under 5 seconds: ', num2str(max(filteredIEI)), ' seconds']);
disp(['Mean inter-event interval under 5 seconds: ', num2str(meanFiltered), ' seconds']);
disp(['Median inter-event interval under 5 seconds: ', num2str(medianFiltered), ' seconds']);
disp(['Standard deviation of inter-event intervals under 5 seconds: ', num2str(stdFiltered), ' seconds']);

%% Percent under 5 seconds
pctIEI_under5 = 100 * numel(filteredIEI) / numel(allInterEventIntervals);
disp(['Percent of inter-event intervals under 5 seconds: ', num2str(pctIEI_under5, '%.2f'), '%']);