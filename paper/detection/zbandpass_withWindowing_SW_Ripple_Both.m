function [significantRipplesIndices, SW_indices, overlap_SW_ripple_Indices,SWR_ripple_indices,SWR_SW_indices,ripple_filteredVoltage, filteredVoltage_sw, timestamps] = zbandpass_withWindowing_SW_Ripple_Both(voltage, time,fs)
    Fs = fs; %hz
    ripple_highPassFreq = 100;
    ripple_lowPassFreq = 250;
    SW_highpassfreq = 1;
    SW_lowpassfreq = 10;
    SW_threshold_value = 25; % 25 mV for SW events
    ripple_threshold_value = 25; % 25 mV for ripple events
    ripple_min_duration = 0.050; % 50 ms in seconds
    SW_min_duration = 0.010; % 10 ms in seconds
    timestamps = time; %ms
    min_duration =  50e-3; %50ms min duration total event
    max_duration = 300e-3; %300ms max duration total event
    total_duration_seconds = length(voltage)/Fs;
    dividers = 5; %total seconds to be divided into segments based on this (so if 5 then divided into 5 second segments)
    num_segments = floor(total_duration_seconds / dividers);
    % num_segments = 1;
    % Preparing segments
    for i = 1:num_segments
        start_index = (i-1) * (dividers * Fs) + 1;
        end_index = i * (dividers * Fs);
        voltage_segments{i} = voltage(start_index:end_index);
        timestamps_segments{i} = timestamps(start_index:end_index);
        index_vectors{i} = start_index:end_index;    
    end
    if floor(total_duration_seconds / dividers) < (total_duration_seconds / dividers)
        index_vectors{num_segments+1} = index_vectors{1, num_segments}(1,end)+1:length(voltage);
        voltage_segments{num_segments+1} = voltage(index_vectors{1,num_segments+1}(1,1):index_vectors{1,num_segments+1}(1,end));
        timestamps_segments{num_segments+1} = timestamps(index_vectors{1,num_segments+1}(1,1):index_vectors{1,num_segments+1}(1,end));
        num_segments = num_segments + 1;
    end

    % Filter parameters
    ripple_filterOrder = 4;
    SW_filterOrder = 1;
    nyquistFreq = Fs / 2;
    ripple_passband = [ripple_highPassFreq, ripple_lowPassFreq] / nyquistFreq;
    SW_passband = [SW_highpassfreq, SW_lowpassfreq] / nyquistFreq;

    % Designing filters
    [b, a] = butter(ripple_filterOrder, ripple_passband, 'bandpass');
    [c, d] = butter(SW_filterOrder, SW_passband, 'bandpass');

    % Initialize the arrays for storing detected events
    significantRipplesIndices = []; 
    SW_indices = [];

    for segment_idx = 1:num_segments
        voltage_segment = voltage_segments{segment_idx};
        % Check if the segment length is less than the minimum required for filtfilt
        if length(voltage_segment) < 384
            warning(['Segment #' num2str(segment_idx) ' was skipped due to less than 384 samples for filtering.']);
            continue; % Skip to the next iteration
        end
        timestamps_segment = timestamps_segments{segment_idx};
        ripple_filteredVoltage = filtfilt(b, a, voltage_segment);
        filteredVoltage_sw = filtfilt(c, d, voltage_segment);

        % Processing ripple signal
        analyticSignal = hilbert(ripple_filteredVoltage);
        amplitudeEnvelope = abs(analyticSignal);
        signal_mean = mean(amplitudeEnvelope);
        signal_std = std(amplitudeEnvelope);
        upper_bound = signal_mean + (5 * signal_std);
        lower_bound = signal_mean - (5 * signal_std);
        clipped_signal = max(min(amplitudeEnvelope, upper_bound), lower_bound);
        squared_signal_clip = clipped_signal .^ 2;
        squared_signal = amplitudeEnvelope.^2;
        filter_order = 64;
        beta = kaiser_beta(40, Fs);
        N = 2 * filter_order;
        window = kaiser(N+1, beta);
        filter_coefficients = window / sum(window);
        smoothed_signal_clip = filtfilt(filter_coefficients, 1, squared_signal_clip);
        zscored_signal_clip = zscore(smoothed_signal_clip);
        mean_value_clip = mean(zscored_signal_clip);
        corrected_signal_clip = zscored_signal_clip - mean_value_clip;

        % Ripple event detection
        smoothed_mean = mean(smoothed_signal_clip);
        smoothed_std = std(smoothed_signal_clip);
        ripple_threshold = 3 * smoothed_std;
        selectedEvents = [];
        start_index = -1;

        for i = 1:numel(squared_signal_clip)
            signal_value = squared_signal(i);
            if signal_value > ripple_threshold && start_index == -1
                start_index = i;
            elseif signal_value <=1 * smoothed_std && start_index ~= -1
                selectedEvents = [selectedEvents; start_index, i];
                start_index = -1;
            end
        end

        % Merging ripple events
        mergedEvents_segment = [];
        for i = 1:size(selectedEvents, 1)
            start_event = selectedEvents(i, 1);
            end_event = selectedEvents(i, 2);
            if isempty(mergedEvents_segment)
                mergedEvents_segment = [start_event, end_event];
            else
                prev_end_event = mergedEvents_segment(end, 2);
                time_diff = (start_event - prev_end_event) / Fs;
                if time_diff <= 0.02
                    mergedEvents_segment(end, 2) = end_event;
                else
                    mergedEvents_segment = [mergedEvents_segment; start_event, end_event];
                end
            end
        end

        % Convert and append ripple events
        if height(mergedEvents_segment) > 0
            mergedEvents_segment(:, 1) = index_vectors{1,segment_idx}(1,mergedEvents_segment(:,1));
            mergedEvents_segment(:, 2) = index_vectors{1,segment_idx}(1,mergedEvents_segment(:,2));
            significantRipplesIndices = [significantRipplesIndices; mergedEvents_segment];
        end

        % Processing SW signal (repeat the same steps as ripple signal)
        analyticSignal_sw = hilbert(filteredVoltage_sw);
        amplitudeEnvelope_sw = abs(analyticSignal_sw);
        signal_mean_sw = mean(amplitudeEnvelope_sw);
        signal_std_sw = std(amplitudeEnvelope_sw);
        upper_bound_sw = signal_mean_sw + 5 * signal_std_sw;
        lower_bound_sw = signal_mean_sw - 5 * signal_std_sw;
        clipped_signal_sw = max(min(amplitudeEnvelope_sw, upper_bound_sw), lower_bound_sw);
        squared_signal_clip_sw = clipped_signal_sw .^ 2;
        squared_signal_sw = amplitudeEnvelope_sw.^2;
        smoothed_signal_clip_sw = filtfilt(filter_coefficients, 1, squared_signal_clip_sw);
        zscored_signal_clip_sw = zscore(smoothed_signal_clip_sw);
        mean_value_clip_sw = mean(zscored_signal_clip_sw);
        corrected_signal_clip_sw = zscored_signal_clip_sw - mean_value_clip_sw;

        % SW event detection
        smoothed_mean_sw = mean(smoothed_signal_clip_sw);
        smoothed_std_sw = std(smoothed_signal_clip_sw);
        SW_threshold = 2 * smoothed_std_sw;
        selectedEvents_sw = [];
        start_index_sw = -1;

        for i = 1:numel(squared_signal_clip_sw)
            signal_value_sw = squared_signal_sw(i);
            if signal_value_sw > SW_threshold && start_index_sw == -1
                start_index_sw = i;
            elseif signal_value_sw <= 1 * smoothed_std_sw && start_index_sw ~= -1
                selectedEvents_sw = [selectedEvents_sw; start_index_sw, i];
                start_index_sw = -1;
            end
        end

        % Merging SW events
        mergedEvents_segment_sw = [];
        for i = 1:size(selectedEvents_sw, 1)
            start_event_sw = selectedEvents_sw(i, 1);
            end_event_sw = selectedEvents_sw(i, 2);
            if isempty(mergedEvents_segment_sw)
                mergedEvents_segment_sw = [start_event_sw, end_event_sw];
            else
                prev_end_event_sw = mergedEvents_segment_sw(end, 2);
                time_diff_sw = (start_event_sw - prev_end_event_sw) / Fs;
                if time_diff_sw <= 0.005
                    mergedEvents_segment_sw(end, 2) = end_event_sw;
                else
                    mergedEvents_segment_sw = [mergedEvents_segment_sw; start_event_sw, end_event_sw];
                end
            end
        end

        % Convert and append SW events
        if height(mergedEvents_segment_sw) > 0
            mergedEvents_segment_sw(:, 1) = index_vectors{1,segment_idx}(1,mergedEvents_segment_sw(:,1));
            mergedEvents_segment_sw(:, 2) = index_vectors{1,segment_idx}(1,mergedEvents_segment_sw(:,2));
            SW_indices = [SW_indices; mergedEvents_segment_sw];
        end
    end

    % Apply a butterworth bandpass filters to entire signal for visualization
    [b, a] = butter(ripple_filterOrder, [ripple_highPassFreq, ripple_lowPassFreq] / nyquistFreq, 'bandpass');
    [b2, a2] = butter(SW_filterOrder, [SW_highpassfreq, SW_lowpassfreq] / nyquistFreq, 'bandpass');
    ripple_filteredVoltage = filtfilt(b, a, voltage);
    filteredVoltage_sw = filtfilt(b2, a2, voltage);

    %% Final processing
    % Filter ripple events based on amplitude and duration thresholds
    filtered_ripple_indices = [];
    for i = 1:size(significantRipplesIndices, 1)
        segment_start = significantRipplesIndices(i, 1);
        segment_end = significantRipplesIndices(i, 2);
        segment_duration = (segment_end - segment_start) / Fs;
        
        % Check if the segment meets the minimum duration requirement
        if segment_duration >= ripple_min_duration
            % Extract the segment from the ripple_filteredVoltage
            segment_voltage = ripple_filteredVoltage(segment_start:segment_end);
        
            % Find peaks in this segment
            [pks, ~] = findpeaks(segment_voltage);
        
            % Count the number of peaks above the threshold
            peaksAboveThreshold = sum(pks > ripple_threshold_value);
        
            % Check if the segment meets the amplitude and peak count criteria
            if max(abs(segment_voltage)) > ripple_threshold_value && peaksAboveThreshold > 3
                filtered_ripple_indices = [filtered_ripple_indices; significantRipplesIndices(i, :)];
            end
        end
    end
    significantRipplesIndices = filtered_ripple_indices;

    % Filter SW events based on amplitude and duration thresholds
    filtered_SW_indices = [];
    for i = 1:size(SW_indices, 1)
        segment_duration = (SW_indices(i, 2) - SW_indices(i, 1)) / Fs;
        segment_max = max(abs(filteredVoltage_sw(SW_indices(i, 1):SW_indices(i, 2))));
        if segment_max > SW_threshold_value && segment_duration >= SW_min_duration
            filtered_SW_indices = [filtered_SW_indices; SW_indices(i, :)];
        end
    end
    SW_indices = filtered_SW_indices;
    %% Detecting SW and ripple overlaying events within 50ms from one another
    % Initialize arrays to store the start and end indices of SW and ripple events
    % for each overlay event
    SWR_ripple_indices = [];  % Numeric array for ripple indices
    SWR_SW_indices = [];      % Numeric array for SW indices
    overlap_SW_ripple_Indices =[];

    % Define time window for overlap detection (50 ms)
    timeWindow = 0.05; % 50 ms in seconds
    timeWindowSamples = timeWindow * Fs;
    % Check each ripple event against each SW event for overlaps
    for i = 1:size(significantRipplesIndices, 1)
        for j = 1:size(SW_indices, 1)
            rippleStart = significantRipplesIndices(i, 1);
            rippleEnd = significantRipplesIndices(i, 2);
            SWStart = SW_indices(j, 1);
            SWEnd = SW_indices(j, 2);
    
            % Check if SW event overlaps with ripple event within the time window
            if (SWStart <= rippleEnd + timeWindowSamples && SWStart >= rippleStart - timeWindowSamples) || ...
               (SWEnd <= rippleEnd + timeWindowSamples && SWEnd >= rippleStart - timeWindowSamples)
               
                % Record the earliest start and the latest end
                earliestStart = min(rippleStart, SWStart);
                latestEnd = max(rippleEnd, SWEnd);
                
                % Check if the overlap meets duration criteria
                overlapDuration = (latestEnd - earliestStart) / Fs;
                if overlapDuration >= min_duration && overlapDuration <= max_duration
                    % Add this overlap to the list
                    overlap_SW_ripple_Indices = [overlap_SW_ripple_Indices; earliestStart, latestEnd];
                    
                    % Store the start and end indices for SW and ripple events as rows
                    SWR_ripple_indices = [SWR_ripple_indices; significantRipplesIndices(i, :)];
                    SWR_SW_indices = [SWR_SW_indices; SW_indices(j, :)];
                end
            end
        end
    end
    % Final merger
    % After detecting overlaps, merge events within 20ms and their indices
    % Initialize arrays for merged overlapping events and indices
    mergedOverlapIndices = [];
    mergedSWR_ripple_indices = [];
    mergedSWR_SW_indices = [];

    for i = 1:size(overlap_SW_ripple_Indices, 1)
        currentEvent = overlap_SW_ripple_Indices(i, :);
        currentRippleIdx = SWR_ripple_indices(i, :);
        currentSWIdx = SWR_SW_indices(i, :);
        
        if isempty(mergedOverlapIndices)
            mergedOverlapIndices = currentEvent;
            mergedSWR_ripple_indices = currentRippleIdx;
            mergedSWR_SW_indices = currentSWIdx;
        else
            lastMergedEvent = mergedOverlapIndices(end, :);
            if currentEvent(1) - lastMergedEvent(2) <= timeWindowSamples
                % Merge events
                mergedOverlapIndices(end, 2) = currentEvent(2);
                mergedSWR_ripple_indices(end, :) = [min(mergedSWR_ripple_indices(end, 1), currentRippleIdx(1)), max(mergedSWR_ripple_indices(end, 2), currentRippleIdx(2))];
                mergedSWR_SW_indices(end, :) = [min(mergedSWR_SW_indices(end, 1), currentSWIdx(1)), max(mergedSWR_SW_indices(end, 2), currentSWIdx(2))];
            else
                mergedOverlapIndices = [mergedOverlapIndices; currentEvent];
                mergedSWR_ripple_indices = [mergedSWR_ripple_indices; currentRippleIdx];
                mergedSWR_SW_indices = [mergedSWR_SW_indices; currentSWIdx];
            end
        end
    end

    % Update the final overlap indices and corresponding SWR indices
    overlap_SW_ripple_Indices = mergedOverlapIndices;
    SWR_ripple_indices = mergedSWR_ripple_indices;
    SWR_SW_indices = mergedSWR_SW_indices;
end
