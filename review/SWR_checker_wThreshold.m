function SWR_checker_wThreshold(SWR_results) % Example SWR_checker_wThreshold(SWR_results(1)) gets first row channel events
    % Extract data from SWR_results
    voltage = SWR_results.voltage;
    Bandpass = SWR_results.Bandpass;
    SWpass = SWR_results.SharpWavepass;  
    event_centers = SWR_results.Ripplecenters;
    time = SWR_results.time;
    totalevents = length(event_centers);
    indices = SWR_results.Indices;
    sw_indices = SWR_results.SWR_SW_Indices;
    ripple_indices = SWR_results.SWR_Ripple_Indices;
    Fs = SWR_results(1).Samplingrate;

    % Segment preparation
    dividers = 5; % seconds per segment
    total_duration_seconds = length(voltage) / Fs;
    num_segments = floor(total_duration_seconds / dividers);
    segment_thresholds = struct();
    
    % Compute thresholds for each segment
    for i = 1:num_segments
        start_index = (i-1) * (dividers * Fs) + 1;
        end_index = min(i * (dividers * Fs), length(voltage));
        voltage_segment = voltage(start_index:end_index);

        [segment_thresholds(i).ripple, segment_thresholds(i).ripple_return, segment_thresholds(i).ripple_zscore] = ...
            computeRippleThreshold(voltage_segment, Fs);

        [segment_thresholds(i).sw, segment_thresholds(i).sw_return, segment_thresholds(i).sw_zscore] = ...
            computeSWThreshold(voltage_segment, Fs);
    end

    % Handle any remaining samples beyond the last segment
    if num_segments * dividers * Fs < length(voltage)
        start_index = num_segments * dividers * Fs + 1;
        end_index = length(voltage);
        voltage_segment = voltage(start_index:end_index);

        [segment_thresholds(num_segments + 1).ripple, segment_thresholds(num_segments + 1).ripple_return, ...
            segment_thresholds(num_segments + 1).ripple_zscore] = computeRippleThreshold(voltage_segment, Fs);

        [segment_thresholds(num_segments + 1).sw, segment_thresholds(num_segments + 1).sw_return, ...
            segment_thresholds(num_segments + 1).sw_zscore] = computeSWThreshold(voltage_segment, Fs);

        num_segments = num_segments + 1;
    end

    % Initialize event index and classification storage
    global event_idx event_classification;
    event_idx = 1;
    event_classification = zeros(length(event_centers), 1); % Initialize to 0 (no classification)
    window = round(0.400 * Fs); % 100 ms converted to samples

    % GUI Setup
    fig = createFigure();
    plotPanel = uipanel('Parent', fig, 'Position', [0, 0, 1, 1]);

    % Initial Plots
    updatePlots();

    %% Compute Ripple Threshold
    function [ripple_threshold, ripple_return_threshold, zscore_signal] = computeRippleThreshold(voltage, Fs)
        ripple_filterOrder = 4;
        nyquistFreq = Fs / 2;
        ripple_passband = [100, 250] / nyquistFreq;
        [b, a] = butter(ripple_filterOrder, ripple_passband, 'bandpass');
        ripple_filtered = filtfilt(b, a, voltage);

        analyticSignal = hilbert(ripple_filtered);
        amplitudeEnvelope = abs(analyticSignal);
        smoothed_std = std(amplitudeEnvelope);
        smoothed_mean = mean(amplitudeEnvelope);

        ripple_threshold = 3 * smoothed_std; % Detection threshold
        ripple_return_threshold = smoothed_std; % Return threshold

        % Z-score calculation
        zscore_signal = (amplitudeEnvelope - smoothed_mean) / smoothed_std;
    end

    %% Compute SW Threshold
    function [SW_threshold, SW_return_threshold, zscore_signal] = computeSWThreshold(voltage, Fs)
        SW_filterOrder = 1;
        nyquistFreq = Fs / 2;
        SW_passband = [1, 10] / nyquistFreq;
        [b, a] = butter(SW_filterOrder, SW_passband, 'bandpass');
        SW_filtered = filtfilt(b, a, voltage);

        analyticSignal = hilbert(SW_filtered);
        amplitudeEnvelope = abs(analyticSignal);
        smoothed_std = std(amplitudeEnvelope);
        smoothed_mean = mean(amplitudeEnvelope);

        SW_threshold = 2 * smoothed_std; % Detection threshold
        SW_return_threshold = smoothed_std; % Return threshold

        % Z-score calculation
        zscore_signal = (amplitudeEnvelope - smoothed_mean) / smoothed_std;
    end

    %% Update Plots
    function updatePlots()
        delete(get(plotPanel, 'Children'));

        % Determine current segment for the event
        segment_idx = min(ceil(event_centers(event_idx) / (dividers * Fs)), num_segments);
        thresholds = segment_thresholds(segment_idx);

        % Create updated plots
        plotSignal(voltage, 'LFP', 1, false, thresholds);
        plotSignal(Bandpass, 'Ripple (100-250 Hz)', 2, false, thresholds);
        plotSignal(SWpass, 'SW (1-10 Hz)', 3, true, thresholds);
        plotSpectrogram();
    end




        %% Plot Signal
    function plotSignal(data, title_str, subplot_idx, showXLabel, thresholds, ripple_z, SW_z)
        % Create axes for the subplot
        ax = axes('Parent', plotPanel, 'Position', [0.15, 0.8 - (subplot_idx-1)*0.2, 0.4, 0.15]);
        
        % Get the center for the current event
        center = event_centers(event_idx);
    
        % Visible window: 801 samples centered on event (±400)
        left  = max(center-400, 1);
        right = min(center+400, length(data));
        full_time_vector = (left:right) - center;      % sample offsets (±400)
        full_data_segment = data(left:right);
    
        % Plot the full data segment in black
        plot(ax, full_time_vector, full_data_segment, 'k'); hold(ax, 'on');
    
        % Highlight SWR in green for the LFP plot (subplot_idx == 1)
        if subplot_idx == 1
            idx_range = indices(event_idx, :); % SWR indices (samples)
            start_rel = idx_range(1) - center;
            end_rel   = idx_range(2) - center;
            % keep in current window bounds
            start_rel = max(start_rel, full_time_vector(1));
            end_rel   = min(end_rel,   full_time_vector(end));
            if start_rel <= end_rel
                swr_idx_local = (center + start_rel):(center + end_rel);
                plot(ax, (start_rel:end_rel) / Fs * 1000, data(swr_idx_local), 'g'); % ms for highlight
            end
        end
    
        % Plot other signals based on subplot index
        if subplot_idx == 2
            idx_range = ripple_indices(event_idx, :);
            segL = max(idx_range(1), left);
            segR = min(idx_range(2), right);
            if segL <= segR
                plot(ax, (segL:segR) - center, data(segL:segR), 'r');
            end
            yline(ax, thresholds.ripple,        '--r', 'Ripple Threshold');
            yline(ax, -thresholds.ripple,       '--r');
            yline(ax, thresholds.ripple_return, '--',  'Color', [0.5,0.5,0.5]);
            yline(ax, -thresholds.ripple_return,'--',  'Color', [0.5,0.5,0.5]);
        elseif subplot_idx == 3
            idx_range = sw_indices(event_idx, :);
            segL = max(idx_range(1), left);
            segR = min(idx_range(2), right);
            if segL <= segR
                plot(ax, (segL:segR) - center, data(segL:segR), 'c');
            end
            yline(ax, thresholds.sw,        '--c', 'SW Threshold');
            yline(ax, -thresholds.sw,       '--c');
            yline(ax, thresholds.sw_return, '--',  'Color', [0.5,0.5,0.5]);
            yline(ax, -thresholds.sw_return,'--',  'Color', [0.5,0.5,0.5]);
        end
    
        % --- Adaptive Y limits (5% headroom; includes thresholds) ---
        vals = full_data_segment(:)';
    
        if subplot_idx == 2
            vals = [vals, thresholds.ripple, -thresholds.ripple, ...
                          thresholds.ripple_return, -thresholds.ripple_return];
        elseif subplot_idx == 3
            vals = [vals, thresholds.sw, -thresholds.sw, ...
                          thresholds.sw_return, -thresholds.sw_return];
        end
    
        vals = vals(isfinite(vals));
        maxVal = max(abs(vals));
        if isempty(maxVal) || maxVal == 0
            maxVal = 1; % prevent zero-range
        end
        pad = 1.05;                 % 5% headroom
        minSpan = 20;               % μV minimum span to avoid razor-thin limits
        upper = max(pad*maxVal, minSpan/2);
        ylim(ax, [-upper, upper]);
    
        % Labels and title
        title(ax, [title_str, ' Event: ', num2str(event_idx), ' / ', num2str(totalevents)]);
        if showXLabel, xlabel(ax, 'Time (ms)'); end
        ylabel(ax, 'Amplitude (μV)');
    
        % X limits: show ±200 ms around the center for consistency with your UI
        xlim(ax, [-200, 200]);  % note: this is in *samples* for subplots 2/3 and *ms* for green line above
    
        ax.TickDir = 'none';
        hold(ax, 'off');
    end


%% Plot Spectrogram
    function plotSpectrogram()
        % Define the window range for the event
        center = event_centers(event_idx);
        idx_range = max(1, center - window):min(length(voltage), center + window);
        data = voltage(idx_range);
        time_center = time(idx_range) - time(center); % Time centered at event
        
        % Spectrogram parameters
        windowLength = round(Fs * 0.1); % 100 ms window
        overlap = round(0.8 * windowLength); % 80% overlap
        [S, F, T, P] = spectrogram(data, hamming(windowLength), overlap, 1:300, Fs, 'yaxis');
    
        % Convert power to dB
        P_dB = 10 * log10(abs(P));
    
        % Adjust time vector to match the desired window (-200 ms to 200 ms)
        spectro_time = linspace(-200, 200, length(T));  % Time in ms
    
        % ** Convert frequency axis to logarithmic scale correctly **
        origFrequencies = F; % Original linear frequency scale
        logFrequencies = logspace(log10(min(origFrequencies)), log10(max(origFrequencies)), length(origFrequencies)); % Log-transformed frequencies
    
        % Interpolate the spectrogram data to match the log frequency scale
        P_dB_Log = interp1(origFrequencies, P_dB, logFrequencies, 'linear', 'extrap');
    
        % Adjust spectrogram axis to align with the left column
        ax = axes('Parent', plotPanel, 'Position', [0.15, 0.1, 0.4, 0.15]); % Matches left column
        imagesc(ax, spectro_time, log10(logFrequencies), P_dB_Log, 'CDataMapping', 'scaled', 'Interpolation', 'bilinear'); % Ensure correct time mapping
        axis(ax, 'xy');
        hold(ax, 'on');
    
        % Add labels and limits
        title(ax, 'Spectrogram');
        xlabel(ax, 'Time (ms)');
        ylabel(ax, 'Frequency (Hz)');
        xlim(ax, [-200, 200]); % Ensure correct x-axis
        ylim(ax, log10([0, 300])); % Log-scale frequency range
        colormap(ax, 'parula'); % Set colormap
        cbar = colorbar(ax, 'Position', [0.6, 0.1, 0.02, 0.15]); % Add colorbar
        cbar.Label.String = 'Power (dB)';
    
        % Set frequency axis ticks and labels
        yticks(ax, log10([10, 30, 100, 250])); 
        yticklabels(ax, {'10 Hz', '30 Hz', '100 Hz', '250 Hz'}); % Human-readable labels
    
        % Mark the SWR start and end on the spectrogram with dashed lines
        idx_range = indices(event_idx, :); % SWR indices
        start_time = (time(idx_range(1)) - time(center)) * 1000; % Convert sec to ms
        end_time = (time(idx_range(2)) - time(center)) * 1000; % Convert sec to ms
    
        % Plot dashed lines for start and end of SWR
        y_limits = log10([1, 300]); % Log-scale frequency range
        plot(ax, [start_time, start_time], y_limits, 'k--', 'LineWidth', 1.5); % Black dashed line for start
        plot(ax, [end_time, end_time], y_limits, 'k--', 'LineWidth', 1.5); % Black dashed line for end
    
        hold(ax, 'off');
    end
    
    
    
        %% Create Figure
        function fig = createFigure()
            fig = figure('Name', 'Event Inspector', 'NumberTitle', 'off', ...
                'KeyPressFcn', @keypressCallback, ...
                'CloseRequestFcn', @saveAndClose);
        end
    
        function keypressCallback(~, event)
            switch event.Key
                case 'rightarrow'
                    if event_idx < totalevents
                        event_idx = event_idx + 1;
                        updatePlots();
                    end
                case 'leftarrow'
                    if event_idx > 1
                        event_idx = event_idx - 1;
                        updatePlots();
                    end
            end
        end
    
        function saveAndClose(~, ~)
            save('Classifications.mat', 'event_classification');
            delete(gcf);
        end
    end
