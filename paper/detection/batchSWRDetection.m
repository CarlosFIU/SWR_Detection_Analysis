function batchSWRDetection()
    % Create a GUI for selecting the input files (voltage, time, good channels)

    % Select the voltage file
    [voltageFile, voltagePath] = uigetfile('*.mat', 'Select Voltage File');
    if voltageFile == 0
        disp('No voltage file selected. Exiting.');
        return;
    end
    voltageFileFullPath = fullfile(voltagePath, voltageFile);
    voltageData = load(voltageFileFullPath);
    
    % Select the time file
    [timeFile, timePath] = uigetfile('*.mat', 'Select Time File');
    if timeFile == 0
        disp('No time file selected. Exiting.');
        return;
    end
    timeFileFullPath = fullfile(timePath, timeFile);
    timeData = load(timeFileFullPath);
    
    % Select the good channels file
    [goodChannelsFile, goodChannelsPath] = uigetfile('*.mat', 'Select Good Channels File');
    if goodChannelsFile == 0
        disp('No good channels file selected. Exiting.');
        return;
    end
    goodChannelsFileFullPath = fullfile(goodChannelsPath, goodChannelsFile);
    goodChannelsData = load(goodChannelsFileFullPath);
    
    % Extract dynamic variable names
    voltageVarName = fieldnames(voltageData);
    timeVarName = fieldnames(timeData);
    goodChannelsVarName = fieldnames(goodChannelsData);

    % Assign the variables dynamically
    voltage = voltageData.(voltageVarName{1});
    time = timeData.(timeVarName{1});
    good_channels = goodChannelsData.(goodChannelsVarName{1});

    Fs = 1000; % Sampling rate
    timewindow = 100; % Time window for SWR analysis
    numchannels = size(voltage, 1);

    % Filtering and SWR detection
    for x = 1:numchannels
        voltage_row_tofilt = voltage(x,:);
        nyquistFreq = Fs/2;
        lowPassFreq = 300;
        passband_bp = lowPassFreq / nyquistFreq;
        filterOrder = 4;
        [b, a] = butter(filterOrder, passband_bp, 'low');
        voltage_row = filtfilt(b, a, voltage_row_tofilt);
        timestamps(x,:) = time;

        % Call the modified SWR detection function for each channel
        [significantRipplesIndices, SW_indices, overlap_SW_ripple_Indices, SWR_ripple_indices, SWR_SW_indices, ripple_filteredVoltage, filteredVoltage_sw, chan_times] = zbandpass_withWindowing_SW_Ripple_Both(voltage_row, time, Fs);
        
        % Store results
        SWR_results(x).voltage = voltage_row;
        SWR_results(x).time = chan_times;
        SWR_results(x).Bandpass = ripple_filteredVoltage;
        SWR_results(x).SharpWavepass = filteredVoltage_sw;
        SWR_results(x).RippleIndices = significantRipplesIndices;
        SWR_results(x).SWIndices = SW_indices;
        SWR_results(x).Indices = overlap_SW_ripple_Indices;
        SWR_results(x).SWR_Ripple_Indices = SWR_ripple_indices;
        SWR_results(x).SWR_SW_Indices = SWR_SW_indices;
        SWR_results(x).Samplingrate = Fs;
    end

    % Map channel numbers
    good_channelss = find(good_channels);
    for i = 1:length(SWR_results)
        current_channel = good_channelss(i);
        SWR_results(i).ChannelNum = current_channel;
    end

    %% Align at the center of ripples and extract voltage, bandpass, and LFP
    RippleCenters = [];
    for x = 1:numchannels
        if ~isempty(SWR_results(x).Indices)
            for xx = 1:height(SWR_results(x).Indices(:,1))
                data_segment = abs(hilbert(SWR_results(x).Bandpass(SWR_results(x).Indices(xx,1):SWR_results(x).Indices(xx,2))));
                [pks, locs, ~, ~] = findpeaks(data_segment);
                
                if ~isempty(pks)
                    [~, max_peak_idx] = max(pks);
                    rippleindex = [SWR_results(x).Indices(xx,1):SWR_results(x).Indices(xx,2)];
                    max_peak_location = rippleindex(locs(max_peak_idx));
                    RippleCenters = [RippleCenters max_peak_location];
                end
                
                SWR_results(x).SWRLFP{xx} = SWR_results(x).voltage(SWR_results(x).Indices(xx,1):SWR_results(x).Indices(xx,2));
                SWR_results(x).RippleBP{xx} = SWR_results(x).Bandpass(SWR_results(x).SWR_Ripple_Indices(xx,1):SWR_results(x).SWR_Ripple_Indices(xx,2));
                SWR_results(x).SWBP{xx} = SWR_results(x).SharpWavepass(SWR_results(x).SWR_SW_Indices(xx,1):SWR_results(x).SWR_SW_Indices(xx,2));
            end
        end
        SWR_results(x).Ripplecenters = RippleCenters;
        RippleCenters = [];
    end

    %% Plot the results
    figure;
    set(gcf,'units','normalized','outerposition',[0 0 1 1]);
    maxy = abs(max(max(voltage)));
    for x = 1:numchannels
        voltage_row = voltage(x,:);
        subplot(numchannels, 1, x);
        plot(timestamps(x,:), voltage_row);
        ylim([-1*maxy maxy]);
        xlim([min(timestamps(x,:)) max(timestamps(x,:))]);
        hold on;
        
        validIndices = SWR_results(x).Ripplecenters;
        timeRange = timewindow;

        for i = 1:length(validIndices)
            rangeStart = max(validIndices(i) - timeRange/2, 1);
            rangeEnd = min(validIndices(i) + timeRange/2, length(voltage_row));

            patch([timestamps(x, rangeStart), timestamps(x, rangeEnd), timestamps(x, rangeEnd), timestamps(x, rangeStart)], ...
                  [-1*maxy, -1*maxy, maxy, maxy], 'k', 'FaceAlpha', 1, 'EdgeColor', 'none', 'LineWidth', 2);
        end
        
        if x < numchannels
            set(gca, 'XTick', []);
        end
        ylabel(['Ch ' num2str(x)]);
    end
    xlabel('Time (s)');

    %% Statistics on Sharp Waves and Ripples
    allSWamps = [];
    allramps = [];
    
    for x = 1:numchannels
        if ~isempty(SWR_results(x).Ripplecenters)
            for xx = 1:height(SWR_results(x).Indices(:,1))
                swbpvec = SWR_results(x).SWBP{1,xx}(1,:);
                ripvec = SWR_results(x).RippleBP{1,xx}(1,:);
                sharp_wave_amplitudes(xx) = max(abs(swbpvec));
                ripple_amplitudes(xx) = max(abs(ripvec));
            end
            allSWamps = [allSWamps, sharp_wave_amplitudes];
            allramps = [allramps, ripple_amplitudes];
        end
    end
    
    %% Boxplot for Sharp Wave Amplitudes
    figure;
    boxplot(allSWamps);
    title(['Boxplot of Sharp Wave Amplitudes, n = ' num2str(length(allSWamps))]);
    min_sw = min(allSWamps);
    max_sw = max(allSWamps);
    median_sw = median(allSWamps);
    q2_sw = quantile(allSWamps, 0.25);
    q3_sw = quantile(allSWamps, 0.75);
    text(1.2, min_sw, ['Min: ' num2str(min_sw) ' uV']);
    text(1.2, max_sw, ['Max: ' num2str(max_sw) ' uV']);
    text(1.2, median_sw, ['Median: ' num2str(median_sw) ' uV']);
    text(1.2, q2_sw, ['Q2: ' num2str(q2_sw) ' uV']);
    text(1.2, q3_sw, ['Q3: ' num2str(q3_sw) ' uV']);
    
    %% Boxplot for Ripple Amplitudes
    figure;
    boxplot(allramps);
    title(['Boxplot of Ripple Amplitudes, n = ' num2str(length(allramps))]);
    min_ripple = min(allramps);
    max_ripple = max(allramps);
    median_ripple = median(allramps);
    q2_ripple = quantile(allramps, 0.25);
    q3_ripple = quantile(allramps, 0.75);
    text(1.2, min_ripple, ['Min: ' num2str(min_ripple) ' uV']);
    text(1.2, max_ripple, ['Max: ' num2str(max_ripple) ' uV']);
    text(1.2, median_ripple, ['Median: ' num2str(median_ripple) ' uV']);
    text(1.2, q2_ripple, ['Q2: ' num2str(q2_ripple) ' uV']);
    text(1.2, q3_ripple, ['Q3: ' num2str(q3_ripple) ' uV']);
    
    %% Mean and STD Calculation
    avg_sw_amplitude = mean(allSWamps);
    std_sw_amplitude = std(allSWamps);
    avg_ripple_amplitude = mean(allramps);
    std_ripple_amplitude = std(allramps);
    
    fprintf('Mean Sharp Wave Amplitude: %.2f\n', avg_sw_amplitude);
    fprintf('STD Sharp Wave Amplitude: %.2f\n', std_sw_amplitude);
    fprintf('Mean Ripple Amplitude: %.2f\n', avg_ripple_amplitude);
    fprintf('STD Ripple Amplitude: %.2f\n', std_ripple_amplitude);

    session_name = inputdlg('Enter the session name for saving the results:', 'Session Name', [1 50]);
    % Extract the string from the cell array (inputdlg returns a cell array)
    session_name = session_name{1};
    % Now correctly construct the output file name
    output_filename = fullfile(voltagePath, ['SWR_results_preusercheck' session_name '.mat']);
    save(output_filename, 'SWR_results', '-v7.3');
end