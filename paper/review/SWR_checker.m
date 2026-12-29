function SWR_checker(SWR_results)
    % Values of voltage, time, and event centers
    voltage = SWR_results.voltage;
    Bandpass = SWR_results.Bandpass;
    SWpass = SWR_results.SharpWavepass;  
    event_centers = SWR_results.Ripplecenters;
    time = SWR_results.time;
    totalevents = length(event_centers);
    indices = SWR_results.Indices;
    sw_indices = SWR_results.SWR_SW_Indices;
    ripple_indices = SWR_results.SWR_Ripple_Indices;
    % Initialize event index and classification storage
    global event_idx event_classification;
    event_idx = 1;
    event_classification = zeros(length(event_centers), 1); % Initialize to 0 (no classification)
    max_ripple_amplitude = calculateMaxAmplitude(voltage, indices);
    Fs = SWR_results(1).Samplingrate;
    % Window size for each event in samples
    window = round(0.400 * Fs); % 100 ms converted to samples

    % Get the screen size
    screenSize = get(0, 'ScreenSize');
    screenWidth = screenSize(3);
    screenHeight = screenSize(4);
    
    % Calculate relative width and height
    relWidth = 587.3333333333333 / screenWidth;
    relHeight = 674 / screenHeight;
    
    % Desired width and height of the figure
    figWidth = screenWidth * relWidth;
    figHeight = screenHeight * relHeight;
    
    % Calculate relative left and bottom (center the figure on the screen)
    relLeft = (screenWidth - figWidth) / 2 / screenWidth;
    relBottom = (screenHeight - figHeight) / 2 / screenHeight;
    
    % Adjust for desired position
    figLeft = screenWidth * relLeft;
    figBottom = screenHeight * relBottom;
    
    % Ensure the figure is within the screen boundaries
    figLeft = max(0, min(figLeft, screenWidth - figWidth));
    figBottom = max(0, min(figBottom, screenHeight - figHeight));
    
    % Create the figure with calculated position and size
    fig = figure('Name', 'Event Inspector', 'NumberTitle', 'off');
    global isGuiClosed;
    set(fig, 'CloseRequestFcn', @myCloseFunction);
    fig.Position = [figLeft, figBottom, figWidth, figHeight];

    % Create panels
    plotPanel = uipanel('Parent', fig, 'Position', [0, 0, 0.6, 1]);
    buttonPanel = uipanel('Parent', fig, 'Position', [0.6, 0, 0.4, 1]);

    % Set the key press function for the figure
    set(fig, 'KeyPressFcn', @keypress_callback);

    % Create Group Buttons and Save button
    createGroupButtons();
    function max_amplitude = calculateMaxAmplitude(data, indices)
    max_vals = arrayfun(@(idx) max(abs(data(indices(idx, 1):indices(idx, 2)))), 1:size(indices, 1));
    max_amplitude = max(max_vals);
    end
    % Plot the initial events
    updatePlots();
    function keypress_callback(~, event)
        switch event.Key
            case 'rightarrow'
                if event_idx < length(event_centers)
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
    function createGroupButtons()
        buttonWidth = 200;
        buttonHeight = 30;
        buttonSpacing = 0.05; % Space between buttons
        % Define button labels
        buttonLabels = {'Classic SWR (ripple + distinct SW overlapping)', ...
                        'SWR with arbitrary SW form', ...
                        'Ripple only (No SW)', ...
                        'None'};
        % Group buttons
        for i = 1:4
            uicontrol('Style', 'pushbutton', 'String', buttonLabels{i},...
                'Parent', buttonPanel, ...
                'Position', [15, 550 - (i-1)*(buttonHeight + buttonSpacing), buttonWidth, buttonHeight],...
                'Callback', {@groupButtonCallback, i});
        end
        % Save button
        uicontrol('Style', 'pushbutton', 'String', 'Save',...
            'Parent', buttonPanel, ...
            'Position', [15, 20, buttonWidth, buttonHeight],...
            'Callback', @saveButtonCallback);
    end

    function groupButtonCallback(~, ~, groupNum)
        event_classification(event_idx) = groupNum;
        
        % Display the classification message for the current event
        disp(['Event ' num2str(event_idx) ' classified as Group ' num2str(groupNum)]);
        
        % Advance to the next event, if not at the last event
        if event_idx < length(event_centers)
            event_idx = event_idx + 1;
            updatePlots();
        end
    end

    function saveButtonCallback(~, ~)
        save('Classifications.mat', 'event_classification');
        disp('Classifications saved as Classifications.mat on current folder ran on');        
    end

    function updatePlots()
        % Delete only the axes within the plot panel, preserving the buttons
        delete(get(plotPanel, 'Children'));
        % Update plots within the plot panel
        plotSignal(voltage, 'LFP', 1,false);
        plotSignal(Bandpass, 'Ripple (100-250hz)', 2,false);
        plotSignal(SWpass, 'SW (1-10 Hz)', 3,true);
        plotScalogram();
    end

    function plotSignal(data, title_str, subplot_idx, showXLabel)
    % Create axes for the subplot
    ax = axes('Parent', plotPanel, 'Position', [0.1, 0.8 - (subplot_idx-1)*0.2, 0.85, 0.15]);

    % Get the center for the current event
    center = event_centers(event_idx);

    % Define the time vector for the entire signal relative to the event center
    full_time_vector = -400:400; % This is the full time vector centered at zero

    % Extract the full segment of data to be plotted in black
    full_data_segment = data(max(center-400, 1):min(center+400, length(data)));

    % Plot the full data segment in black
    plot(ax, full_time_vector(1:length(full_data_segment)), full_data_segment, 'k');
    hold(ax, 'on'); % Hold the plot for overlaying the colored signal sections

    % Plot colored signals with their respective indices adjusted to the center
    if subplot_idx == 1 || subplot_idx == 2 || subplot_idx == 3
        % Get the index range for the colored signal
        if subplot_idx == 1
            idx_range = indices(event_idx,:);
            color = 'g'; % Green for SWR
        elseif subplot_idx == 2
            idx_range = ripple_indices(event_idx,:);
            color = 'r'; % Red for Ripple
        elseif subplot_idx == 3
            idx_range = sw_indices(event_idx,:);
            color = 'c'; % Blue for SW
        end

        % Calculate the offset of the signal's start index from the event center
        offset = idx_range(1) - center;

        % Adjust the time vector for the colored signal to be centered at zero
        signal_length = idx_range(2) - idx_range(1) + 1;
        signal_time_vector = (offset : offset + signal_length - 1);

        % Plot the colored signal
        plot(ax, signal_time_vector, data(idx_range(1):idx_range(2)), color);
    end

    % Add plot details
    title(ax, [title_str, ' Event: ', num2str(event_idx), ' / ', num2str(totalevents)]);
    if showXLabel
        xlabel(ax, 'Time (ms)');
    end
    ylabel(ax, 'Amplitude (uV)');
    xlim(ax, [full_time_vector(1), full_time_vector(end)]); % Ensure x-axis matches the centered time vector range
    % Set the ylim based on the maximum ripple amplitude, with some padding
    % max_ylim = max_ripple_amplitude * 1.1; % 10% padding for visual clarity
    % ylim(ax, [-max_ylim, max_ylim]);

    hold(ax, 'off'); % Release the plot hold
    end
    

    function plotScalogram()
        axes('Parent', plotPanel, 'Position', [0.1, 0.1, 0.85, 0.15]);
        center = event_centers(event_idx);
        idx_range = max(1, center-window):min(length(voltage), center+window);
        data = voltage(idx_range);
        time_center = time(idx_range) - time(center);
        [wt, f] = cwt(data, 'Morse', Fs, 'FrequencyLimits', [0, 300]);
        imagesc(time_center, f, 20*log10(abs(wt)));
        axis xy;
        title('Scalogram');
        xlabel('Time (ms)');
        ylabel('Frequency (Hz)');
        xlim([time_center(1), time_center(end)]);
        ylim([2 300]);
    end
    function myCloseFunction(src, ~)
    % Code to execute when the figure is closed
    save('Classifications.mat', 'event_classification');
    isGuiClosed = true; % Update the flag
    delete(src);
    end
end