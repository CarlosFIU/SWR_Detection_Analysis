function automateLFPProcessing()
    % Load EEGLAB
    [ALLEEG, EEG, CURRENTSET, ALLCOM] = eeglab;

    % User selects the folder where .mat files are stored
    folder_path = uigetdir(pwd, 'Select the folder with .mat files');
    if folder_path == 0
        disp('No folder selected. Exiting.');
        return;
    end
    
    % Extract the folder name
    [~, folder_name, ~] = fileparts(folder_path);
    
    % Prompt the user to enter the specimen's name (e.g., 'celestine_807')
    prompt = sprintf('You selected folder: "%s"\nEnter the specimen name (e.g., celestine_807): ', folder_name);    last_name = input(prompt, 's');
    
    % Get a list of all .mat files in the folder
    mat_files = dir(fullfile(folder_path, '*.mat'));
    
    % Initialize an empty structure for storing the data
    LFPData = struct();

    % Loop through each .mat file and extract voltage and timestamps
    for i = 1:numel(mat_files)
        file_path = fullfile(folder_path, mat_files(i).name);
        
        % Extract the structure name from the file name (marmoset data)
        structure_name = regexp(mat_files(i).name, 'chan\d+', 'match', 'once');
        
        % Load the .mat file
        mat_data = load(file_path);
        
        % Get the variable names within the structure
        variable_names = fieldnames(mat_data);
        
        for j = 1:numel(variable_names)
            % Construct the variable names
            voltage_name = ['mat_data.' variable_names{j} '.Channels.' structure_name '.LFP.Voltage'];
            timestamp_name = ['mat_data.' variable_names{j} '.Channels.' structure_name '.LFP.Timestamps'];

            % Extract the LFP variables
            Voltage = eval(voltage_name);
            Timestamps = eval(timestamp_name);
            
            % Add the variables to the unified structure
            LFPData.(last_name).(structure_name).voltage = Voltage;
            LFPData.(last_name).(structure_name).timestamps = Timestamps;
        end
    end
    
    % Save the unified structure to a file
    output_file = fullfile(folder_path, ['LFPData_' last_name '.mat']);
    save(output_file, 'LFPData', '-v7.3');
    
    % Full structure channel plotter
    fieldNames = fieldnames(LFPData.(last_name)); 
    numchannels = length(fieldNames);
    sorter = sort(fieldNames);
    orgfieldnames = natsort(sorter);

    % Add the variables to the unified structure
    voltage = [];
    timestamps = [];
    for x = 1:numchannels
        voltage(x,:) = LFPData.(last_name).(orgfieldnames{x}).voltage;
        timestamps(x,:) = LFPData.(last_name).(orgfieldnames{x}).timestamps;
    end

    % Save the voltage data to a .mat file
    output_filename = fullfile(folder_path, [last_name '_voltage_precleaned.mat']);
    save(output_filename, 'voltage');
    
    disp(['Processing complete. Voltage data saved as: ' output_filename]);

    % Save the voltage data to a .mat file
    output_filename = fullfile(folder_path, [last_name '_voltage_precleaned.mat']);
    save(output_filename, 'voltage');
    
    disp(['Processing complete. Voltage data saved as: ' output_filename]);

    %% Import the preprocessed voltage data into EEGLAB
    % Create EEG structure for EEGLAB
    EEG = pop_importdata('dataformat', 'array', 'nbchan', numchannels, ...
                         'data', voltage, 'srate', 1000, ...
                         'pnts', size(voltage, 2), 'xmin', 0);

    % Remove any pre-existing channel locations since we don't have them
    EEG.chanlocs = [];

    % Update EEGLAB structure
    [ALLEEG, EEG, CURRENTSET] = eeg_store(ALLEEG, EEG, CURRENTSET);
    % Cleaning Process: High-frequency noise, burst removal, and window cleaning
    [EEG2, HP, BUR, removed_channels] = clean_artifacts(EEG, ...
                        'FlatlineCriterion', 'off', ... % Skip flatline channel removal
                        'Highpass', 'off', ...          % Skip highpass filter (already filtered)
                        'ChannelCriterion', 'off', ...  % Skip channel correlation-based removal
                        'LineNoiseCriterion', 5, ...    % High-frequency noise > 5 std dev
                        'BurstCriterion', 'off', ...       % Conservative burst removal threshold
                        'WindowCriterion', 0.25);       % Max 25% of bad channels in any time window

    % Save the cleaned EEG dataset
    % eeg_output_filename = fullfile(folder_path, [last_name '_cleaned.set']);
    % EEG = pop_saveset(EEG2, 'filename', eeg_output_filename);
    % 
    % disp(['EEGLAB dataset saved as: ' eeg_output_filename]);

    %% Extract cleaned voltage and time data
    voltagename = fullfile(folder_path, [last_name '_Voltage_Cleaned.mat']);
    timename = fullfile(folder_path, [last_name '_Time_Cleaned.mat']);
    goodchannelname = fullfile(folder_path, [last_name '_GoodChannels.mat']);
    
    % Extract cleaned voltage, time, and channel mask
    voltage = EEG2.data;              % Cleaned voltage data
    time = EEG2.times;                % Time data
    if isfield(EEG2.etc, 'clean_channel_mask')
        good_channels = EEG2.etc.clean_channel_mask;  % Good channel mask
    else
        warning('No good channel mask found in EEG.etc.clean_channel_mask');
        good_channels = [];
    end
    
    % Save the cleaned voltage and time data
    save(voltagename, 'voltage');
    save(timename, 'time');
    save(goodchannelname, 'good_channels');
    
    disp(['Cleaned voltage data saved as: ' voltagename]);
    disp(['Time data saved as: ' timename]);
    disp(['Good channel mask saved as: ' goodchannelname]);
end