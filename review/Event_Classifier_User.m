% Prompt the user to select the file containing the SWR_results structure
% Choose a destination after choosing the input.
[file, path] = uigetfile('*.mat', 'Select the file containing SWR_results');
if isequal(file, 0)
    disp('User canceled the file selection.');
    return; % Exit if no file is selected
else
    % Load the selected file
    selectedFile = fullfile(path, file);
    disp(['Loading ', selectedFile, '...']);
    [~,stem] = fileparts(file);
    [dest, folder] = uiputfile('*.mat','Save classified events',fullfile(path,[stem '_userclassified.mat']));
    if isequal(dest,0), return; end
    savename = fullfile(folder,dest);
    data = load(selectedFile);
    
    % Ensure that the file contains the SWR_results structure
    if isfield(data, 'SWR_results')
        SWR_results = data.SWR_results;
    else
        error('The selected file does not contain SWR_results structure.');
    end
end

numChannels = length(SWR_results);
global isGuiClosed;
isGuiClosed = false;

% Ask the user if they want to select specific rows (channels)
selectRows = questdlg('Do you want to classify specific rows (channels)?', ...
                      'Channel Selection', ...
                      'Yes', 'No', 'No');
                  
if strcmp(selectRows, 'Yes')
    % Prompt the user to enter a vector of rows they want to classify 
    prompt = 'Enter a vector of rows to classify (e.g., [1 3 5]): ';
    dlg_title = 'Input Rows';
    num_lines = 1;
    defaultans = {'1'}; % Default to row 1 if no input is provided
    answer = inputdlg(prompt, dlg_title, num_lines, defaultans);
    
    if isempty(answer)
        disp('User did not specify rows. Running on all channels.');
        rowIndices = 1:numChannels; % Default to all rows
    else
        % Convert the user's input into a numeric vector
        rowIndices = str2num(answer{1}); %#ok<ST2NM> Safe conversion for numeric input
        if isempty(rowIndices) || any(rowIndices > numChannels)
            error('Invalid input. Please specify valid row numbers.');
        end
    end
else
    % Run on all available channels
    rowIndices = 1:numChannels;
end

% Loop through the specified rows
for chanIdx = 1:length(rowIndices)
    chan = rowIndices(chanIdx); % Get the actual row (channel) number

    % Check if the current channel's ripplecenters is empty
    if isempty(SWR_results(chan).Ripplecenters)
        disp(['Skipping channel ', num2str(chan), ' because Ripplecenters is empty.']);
        continue; % Skip the rest of the loop and proceed with the next iteration
    end

    % Call the GUI function to classify events for the current channel
    SWR_checker(SWR_results(chan));

    % Wait here until the GUI is closed
    while ~isGuiClosed
        pause(0.5); % Pause to prevent CPU overuse, can adjust the time as needed
    end

    % Reset the flag for the next channel
    isGuiClosed = false;

    % Load the saved classifications and assign them
    loadedClassifications = load('Classifications.mat');
    SWR_results(chan).Classifications = loadedClassifications.event_classification;
end

% Optionally, save the updated SWR_results structure to a .mat file
save(savename, 'SWR_results');

