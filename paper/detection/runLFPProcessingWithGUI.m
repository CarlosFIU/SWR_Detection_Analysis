function runLFPProcessingWithGUI()
    % Create a GUI for file and folder selection and rerun options

    while true
        % Select input file (either .ns2 or .ns6)
        [NSfile, NSpath] = uigetfile({'*.ns2;*.ns6', 'Blackrock Data Files (*.ns2, *.ns6)'; ...
                                      '*.ns2', 'NS2 Files (*.ns2)'; ...
                                      '*.ns6', 'NS6 Files (*.ns6)'}, ...
                                      'Select the NS2 or NS6 Input File');
        if NSfile == 0
            disp('No file selected. Exiting.');
            return;
        end
        NSfileFullPath = fullfile(NSpath, NSfile);
        
        % Prepare a custom message including the file name for selecting the output folder
        outputFolderPrompt = sprintf('Select Output Folder for processing "%s"', NSfile);
        
        % Select output folder with the custom prompt
        OutputFolder = uigetdir(pwd, outputFolderPrompt);
        if OutputFolder == 0
            disp('No output folder selected. Exiting.');
            return;
        end
        
        % Call the processing function with the selected input file and output folder
        HcTask_ProcessLFPData_CO(NSfileFullPath, OutputFolder);
        
        % Ask if the user wants to process another file
        choice = questdlg('Do you want to process another file?', ...
            'Continue?', ...
            'Yes', 'No', 'No');
        
        % Exit the loop if the user selects 'No'
        if strcmp(choice, 'No')
            disp('Process completed. Exiting.');
            break;
        end
    end
end
