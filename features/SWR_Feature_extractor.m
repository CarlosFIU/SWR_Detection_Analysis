% % MATLAB Script for In-Structure Feature Extraction from SWR Data
% tic
% clc; close all; clear;
% 
% % Define the path to the processed SWR data structure
% Set SWRresultpath to the output MAT file before running.
% load(SWRresultpath); % Load the SWR results data structure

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
        % Extract the SW and BP signals for the current event for PAC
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
        event_SW = SWR_results(ch).SWBP{1, vec};
        event_BP = SWR_results(ch).RippleBP{1, vec};
        Indices = SWR_results(ch).Indices(vec,:);
        SW_indices = linspace(SWR_results(ch).SWR_SW_Indices(vec,1),SWR_results(ch).SWR_SW_Indices(vec,2),(Indices(2)-Indices(1)+1));
        R_Indices = linspace(SWR_results(ch).SWR_Ripple_Indices(vec,1),SWR_results(ch).SWR_Ripple_Indices(vec,2),(Indices(2)-Indices(1)+1));
        analytic_sw = hilbert(event_SW);
        analytic_bp = abs(hilbert(event_BP)).^2;

        % Calculate time difference between peak amplitudes of BP and SW
        [~, max_amp_idx_sw] = max(abs(analytic_sw));
        [~, max_amp_idx_bp] = max(analytic_bp);
        SWR_results(ch).Features.time_diffs(vec) = ((R_Indices(max_amp_idx_bp) - SW_indices(max_amp_idx_sw)) / Fs) * 1000; % Time difference in milliseconds
    end
end

% % Optionally, save the updated SWR_results structure to a file
save(SWRresultpath, 'SWR_results');
% 
% % Display completion message
% disp('Feature extraction completed and integrated into SWR_results structure.');
toc
