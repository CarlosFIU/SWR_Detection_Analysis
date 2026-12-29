function [MVangle , MVL ] = calculate_MI(phases, amplitudes)
    % Number of data points
    N = length(phases);
    
    % Initialize the mean vector
    mean_vector = complex(0, 0);
    
    % Loop through each data point to calculate the mean vector
    for i = 1:N
        mean_vector = mean_vector + amplitudes(i) * exp(1i * phases(i));
    end
    
    % Calculate the mean vector length by dividing by the total number of data points
    mean_vector_length = abs(mean_vector) / N;
    
    % The mean vector length serves as the Modulation Index (MI)
    MVL = mean_vector_length;

    %Mean vector degree
    MVangle = angle(mean_vector); % This gives the argument (angle) of the mean vector

end