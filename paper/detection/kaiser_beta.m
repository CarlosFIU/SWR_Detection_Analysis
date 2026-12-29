function beta = kaiser_beta(cutoff_frequency, sampling_rate)
    % Calculate Kaiser-window shape parameter beta based on attenuation
    % requirements for a given cutoff frequency and sampling rate
    attenuation = 60; % Attenuation in dB
    delta_f = (sampling_rate / 2) - cutoff_frequency; % Transition bandwidth
    A = -20 * log10(delta_f / sampling_rate);
    if A > 50
        beta = 0.1102 * (A - 8.7);
    elseif A >= 21
        beta = 0.5842 * (A - 21) ^ 0.4 + 0.07886 * (A - 21);
    else
        beta = 0;
    end
end