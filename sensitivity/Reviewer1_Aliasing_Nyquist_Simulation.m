%% Reviewer 1: Nyquist / aliasing simulation for a 250-Hz ripple
% Self-contained demonstration of how a 250-Hz ripple is represented at
% 2500, 1000, 500, and 200 Hz.  At 200 Hz the ripple is above Nyquist and
% aliases to 50 Hz.  At 500 Hz it lies exactly at the Nyquist limit, so it
% has only two samples per cycle and is not a robust sampling rate for
% waveform- or phase-based ripple analyses.
%
% The last panel shows the appropriate alternative at 200 Hz: an
% anti-alias low-pass filter removes the 250-Hz component before sampling;
% it cannot preserve a 250-Hz ripple at that acquisition rate.

clear; close all; clc;

rippleHz = 250;
sampleRates = [2500, 1000, 500, 200];
durationSec = 2;
zoomSec = 0.040;
phaseRad = pi/4;       % avoids the special all-zero sine samples at 500 Hz

% A small 12-Hz component makes the anti-alias-filter outcome intuitive.
sourceFs = 10000;
tSource = 0:1/sourceFs:durationSec-1/sourceFs;
xSource = sin(2*pi*rippleHz*tSource + phaseRad) + ...
          0.20*sin(2*pi*12*tSource);

fprintf('250-Hz ripple: Nyquist sampling-rate requirement is > %g Hz.\n', ...
    2*rippleHz);
fprintf('Rate (Hz) | Nyquist (Hz) | Apparent ripple frequency (Hz) | Interpretation\n');
fprintf('----------|--------------|--------------------------------|----------------\n');

figure('Color', 'w', 'Name', 'Raw sampling of a 250-Hz ripple', ...
    'Position', [80 80 1250 760]);
tiledlayout(numel(sampleRates), 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for k = 1:numel(sampleRates)
    fs = sampleRates(k);
    t = 0:1/fs:durationSec-1/fs;
    x = sin(2*pi*rippleHz*t + phaseRad) + 0.20*sin(2*pi*12*t);
    fAlias = abs(rippleHz - round(rippleHz/fs)*fs);
    if fAlias == 0
        interpretation = 'DC / complete folding';
    elseif fs == 2*rippleHz
        interpretation = 'exact Nyquist limit (2 samples/cycle)';
    elseif fs > 2*rippleHz
        interpretation = 'passes Nyquist';
    else
        interpretation = 'ALIASES below Nyquist';
    end
    fprintf('%9g | %12g | %30g | %s\n', fs, fs/2, fAlias, interpretation);

    nexttile;
    sourceIdx = tSource <= zoomSec;
    sampleIdx = t <= zoomSec;
    plot(tSource(sourceIdx)*1000, xSource(sourceIdx), '-', ...
        'Color', [0.75 0.75 0.75], 'LineWidth', 1); hold on;
    stem(t(sampleIdx)*1000, x(sampleIdx), 'filled', 'MarkerSize', 3, ...
        'Color', [0.05 0.28 0.62], 'LineWidth', 0.8);
    xlim([0 zoomSec]*1000); ylim([-1.35 1.35]); grid on;
    ylabel('Amplitude');
    title(sprintf('%g Hz sampling (Nyquist = %g Hz)', fs, fs/2));
    if k == numel(sampleRates), xlabel('Time (ms)'); end
    legend({'Underlying signal', 'Samples'}, 'Location', 'northeast');

    nexttile;
    [f, amplitude] = oneSidedAmplitude(x, fs);
    plot(f, amplitude, 'k-', 'LineWidth', 1.2); hold on;
    xline(fs/2, '--r', 'Nyquist', 'LabelVerticalAlignment', 'bottom');
    xlim([0 350]); ylim([0 1.1]); grid on;
    xlabel('Frequency (Hz)'); ylabel('Amplitude');
    title(sprintf('Raw sampled spectrum: 250 Hz appears at %g Hz', fAlias));
end

sgtitle('A 250-Hz ripple is validly sampled only above 500 Hz');

% Demonstrate proper pre-sampling anti-alias filtering for the invalid
% 200-Hz case. A 90-Hz cutoff is safely below the 100-Hz Nyquist frequency.
targetFs = 200;
antiAliasCutoffHz = 90;
[b, a] = butter(6, antiAliasCutoffHz/(sourceFs/2), 'low');
xFiltered = filtfilt(b, a, xSource);
decimationFactor = sourceFs/targetFs;
xAt200Raw = xSource(1:decimationFactor:end);
xAt200Filtered = xFiltered(1:decimationFactor:end);

figure('Color', 'w', 'Name', 'Correct anti-alias filtering before 200-Hz sampling', ...
    'Position', [160 140 1100 410]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
[fRaw, ampRaw] = oneSidedAmplitude(xAt200Raw, targetFs);
[fFiltered, ampFiltered] = oneSidedAmplitude(xAt200Filtered, targetFs);
plot(fRaw, ampRaw, 'Color', [0.80 0.18 0.18], 'LineWidth', 1.4); hold on;
plot(fFiltered, ampFiltered, 'Color', [0.10 0.45 0.20], 'LineWidth', 1.4);
xline(targetFs/2, '--k', '200-Hz Nyquist');
xlim([0 110]); ylim([0 1.1]); grid on;
xlabel('Frequency (Hz)'); ylabel('Amplitude');
legend({'No anti-alias filter: 250 Hz folds to 50 Hz', ...
    '90-Hz anti-alias filter: ripple removed'}, 'Location', 'northeast');
title('At 200 Hz, filtering prevents a false 50-Hz component');

nexttile;
plot(tSource(tSource <= zoomSec)*1000, xSource(tSource <= zoomSec), ...
    'Color', [0.75 0.75 0.75], 'LineWidth', 1); hold on;
plot(tSource(tSource <= zoomSec)*1000, xFiltered(tSource <= zoomSec), ...
    'Color', [0.10 0.45 0.20], 'LineWidth', 1.2);
grid on; xlim([0 zoomSec]*1000); ylim([-1.35 1.35]);
xlabel('Time (ms)'); ylabel('Amplitude');
legend({'Original: 12 + 250 Hz', 'After 90-Hz anti-alias low-pass'}, ...
    'Location', 'northeast');
title('The anti-alias filter necessarily removes the 250-Hz ripple');

fprintf('\nConclusion: 2500 and 1000 Hz pass Nyquist for a 250-Hz ripple.\n');
fprintf('500 Hz is the theoretical boundary, and 200 Hz aliases 250 Hz to 50 Hz.\n');

function [f, amplitude] = oneSidedAmplitude(x, fs)
%ONESIDEDAMPLITUDE One-sided amplitude spectrum without toolbox functions.
    n = numel(x);
    y = fft(x - mean(x));
    amplitude = abs(y/n);
    amplitude = amplitude(1:floor(n/2)+1);
    if numel(amplitude) > 2
        amplitude(2:end-1) = 2*amplitude(2:end-1);
    end
    f = fs*(0:floor(n/2))/n;
end
