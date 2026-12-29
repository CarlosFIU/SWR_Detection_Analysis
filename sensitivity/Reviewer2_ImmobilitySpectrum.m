%% Reviewer 2: multi-session immobility spectral analysis
% Select all processed SWR session MAT files exactly as in the Figure 2E
% workflow.  The script then asks for the matching LFP-sample immobility mask
% for each session, and writes one result per session plus a cross-session
% summary.  Each session remains its own statistical unit.
clear; clc;
thisDir = fileparts(mfilename('fullpath'));
outputDir = fullfile(thisDir, 'Reviewer2_immobility_spectrum_output');
if ~exist(outputDir, 'dir'); mkdir(outputDir); end

[swrFiles, swrPath] = uigetfile({'*.mat','SWR result MAT files (*.mat)'}, ...
    'Select processed SWR result files for Reviewer 2', 'MultiSelect', 'on');
if isequal(swrFiles, 0); return; end
if ischar(swrFiles); swrFiles = {swrFiles}; end

sessionSummary = table();
for session = 1:numel(swrFiles)
    [maskFile, maskPath] = uigetfile({'*.mat','Immobility-mask MAT files (*.mat)'}, ...
        sprintf('Select immobility mask for %s', swrFiles{session}));
    if isequal(maskFile, 0)
        warning('No immobility mask selected for %s; session skipped.', swrFiles{session});
        continue;
    end
    results = analyzeSingleSession(fullfile(swrPath, swrFiles{session}), fullfile(maskPath, maskFile), outputDir);
    bandText = bandsToText(results.significantBandsHz);
    sessionSummary = [sessionSummary; table(string(swrFiles{session}), height(results.epochInfo), ...
        results.peakFrequencyHz, string(bandText), 'VariableNames', ...
        {'SourceFile','ImmobilityEpochCount','PeakFrequencyHz','FDRSupportedBandsHz'})]; %#ok<AGROW>
end
if ~isempty(sessionSummary)
    stamp = datestr(now,'yyyymmdd_HHMMSS');
    writetable(sessionSummary, fullfile(outputDir, ['Reviewer2_allSessions_summary_' stamp '.csv']));
end

function results = analyzeSingleSession(swrMatPath, immobilityMatPath, outputDir)
% analyzeSingleSession
% Unbiased 50-350 Hz spectrum from ALL immobility-only LFP epochs.
% No SWR, ripple, or ripple-centred windows are used to choose samples.
%
% swrMatPath: one processed MAT containing SWR_results. The voltage and
%             Samplingrate fields are read from each channel.
% immobilityMatPath: MAT containing either:
%   immobilityMask      logical vector, one element per LFP sample, OR
%   immobilityIntervals Nx2 start/end sample indices (inclusive).
% outputDir: destination for CSV, MAT, PNG and PDF results.
%
D = load(swrMatPath, 'SWR_results');
M = load(immobilityMatPath);
assert(isfield(D,'SWR_results'), 'SWR MAT must contain SWR_results.');

cfg.epochSeconds = 5;       % independent observations for inference
cfg.welchWindowSeconds = 1;
cfg.welchOverlapFraction = 0.5;
cfg.frequencyHz = 50:0.5:350;
cfg.alphaFDR = 0.05;

allLogPSD = []; frequencies = [];
epochInfo = table();
for ch = 1:numel(D.SWR_results)
    x = D.SWR_results(ch);
    if ~isfield(x,'voltage') || ~isfield(x,'Samplingrate'); continue; end
    signal = double(x.voltage(:)); Fs = x.Samplingrate;
    mask = resolveMask(M, numel(signal));
    epochSamples = round(cfg.epochSeconds * Fs);
    starts = immobilityEpochStarts(mask, epochSamples);
    for e = 1:numel(starts)
        segment = signal(starts(e):starts(e)+epochSamples-1);
        nWin = round(cfg.welchWindowSeconds*Fs);
        nOverlap = round(cfg.welchOverlapFraction*nWin);
        [Pxx, f] = pwelch(segment, hamming(nWin), nOverlap, cfg.frequencyHz, Fs);
        allLogPSD(end+1,:) = log10(Pxx(:))'; %#ok<AGROW>
        frequencies = f(:)';
        epochInfo = [epochInfo; table(ch, starts(e), starts(e)+epochSamples-1, ...
            'VariableNames',{'Channel','StartSample','EndSample'})]; %#ok<AGROW>
    end
end
assert(~isempty(allLogPSD), 'No complete 5-s immobility epochs were found. Check the mask and sampling alignment.');

% Aperiodic reference is fitted independently to every immobility epoch;
% significance is tested on residual, not raw power, across all 50-350 Hz bins.
logF = log10(frequencies);
residual = zeros(size(allLogPSD));
for e = 1:size(allLogPSD,1)
    coef = polyfit(logF, allLogPSD(e,:), 1);
    residual(e,:) = allLogPSD(e,:) - polyval(coef, logF);
end
[~,p] = ttest(residual, 0, 'Dim', 1, 'Tail', 'right');
q = benjaminiHochberg(p);
meanResidual = mean(residual,1);
significant = q < cfg.alphaFDR & meanResidual > 0;
bands = contiguousBands(frequencies, significant);

spectrum = table(frequencies(:), mean(allLogPSD,1)', std(allLogPSD,[],1)', ...
    meanResidual(:), p(:), q(:), significant(:), ...
    'VariableNames', {'FrequencyHz','MeanLog10PSD','SDLog10PSD','MeanAperiodicResidual','PValue','QValue','FDRSignificant'});
[~,peakIndex] = max(meanResidual .* significant);
if isempty(bands); peakHz = NaN; else; peakHz = frequencies(peakIndex); end
results = struct('config',cfg,'spectrum',spectrum,'significantBandsHz',bands, ...
    'peakFrequencyHz',peakHz,'epochInfo',epochInfo,'sourceSWRMat',swrMatPath,'sourceMaskMat',immobilityMatPath);

[~,base,~] = fileparts(swrMatPath); stamp = datestr(now,'yyyymmdd_HHMMSS');
save(fullfile(outputDir, [base '_Reviewer2_ImmobilitySpectrum_' stamp '.mat']), 'results', '-v7.3');
writetable(spectrum, fullfile(outputDir, [base '_Reviewer2_ImmobilitySpectrum_' stamp '.csv']));
plotSpectrum(frequencies, allLogPSD, meanResidual, significant, bands, outputDir, base, stamp);
fprintf('Reviewer 2 spectrum complete: %d independent immobility epochs; peak = %.1f Hz.\n', size(allLogPSD,1), peakHz);
end

function mask = resolveMask(M, nSamples)
if isfield(M,'immobilityMask')
    mask = logical(M.immobilityMask(:));
    assert(numel(mask)==nSamples, 'immobilityMask length must equal the LFP sample count.');
elseif isfield(M,'immobilityIntervals')
    mask = false(nSamples,1);
    for k = 1:size(M.immobilityIntervals,1)
        bounds = max(1,min(nSamples,round(M.immobilityIntervals(k,:))));
        mask(bounds(1):bounds(2)) = true;
    end
else
    error('Mask MAT needs immobilityMask or immobilityIntervals (sample indices).');
end
end

function starts = immobilityEpochStarts(mask, epochSamples)
d = diff([false; mask; false]); startsRun = find(d==1); endsRun = find(d==-1)-1;
starts = [];
for k = 1:numel(startsRun)
    possible = startsRun(k):epochSamples:(endsRun(k)-epochSamples+1);
    starts = [starts; possible(:)]; %#ok<AGROW>
end
end

function q = benjaminiHochberg(p)
[ps,idx] = sort(p(:)); m = numel(ps); qSorted = ps .* m ./ (1:m)';
qSorted = min(1, flipud(cummin(flipud(qSorted)))); q = zeros(size(p(:))); q(idx) = qSorted; q = reshape(q,size(p));
end

function bands = contiguousBands(f, isSignificant)
d = diff([false, isSignificant, false]); start = find(d==1); stop = find(d==-1)-1;
bands = [f(start)' f(stop)'];
end

function textValue = bandsToText(bands)
if isempty(bands)
    textValue = 'None';
    return;
end
parts = strings(size(bands,1),1);
for k = 1:size(bands,1)
    parts(k) = sprintf('%.1f-%.1f Hz', bands(k,1), bands(k,2));
end
textValue = strjoin(parts, '; ');
end

function plotSpectrum(f, logPsd, residual, significant, bands, outDir, base, stamp)
fig = figure('Color','w','Position',[100 100 950 700]);
subplot(2,1,1); hold on;
mu = mean(logPsd,1); se = std(logPsd,[],1)/sqrt(size(logPsd,1));
fill([f fliplr(f)], [mu-se fliplr(mu+se)], [0.75 0.82 0.95], 'EdgeColor','none');
plot(f,mu,'b','LineWidth',1.5); xlim([50 350]); xlabel('Frequency (Hz)'); ylabel('log_{10} PSD');
title('All immobility-only epochs (not event locked)'); grid on;
subplot(2,1,2); hold on; plot(f,residual,'k','LineWidth',1.25); yline(0,':');
scatter(f(significant),residual(significant),12,[0.75 0 0],'filled');
for k = 1:size(bands,1); xline(bands(k,1),'--r'); xline(bands(k,2),'--r'); end
xlim([50 350]); xlabel('Frequency (Hz)'); ylabel('Aperiodic residual (log_{10} PSD)');
title('FDR-significant positive spectral bins'); grid on;
exportgraphics(fig, fullfile(outDir,[base '_Reviewer2_ImmobilitySpectrum_' stamp '.png']),'Resolution',300);
exportgraphics(fig, fullfile(outDir,[base '_Reviewer2_ImmobilitySpectrum_' stamp '.pdf']),'ContentType','vector');
end
