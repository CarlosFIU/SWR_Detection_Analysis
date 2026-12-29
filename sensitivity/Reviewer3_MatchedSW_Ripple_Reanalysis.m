%% Reviewer 3: matched sharp-wave and ripple criteria reanalysis
% This is a re-quantification of ALREADY DETECTED SWRs; it never searches the
% full signal for new events. For each stored SWR, the stored ripple bounds are
% retained and the sharp-wave bounds are redetected in SharpWavepass locally.
%
% The original detector used clipped Hilbert power, Kaiser smoothing, a 2-SD
% sharp-wave start and a 1-SD return. Here the sharp-wave start is 3 SD and its
% end is the subsequent 1-SD return, exactly matching the ripple criterion.
% Both sharp waves and ripples are then required to be 50-300 ms before their
% Figure-2 frequency and duration distributions are fit.
%
% Run the LOAD ONCE section only if `sessions` is not already in the workspace.
% Then run the REANALYSE section. No full-session output is saved.

clc;

cfg.swStartThresholdSD = 3;
cfg.returnThresholdSD = 1;
cfg.componentDurationLimitsMs = [50 300];
cfg.localPaddingMs = 250;       % bounds are redetected only near stored SWRs
cfg.mergeGapMs = 5;
cfg.minSWAmplitude_uV = 25;
cfg.maxSWRDurationMs = 300;

%% LOAD ONCE (skip this section when `sessions` is already loaded)
% The catalogue is the same multi-session source used by the Figure 2 scripts.
if ~exist('sessions','var') || isempty(sessions)
    catalogueFile = swr_path('catalogue.mat');
    P = swr_catalogue(catalogueFile, 'swrPath', 'swrFiles');
    assert(all(isfield(P,{'swrPath','swrFiles'})), 'Path catalogue has an unexpected schema.');
    swrPath = char(P.swrPath);
    swrFiles = P.swrFiles(:);
    if isstring(swrFiles); swrFiles = cellstr(swrFiles); end
    sessions = repmat(struct('name','', 'SWR',[]), numel(swrFiles), 1);
    fprintf('Loading %d sessions from the session path catalogue...\n', numel(swrFiles));
    for s = 1:numel(swrFiles)
        fprintf('  [Load %d/%d] %s\n', s, numel(swrFiles), swrFiles{s}); drawnow;
        D = load(fullfile(swrPath, swrFiles{s}), 'SWR_results');
        if isfield(D,'SWR_results')
            sessions(s).name = swrFiles{s};
            sessions(s).SWR = D.SWR_results;
        end
    end
    clear P D swrPath swrFiles s catalogueFile
else
    fprintf('Using %d SWR sessions already loaded in the workspace; no files reloaded.\n', numel(sessions));
end

%% REANALYSE ALREADY DETECTED EVENTS (safe to rerun; uses `sessions` above)
% Re-state the criteria so this section can be run independently after loading.
cfg.swStartThresholdSD = 3;
cfg.returnThresholdSD = 1;
cfg.componentDurationLimitsMs = [50 300];
cfg.localPaddingMs = 250;
cfg.mergeGapMs = 5;
cfg.minSWAmplitude_uV = 25;
cfg.maxSWRDurationMs = 300;
allRows = table(); auditRows = table();
fprintf('\nReviewer 3: applying matched 3-SD / 1-SD component criteria to %d loaded sessions...\n', numel(sessions));
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'detection'));
assert(exist('kaiser_beta','file')==2, 'kaiser_beta.m must be on the MATLAB path before running this section.');
for s = 1:numel(sessions)
    if ~isfield(sessions(s),'SWR') || isempty(sessions(s).SWR); continue; end
    fprintf('  [Analysis %d/%d] %s\n',s,numel(sessions),sessions(s).name); drawnow;
    [featureRows, audit] = redetectKnownSWRs(sessions(s).SWR, sessions(s).name, cfg);
    allRows = [allRows; featureRows]; %#ok<AGROW>
    auditRows = [auditRows; audit]; %#ok<AGROW>
end

if isempty(allRows)
    error('No events met the matched-criteria rule. Check that the selected files use the expected SWR_results schema.');
end

summary = makeFigure2EPlots(allRows, cfg);

fprintf('\n============================================================\n');
fprintf('PASTEABLE REVIEWER 3 RESULTS: MATCHED COMPONENT CRITERIA\n');
fprintf('============================================================\n');
fprintf('Stored SWRs assessed: %d; retained after matched criteria: %d (%.1f%%).\n', ...
    sum(auditRows.OriginalEventCount), height(allRows), 100*height(allRows)/sum(auditRows.OriginalEventCount));
disp(summary)
fprintf('Both components: 3-SD onset and 1-SD return; both duration limited to %g-%g ms.\n', cfg.componentDurationLimitsMs);
fprintf('`allRows`, `auditRows`, and `summary` remain in the workspace; no large data file was saved.\n');

function [rows, audit] = redetectKnownSWRs(SWR_results, sourceName, cfg)
rows = table();
audit = table();
required = {'Bandpass','SharpWavepass','Indices','SWR_Ripple_Indices','Samplingrate'};

for ch = 1:numel(SWR_results)
    x = SWR_results(ch);
    missing = required(~isfield(x, required));
    if ~isempty(missing)
        warning('%s channel %d skipped: missing %s.', sourceName, ch, strjoin(missing, ', '));
        continue;
    end
    Fs = double(x.Samplingrate);
    parentIndices = asNx2(x.Indices);
    rippleIndices = asNx2(x.SWR_Ripple_Indices);
    oldN = min(size(parentIndices, 1), size(rippleIndices, 1));
    if oldN == 0
        audit = [audit; table(string(sourceName), ch, 0, 0, 0, 0, ...
            'VariableNames', {'SourceFile','Channel','OriginalEventCount','RetainedEventCount','No3SDSW','DurationOrUnionRejected'})]; %#ok<AGROW>
        continue
    end
    if size(parentIndices,1) ~= size(rippleIndices,1)
        warning('%s channel %d: parent and ripple index counts differ (%d vs %d); using first %d paired entries.', ...
            sourceName, ch, size(parentIndices,1), size(rippleIndices,1), oldN);
    end
    nRejectedNoSW = 0; nRejectedCriteria = 0; retained = 0;
    for ev = 1:oldN
        ripple = round(rippleIndices(ev,:));
        parent = round(parentIndices(ev,:));
        if any(~isfinite([ripple parent])) || ripple(1) < 1 || parent(1) < 1 || ...
                ripple(2) > numel(x.Bandpass) || parent(2) > numel(x.SharpWavepass) || ...
                ripple(2) <= ripple(1) || parent(2) <= parent(1)
            nRejectedCriteria = nRejectedCriteria + 1; continue
        end
        [sw, found] = localSWBounds(x.SharpWavepass, parent, ripple, Fs, cfg);
        if ~found
            nRejectedNoSW = nRejectedNoSW + 1; continue;
        end
        swDurMs = 1000 * diff(sw) / Fs;
        rippleDurMs = 1000 * diff(ripple) / Fs;
        unionBounds = [min([sw(1), ripple(1)]), max([sw(2), ripple(2)])];
        unionDurMs = 1000 * diff(unionBounds) / Fs;
        componentOK = swDurMs >= cfg.componentDurationLimitsMs(1) && swDurMs <= cfg.componentDurationLimitsMs(2) && ...
            rippleDurMs >= cfg.componentDurationLimitsMs(1) && rippleDurMs <= cfg.componentDurationLimitsMs(2);
        if ~componentOK || unionDurMs > cfg.maxSWRDurationMs
            nRejectedCriteria = nRejectedCriteria + 1; continue;
        end
        rows = [rows; eventRow(sourceName, ch, ev, x, sw, ripple, unionBounds, Fs)]; %#ok<AGROW>
        retained = retained + 1;
    end
    audit = [audit; table(string(sourceName), ch, oldN, retained, nRejectedNoSW, nRejectedCriteria, ...
        'VariableNames', {'SourceFile','Channel','OriginalEventCount','RetainedEventCount','No3SDSW','DurationOrUnionRejected'})]; %#ok<AGROW>
end
end

function [sw, found] = localSWBounds(swSignal, oldParent, ripple, Fs, cfg)
pad = round(cfg.localPaddingMs/1000 * Fs);
lo = max(1, min(oldParent(1), ripple(1)) - pad);
hi = min(numel(swSignal), max(oldParent(2), ripple(2)) + pad);
% Legacy channels may store the signal as a row vector.  Use a column vector
% throughout so logical threshold crossings have a consistent N-by-1 shape.
segment = double(swSignal(lo:hi));
segment = segment(:);
sw = [NaN NaN]; found = false;
if numel(segment) < 400; return; end
power = abs(hilbert(segment)).^2;
clipHi = mean(power) + 5*std(power);
powerClipped = min(power, clipHi);
% This reproduces the detector smoothing while changing only the SW start threshold.
beta = kaiser_beta(40, Fs); coeff = kaiser(129, beta); coeff = coeff/sum(coeff);
smoothed = filtfilt(coeff, 1, powerClipped);
startThreshold = cfg.swStartThresholdSD * std(smoothed);
returnThreshold = cfg.returnThresholdSD * std(smoothed);
starts = find(power > startThreshold & [true; power(1:end-1) <= startThreshold]);
ends = find(power <= returnThreshold & [false; power(1:end-1) > returnThreshold]);
candidate = zeros(0,2);
for k = 1:numel(starts)
    e = ends(find(ends > starts(k), 1, 'first'));
    if isempty(e); e = numel(power); end
    candidate(end+1,:) = [starts(k) e]; %#ok<AGROW>
end
if isempty(candidate); return; end
gap = round(cfg.mergeGapMs/1000 * Fs);
candidate = mergeIntervals(candidate, gap);
keep = false(size(candidate,1),1);
for k = 1:size(candidate,1)
    keep(k) = max(abs(segment(candidate(k,1):candidate(k,2)))) > cfg.minSWAmplitude_uV;
end
candidate = candidate(keep,:);
if isempty(candidate); return; end
    % Retain only the threshold excursion associated with the stored SWR.
    % Overlap with the stored parent is preferred; otherwise choose the closest
    % candidate to its centre, so no unrelated sharp wave is substituted.
    parentLocal = oldParent - lo + 1;
    overlapsParent = candidate(:,1) <= parentLocal(2) & candidate(:,2) >= parentLocal(1);
    if any(overlapsParent); candidate = candidate(overlapsParent,:); end
    rippleCentre = mean(ripple) - lo + 1;
    [~, best] = min(abs(mean(candidate,2) - rippleCentre));
sw = candidate(best,:) + lo - 1;
found = true;
end

function merged = mergeIntervals(intervals, maxGap)
intervals = sortrows(intervals); merged = intervals(1,:);
for k = 2:size(intervals,1)
    if intervals(k,1) - merged(end,2) <= maxGap
        merged(end,2) = max(merged(end,2), intervals(k,2));
    else
        merged(end+1,:) = intervals(k,:); %#ok<AGROW>
    end
end
end

function row = eventRow(sourceName, ch, ev, x, sw, ripple, parent, Fs)
swData = double(x.SharpWavepass(sw(1):sw(2)));
rippleData = double(x.Bandpass(ripple(1):ripple(2)));
row = table(string(sourceName), ch, ev, sw(1), sw(2), ripple(1), ripple(2), parent(1), parent(2), ...
    1000*diff(sw)/Fs, 1000*diff(ripple)/Fs, mean(abs(hilbert(swData)).^2), ...
    mean(abs(hilbert(rippleData)).^2), meanInstantaneousFrequency(swData, Fs), meanInstantaneousFrequency(rippleData, Fs), ...
    'VariableNames', {'SourceFile','Channel','OriginalEvent','SWStart','SWEnd','RippleStart','RippleEnd','SWRStart','SWREnd', ...
    'SW_Duration_ms','Ripple_Duration_ms','SW_Power','Ripple_Power','SW_mean_freq_Hz','Ripple_mean_freq_Hz'});
end

function f = meanInstantaneousFrequency(signal, Fs)
phase = unwrap(angle(hilbert(signal)));
f = mean(abs(Fs/(2*pi)*diff(phase)), 'omitnan');
end

function summary = makeFigure2EPlots(T, cfg)
vars = {'SW_mean_freq_Hz','Ripple_mean_freq_Hz','SW_Duration_ms','Ripple_Duration_ms'};
labels = {'Sharp-wave mean frequency (Hz)','Ripple mean frequency (Hz)','Sharp-wave duration (ms)','Ripple duration (ms)'};
colours = {[0 0 0.50],[0.50 0 0.13]};
summary = table();
figure('Color','w','Position',[100 100 1050 780]);
for k = 1:4
    x = T.(vars{k}); x = x(isfinite(x) & x > 0);
    component = 1 + mod(k-1,2);
    if k <= 2; subplot(2,1,1); else; subplot(2,1,2); end
    hold on; histogram(x, 50, 'Normalization','pdf', 'FaceColor',colours{component}, ...
        'FaceAlpha',0.30, 'EdgeColor','none');
    [modelName, parameters] = plotRequestedDistributionFit(x, k <= 2, k, colours{component});
    summary = [summary; table(string(vars{k}), string(modelName), numel(x), mean(x), median(x), std(x), ...
        prctile(x,25), prctile(x,75), parameters(1), parameters(2), parameters(3), parameters(4), ...
        'VariableNames', {'Measure','Distribution','N','Mean','Median','SD','Q1','Q3','Parameter1','Parameter2','Parameter3','Parameter4'})]; %#ok<AGROW>
end
subplot(2,1,1); grid on; xlabel('Mean frequency (Hz)'); ylabel('Probability density'); xlim([0 250]);
legend({'Sharp-wave','Sharp-wave stable fit','Ripple','Ripple stable fit'},'Location','best');
title('Mean-frequency distributions');
subplot(2,1,2); grid on; xlabel('Duration (ms)'); ylabel('Probability density'); xlim([50 300]);
legend({'Sharp-wave','Sharp-wave gamma fit','Ripple','Ripple shifted-gamma fit'},'Location','best');
title('Duration distributions');
sgtitle(sprintf('Reviewer 3 matched-criteria reanalysis (both components: %g SD onset, %g SD return, %g-%g ms)', ...
    cfg.swStartThresholdSD, cfg.returnThresholdSD, cfg.componentDurationLimitsMs));
end

function [modelName, parameters] = plotRequestedDistributionFit(x, useStable, panelNumber, colour)
% Match the original Figure 2E model families: stable for frequency, Gamma for duration.
parameters = [NaN NaN NaN NaN];
try
    if useStable
        d = fitdist(x, 'stable');
        xi = linspace(min(x), max(x), 500); plot(xi, pdf(d,xi), 'Color',colour, 'LineWidth',1.8);
        parameters = d.Params; modelName = 'Stable';
    else
        % Figure 2 used a shifted Gamma fit for ripple duration because the
        % minimum allowed duration is 50 ms. Apply the identical shift here.
        if panelNumber == 4
            d = fitdist(max(x - 50, eps), 'Gamma');
            xi = linspace(min(x), max(x), 500); plot(xi, pdf(d,xi-50), 'Color',colour, 'LineWidth',1.8);
        else
            d = fitdist(x, 'Gamma');
            xi = linspace(min(x), max(x), 500); plot(xi, pdf(d,xi), 'Color',colour, 'LineWidth',1.8);
        end
        parameters(1:2) = [d.a d.b]; modelName = 'Gamma';
    end
catch fitException
    warning('Distribution fit failed (%s); plotted kernel density instead.', fitException.message);
    [f,xi] = ksdensity(x); plot(xi,f,'Color',colour,'LineWidth',1.8); modelName = 'KernelDensityFallback';
end
end

function ix = asNx2(ix)
% Legacy files sometimes store an empty vector rather than an N-by-2 matrix.
if isempty(ix); ix = zeros(0,2); return; end
if isvector(ix) && numel(ix) == 2; ix = reshape(ix,1,2); end
if size(ix,2) ~= 2
    warning('Index array is not N-by-2; treating it as empty.');
    ix = zeros(0,2);
end
end

function [files, paths] = cataloguePaths(C)
% Extract the processed-SWR paths from common catalogue layouts without a GUI.
fn = fieldnames(C); files = {}; paths = {};
for k = 1:numel(fn)
    v = C.(fn{k});
    if istable(v)
        names = lower(string(v.Properties.VariableNames));
        fcol = find(contains(names,'swr') & (contains(names,'file') | contains(names,'name')),1);
        pcol = find(contains(names,'swr') & contains(names,'path'),1);
        if isempty(fcol); fcol = find(contains(names,'file') | contains(names,'name'),1); end
        if isempty(pcol); pcol = find(contains(names,'path'),1); end
        if ~isempty(fcol) && ~isempty(pcol)
            files = cellstr(string(v{:,fcol})); paths = cellstr(string(v{:,pcol})); return
        end
    elseif isstruct(v)
        fields = lower(string(fieldnames(v)));
        ffield = find(contains(fields,'swr') & (contains(fields,'file') | contains(fields,'name')),1);
        pfield = find(contains(fields,'swr') & contains(fields,'path'),1);
        if isempty(ffield); ffield = find(contains(fields,'file') | contains(fields,'name'),1); end
        if isempty(pfield); pfield = find(contains(fields,'path'),1); end
        if ~isempty(ffield) && ~isempty(pfield)
            allFields = fieldnames(v);
            files = cellstr(string({v.(allFields{ffield})}));
            paths = cellstr(string({v.(allFields{pfield})})); return
        end
    end
end
error('Could not find SWR file/path columns in the session catalogue. Inspect its variable names and update cataloguePaths.');
end
