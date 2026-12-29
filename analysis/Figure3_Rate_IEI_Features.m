%% ============================================================
% Fig4_Rate_IEI_Features_BestFits_BoxJitter.m
%
% Full script:
%   1) SWR rate per session (Foraging vs Memory)
%   2) IEI pooled across sessions (Foraging vs Memory)
%   3) Feature histograms with best-fit overlays
%
% STYLE:
%   - Rate + IEI: same boxplot/jitter style as your first boxplot figure
%   - Foraging = blue
%   - Memory    = red
%
% FITTING:
%   - Best family chosen by pooled AIC per feature
%   - Same chosen family then fit separately to Foraging and Memory
%   - Ripple duration fit uses a 50 ms shift:
%         fit on (RippleDuration - 50)
%     so the fitted support starts at 50 ms
%
% CONDITION RULE:
%   - Rows 11–16: full-session Memory
%   - Rows 25–49: split into ForagingEpoch + MemoryEpoch only if valid
%                 foraging/memory split times exist
%                 otherwise treat as full-session Memory
%   - All other rows: full-session Foraging
%
% EXPECTS IN WORKSPACE:
%   swrFiles, swrPath
%   trackingFiles, trackingPaths
%
% OPTIONAL:
%   epochInfoPath = swr_path('recording_notes.xlsx');
%% ============================================================

% clear; clc; close all;

%% ---------------- USER SETTINGS ----------------
if ~exist('epochInfoPath','var') || isempty(epochInfoPath)
    epochInfoPath = swr_path('recording_notes.xlsx');
end

assert(exist('swrFiles','var')==1 && exist('swrPath','var')==1, ...
    'Need swrFiles + swrPath in workspace');
assert(exist('trackingFiles','var')==1 && exist('trackingPaths','var')==1, ...
    'Need trackingFiles + trackingPaths in workspace');

if ischar(swrFiles), swrFiles = {swrFiles}; end
if ischar(trackingFiles), trackingFiles = {trackingFiles}; end

assert(numel(swrFiles)==numel(trackingFiles), ...
    'swrFiles and trackingFiles must match 1-to-1');

nSessions = numel(swrFiles);

% Condition logic
% seqRanges      = [11 16; 25 49];
% lateSplitRange = [25 49];
seqRanges      = [11 15; 16 40]; % for C + L only run
lateSplitRange = [16 40]; % for C + L only run
seqRanges(:,2)      = min(seqRanges(:,2), nSessions);
lateSplitRange(:,2) = min(lateSplitRange(:,2), nSessions);

% Colors
foragingColor = [0.10 0.50 0.80];
memoryColor   = [0.80 0.20 0.20];

% Box/jitter style
jitterWidth = 0.06;
dotSize     = 50;
dotAlpha    = 0.30;
boxW        = 0.14;

% Feature plot style
fontSizeAxes  = 18;
fontSizeTitle = 18;
nbinsHist     = 50;
histAlpha     = 0.35;
lineWidthFit  = 3;

% Fit settings
shiftRippleDur_ms = 50;
tryStableForFreq  = true;
tryStableForDur   = false;
xLimitsFreq       = [0 250];
xLimitsDur        = [0 400];

fprintf('Loaded sessions: %d\n', nSessions);
fprintf('Using sequence ranges: [%d %d] and [%d %d]\n', ...
    seqRanges(1,1), seqRanges(1,2), seqRanges(2,1), seqRanges(2,2));

%% ---------------- BUILD ANALYSIS UNITS ----------------
analysisUnits = build_task_analysis_units_epochaware( ...
    swrFiles, swrPath, trackingFiles, trackingPaths, epochInfoPath, ...
    seqRanges, lateSplitRange);

if isempty(analysisUnits)
    error('No analysis units were created.');
end

nUnits = numel(analysisUnits);

fprintf('\n===== Analysis Unit Summary =====\n');
fprintf('Total analysis units: %d\n', nUnits);
fprintf('Foraging units:       %d\n', sum([analysisUnits.conditionCode] == 0));
fprintf('Memory units:         %d\n', sum([analysisUnits.conditionCode] == 1));
fprintf('Split-derived units:  %d\n', sum([analysisUnits.isSplitDerived] == 1));

%% ---------------- STORAGE ----------------
session_rates_foraging = [];
session_rates_memory   = [];

all_iei_foraging = [];
all_iei_memory   = [];

feat = struct();
feat.SW_meanFreq_foraging = [];
feat.SW_meanFreq_memory   = [];
feat.R_meanFreq_foraging  = [];
feat.R_meanFreq_memory    = [];
feat.SW_dur_foraging      = [];
feat.SW_dur_memory        = [];
feat.R_dur_foraging       = [];
feat.R_dur_memory         = [];

%% ============================================================
% MAIN LOOP
%% ============================================================
for u = 1:nUnits
    currentUnit = analysisUnits(u);

    fprintf('\n--- Analysis unit %d/%d | row %d | %s | %s ---\n', ...
        u, nUnits, currentUnit.originalSessionIndex, currentUnit.sessionID, currentUnit.conditionLabel);

    swrMat = load(currentUnit.swrFullPath);
    trkMat = load(currentUnit.trackingFullPath);

    if ~isfield(swrMat,'SWR_results')
        warning('No SWR_results in %s. Skipping.', currentUnit.swrFile);
        continue;
    end
    SWR_results = swrMat.SWR_results;

    TrackingData = [];
    if isfield(trkMat,'TrackingData')
        TrackingData = trkMat.TrackingData;
    else
        fn = fieldnames(trkMat);
        for k = 1:numel(fn)
            if isstruct(trkMat.(fn{k})) && isfield(trkMat.(fn{k}),'neural_time')
                TrackingData = trkMat.(fn{k});
                break;
            end
        end
    end

    if isempty(TrackingData) || ~isfield(TrackingData,'neural_time') || isempty(TrackingData.neural_time)
        warning('Could not find TrackingData.neural_time in %s. Skipping.', currentUnit.trackingFile);
        continue;
    end

    epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, TrackingData.neural_time);
    epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd,   TrackingData.neural_time);

    if ~(isfinite(epochStart) && isfinite(epochEnd)) || epochEnd <= epochStart
        warning('Invalid epoch bounds for unit %d. Skipping.', u);
        continue;
    end

    % -------- unique events --------
    [uniqueEvents, fs_lfp] = get_unique_events_from_SWR_results(SWR_results);

    if isempty(uniqueEvents)
        warning('No events found in analysis unit %d.', u);
        continue;
    end

    % Clip unique events to the epoch
    eventTimes = indices_to_seconds_epochsplit(uniqueEvents, fs_lfp, TrackingData.neural_time(1));
    validMask = eventTimes(:,1) >= epochStart & eventTimes(:,2) <= epochEnd;
    uniqueEventsEpoch = uniqueEvents(validMask,:);
    eventTimesEpoch   = eventTimes(validMask,:);

    if isempty(uniqueEventsEpoch)
        warning('No epoch-contained events found in analysis unit %d.', u);
        continue;
    end

    % -------- rate --------
    sessionDur_s = epochEnd - epochStart;
    sessionRate  = size(uniqueEventsEpoch,1) / sessionDur_s;

    if currentUnit.conditionCode == 0
        session_rates_foraging(end+1,1) = sessionRate;
    else
        session_rates_memory(end+1,1)   = sessionRate;
    end

    % -------- IEI --------
    iei_s = diff(eventTimesEpoch(:,1));
    iei_s = iei_s(:);

    if currentUnit.conditionCode == 0
        all_iei_foraging = [all_iei_foraging; iei_s];
    else
        all_iei_memory   = [all_iei_memory; iei_s];
    end

    % -------- features --------
    featSess = extract_features_Fig2Pooled(SWR_results);

    if currentUnit.conditionCode == 0
        feat.SW_meanFreq_foraging = [feat.SW_meanFreq_foraging; featSess.SW_mean_freq(:)];
        feat.R_meanFreq_foraging  = [feat.R_meanFreq_foraging;  featSess.BP_mean_freq(:)];
        feat.SW_dur_foraging      = [feat.SW_dur_foraging;      featSess.SW_Duration(:)];
        feat.R_dur_foraging       = [feat.R_dur_foraging;       featSess.Ripple_Duration(:)];
    else
        feat.SW_meanFreq_memory = [feat.SW_meanFreq_memory; featSess.SW_mean_freq(:)];
        feat.R_meanFreq_memory  = [feat.R_meanFreq_memory;  featSess.BP_mean_freq(:)];
        feat.SW_dur_memory      = [feat.SW_dur_memory;      featSess.SW_Duration(:)];
        feat.R_dur_memory       = [feat.R_dur_memory;       featSess.Ripple_Duration(:)];
    end
end

%% ---------------- CLEAN FEATURE ARRAYS ----------------
fieldsToClean = fieldnames(feat);
for i = 1:numel(fieldsToClean)
    x = feat.(fieldsToClean{i});
    feat.(fieldsToClean{i}) = x(isfinite(x));
end

% Convert durations to ms if they look like seconds
if median([feat.SW_dur_foraging; feat.SW_dur_memory], 'omitnan') < 10
    feat.SW_dur_foraging = feat.SW_dur_foraging * 1000;
    feat.SW_dur_memory   = feat.SW_dur_memory   * 1000;
    feat.R_dur_foraging  = feat.R_dur_foraging  * 1000;
    feat.R_dur_memory    = feat.R_dur_memory    * 1000;
end

%% ============================================================
% 1) SWR RATE BOXPLOT
%% ============================================================
figure('Color','w');
hold on;

pos = [1.00 1.30];

boxplot(session_rates_foraging, 'Positions', pos(1), 'Colors', 'k', 'Widths', boxW, 'Symbol', '');
boxplot(session_rates_memory,   'Positions', pos(2), 'Colors', 'k', 'Widths', boxW, 'Symbol', '');

set(findobj(gca, 'Tag', 'Box'),     'LineWidth', 1.5, 'Color', 'k');
set(findobj(gca, 'Tag', 'Whisker'), 'LineWidth', 1.5, 'Color', 'k');
set(findobj(gca, 'Tag', 'Cap'),     'LineWidth', 1.5, 'Color', 'k');

medianColorMap = [foragingColor; memoryColor];
color_boxplot_medians_by_position_epochsplit(gca, pos, medianColorMap);

plotJitteredDots(gca, pos(1), session_rates_foraging, foragingColor, jitterWidth, dotSize, dotAlpha);
plotJitteredDots(gca, pos(2), session_rates_memory,   memoryColor,   jitterWidth, dotSize, dotAlpha);

xticks(pos);
xticklabels({'Foraging','Memory'});
ylabel('SWR Rate (events/s)');
title('SWR Rate per Session');
set(gca,'FontSize',16);

xlim([0.85 1.45]);

[p_rate, testRateName] = compare_groups_auto_simple(session_rates_foraging, session_rates_memory);
fprintf('\n=== SWR Rate comparison ===\n');
fprintf('Foraging: n=%d | mean=%.6g | median=%.6g\n', ...
    numel(session_rates_foraging), mean(session_rates_foraging), median(session_rates_foraging));
fprintf('Memory:   n=%d | mean=%.6g | median=%.6g\n', ...
    numel(session_rates_memory), mean(session_rates_memory), median(session_rates_memory));
fprintf('%s p = %.6g\n', testRateName, p_rate);

yl = ylim;
rateY = yl(1) + 0.85*(yl(2)-yl(1));
add_pairwise_p_horizontal_epochsplit(gca, pos(1), pos(2), rateY, p_rate, 'F vs M');

%% ============================================================
% 2) IEI BOXPLOT
%% ============================================================
figure('Color','w');
hold on;

pos = [1.00 1.30];

boxplot(all_iei_foraging, 'Positions', pos(1), 'Colors', 'k', 'Widths', boxW, 'Symbol', '');
boxplot(all_iei_memory,   'Positions', pos(2), 'Colors', 'k', 'Widths', boxW, 'Symbol', '');

set(findobj(gca, 'Tag', 'Box'),     'LineWidth', 1.5, 'Color', 'k');
set(findobj(gca, 'Tag', 'Whisker'), 'LineWidth', 1.5, 'Color', 'k');
set(findobj(gca, 'Tag', 'Cap'),     'LineWidth', 1.5, 'Color', 'k');

medianColorMap = [foragingColor; memoryColor];
color_boxplot_medians_by_position_epochsplit(gca, pos, medianColorMap);

plotJitteredDots(gca, pos(1), all_iei_foraging, foragingColor, jitterWidth, dotSize, dotAlpha);
plotJitteredDots(gca, pos(2), all_iei_memory,   memoryColor,   jitterWidth, dotSize, dotAlpha);

xticks(pos);
xticklabels({'Foraging','Memory'});
ylabel('IEI (s)');
title('Inter-Event Intervals');
set(gca,'FontSize',16);

xlim([0.85 1.45]);

[p_iei, testIEIName] = compare_groups_auto_simple(all_iei_foraging, all_iei_memory);
fprintf('\n=== IEI comparison ===\n');
fprintf('Foraging: n=%d | mean=%.6g | median=%.6g\n', ...
    numel(all_iei_foraging), mean(all_iei_foraging), median(all_iei_foraging));
fprintf('Memory:   n=%d | mean=%.6g | median=%.6g\n', ...
    numel(all_iei_memory), mean(all_iei_memory), median(all_iei_memory));
fprintf('%s p = %.6g\n', testIEIName, p_iei);

yl = ylim;
ieiY = yl(1) + 0.85*(yl(2)-yl(1));
add_pairwise_p_horizontal_epochsplit(gca, pos(1), pos(2), ieiY, p_iei, 'F vs M');

%% ============================================================
% 3) FEATURES WITH BEST FITTING
%% ============================================================
featureDefs = struct([]);

featureDefs(1).name   = 'SW Mean Frequency';
featureDefs(1).F      = feat.SW_meanFreq_foraging;
featureDefs(1).M      = feat.SW_meanFreq_memory;
featureDefs(1).type   = 'frequency';
featureDefs(1).shift  = 0;
featureDefs(1).xlabel = 'Frequency (Hz)';
featureDefs(1).xlim   = xLimitsFreq;

featureDefs(2).name   = 'SW Duration';
featureDefs(2).F      = feat.SW_dur_foraging;
featureDefs(2).M      = feat.SW_dur_memory;
featureDefs(2).type   = 'duration';
featureDefs(2).shift  = 0;
featureDefs(2).xlabel = 'Duration (ms)';
featureDefs(2).xlim   = xLimitsDur;

featureDefs(3).name   = 'Ripple Mean Frequency';
featureDefs(3).F      = feat.R_meanFreq_foraging;
featureDefs(3).M      = feat.R_meanFreq_memory;
featureDefs(3).type   = 'frequency';
featureDefs(3).shift  = 0;
featureDefs(3).xlabel = 'Frequency (Hz)';
featureDefs(3).xlim   = xLimitsFreq;

featureDefs(4).name   = 'Ripple Duration';
featureDefs(4).F      = feat.R_dur_foraging;
featureDefs(4).M      = feat.R_dur_memory;
featureDefs(4).type   = 'duration';
featureDefs(4).shift  = shiftRippleDur_ms;
featureDefs(4).xlabel = 'Duration (ms)';
featureDefs(4).xlim   = xLimitsDur;

% Pick best family from pooled AIC
for k = 1:numel(featureDefs)
    pooledData = [featureDefs(k).F; featureDefs(k).M];

    if strcmpi(featureDefs(k).type,'frequency')
        candidateFamilies = {'lognormal','gamma'};
        if tryStableForFreq
            candidateFamilies = [{'stable'} candidateFamilies];
        end
    else
        candidateFamilies = {'gamma','lognormal'};
        if tryStableForDur
            candidateFamilies = [{'stable'} candidateFamilies];
        end
    end

    [bestFamily, summaryTbl] = choose_best_family(pooledData, candidateFamilies, featureDefs(k).shift);
    featureDefs(k).bestFamily = bestFamily;
    featureDefs(k).summaryTbl = summaryTbl;

    [fitF, statsF] = fit_one_family(featureDefs(k).F, bestFamily, featureDefs(k).shift);
    [fitM, statsM] = fit_one_family(featureDefs(k).M, bestFamily, featureDefs(k).shift);
    featureDefs(k).fitF   = fitF;
    featureDefs(k).fitM   = fitM;
    featureDefs(k).statsF = statsF;
    featureDefs(k).statsM = statsM;

    fprintf('\n=== %s ===\n', featureDefs(k).name);
    disp(summaryTbl)
    fprintf('Best family: %s\n', bestFamily);
    fprintf('Foraging: AIC=%.4f | logL=%.4f | n=%d\n', statsF.AIC, statsF.logL, statsF.n);
    fprintf('Memory:   AIC=%.4f | logL=%.4f | n=%d\n', statsM.AIC, statsM.logL, statsM.n);
end

figure('Color','w');
tiles = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

for k = 1:numel(featureDefs)
    nexttile; hold on;

    xF = featureDefs(k).F(:);
    xM = featureDefs(k).M(:);

    histogram(xF, nbinsHist, 'Normalization','pdf', ...
        'FaceColor', foragingColor, 'FaceAlpha', histAlpha, ...
        'EdgeColor', 'k');

    histogram(xM, nbinsHist, 'Normalization','pdf', ...
        'FaceColor', memoryColor, 'FaceAlpha', histAlpha, ...
        'EdgeColor', 'k');

    xx = linspace(featureDefs(k).xlim(1), featureDefs(k).xlim(2), 700);
    yyF = eval_fit_pdf(xx, featureDefs(k).fitF, featureDefs(k).bestFamily, featureDefs(k).shift);
    yyM = eval_fit_pdf(xx, featureDefs(k).fitM, featureDefs(k).bestFamily, featureDefs(k).shift);

    plot(xx, yyF, '-', 'Color', foragingColor, 'LineWidth', lineWidthFit);
    plot(xx, yyM, '-', 'Color', memoryColor,   'LineWidth', lineWidthFit);

    title(featureDefs(k).name, 'FontSize', fontSizeTitle, 'FontWeight','bold');
    xlabel(featureDefs(k).xlabel, 'FontSize', fontSizeAxes, 'FontWeight','bold');

    % Only left plots get the y-axis label
    if ismember(k, [1 3])
        ylabel('Probability Density', 'FontSize', fontSizeAxes, 'FontWeight','bold');
    else
        ylabel('');
    end

    set(gca,'FontSize',fontSizeAxes);
    xlim(featureDefs(k).xlim);

    [pFeat, testFeatName] = compare_groups_auto_simple(xF, xM);
    fprintf('%s: %s p = %.6e\n', featureDefs(k).name, testFeatName, pFeat);
end

legend({'Foraging','Memory','Foraging Fit','Memory Fit'}, ...
    'Box','off', 'Location','best');

%% ============================================================
% HELPERS
%% ============================================================

function [uniqueEvents, fs] = get_unique_events_from_SWR_results(SWR_results)
    allEvents = [];
    fs = NaN;

    for ch = 1:numel(SWR_results)
        if isfield(SWR_results(ch),'Samplingrate') && ~isempty(SWR_results(ch).Samplingrate)
            fs = SWR_results(ch).Samplingrate;
        end
        if isfield(SWR_results(ch),'Indices') && ~isempty(SWR_results(ch).Indices)
            idx = SWR_results(ch).Indices;
            if isnumeric(idx) && size(idx,2) >= 2
                allEvents = [allEvents; idx(:,1:2)];
            end
        end
    end

    if isempty(allEvents) || isnan(fs)
        uniqueEvents = [];
        if isnan(fs), fs = 1000; end
        return;
    end

    allEvents = sortrows(allEvents,1);
    uniqueEvents = [];
    for i = 1:size(allEvents,1)
        if isempty(uniqueEvents) || allEvents(i,1) > uniqueEvents(end,2)
            uniqueEvents = [uniqueEvents; allEvents(i,:)];
        else
            uniqueEvents(end,2) = max(uniqueEvents(end,2), allEvents(i,2));
        end
    end
end

function eventTimes = indices_to_seconds_epochsplit(uniqueEvents, fs_lfp, t0)
    if nargin < 3 || isempty(t0)
        t0 = 0;
    end
    eventTimes = [t0 + (double(uniqueEvents(:,1))-1)/fs_lfp, ...
                  t0 + (double(uniqueEvents(:,2))-1)/fs_lfp];
end

function feat = extract_features_Fig2Pooled(SWR_results)
    feat.SW_mean_freq    = [];
    feat.BP_mean_freq    = [];
    feat.SW_Duration     = [];
    feat.Ripple_Duration = [];

    for ch = 1:numel(SWR_results)
        if ~isfield(SWR_results(ch),'Features') || isempty(SWR_results(ch).Features)
            continue;
        end
        F = SWR_results(ch).Features;

        if isfield(F,'SW_mean_freq') && ~isempty(F.SW_mean_freq)
            feat.SW_mean_freq = [feat.SW_mean_freq; F.SW_mean_freq(:)];
        end
        if isfield(F,'BP_mean_freq') && ~isempty(F.BP_mean_freq)
            feat.BP_mean_freq = [feat.BP_mean_freq; F.BP_mean_freq(:)];
        end
        if isfield(F,'SW_Duration') && ~isempty(F.SW_Duration)
            feat.SW_Duration = [feat.SW_Duration; F.SW_Duration(:)];
        end
        if isfield(F,'Ripple_Duration') && ~isempty(F.Ripple_Duration)
            feat.Ripple_Duration = [feat.Ripple_Duration; F.Ripple_Duration(:)];
        end
    end
end

function [pValue, testName] = compare_groups_auto_simple(x1, x2)
    x1 = x1(:); x1 = x1(isfinite(x1));
    x2 = x2(:); x2 = x2(isfinite(x2));

    pNorm1 = NaN;
    pNorm2 = NaN;

    if numel(x1) >= 4 && std(x1) > 0
        [~, pNorm1] = lillietest(x1);
    end
    if numel(x2) >= 4 && std(x2) > 0
        [~, pNorm2] = lillietest(x2);
    end

    if ~isnan(pNorm1) && ~isnan(pNorm2) && pNorm1 > 0.05 && pNorm2 > 0.05
        [~, pValue] = ttest2(x1, x2);
        testName = 'ttest2';
    else
        pValue = ranksum(x1, x2);
        testName = 'ranksum';
    end
end

function plotJitteredDots(ax, xCenter, data, dotColor, jitterWidth, markerSize, alphaVal)
    data = data(:);
    data = data(isfinite(data));

    if isempty(data)
        return;
    end

    x = xCenter + (rand(size(data)) - 0.5) * 2 * jitterWidth;

    scatter(ax, x, data, markerSize, ...
        'MarkerFaceColor', dotColor, ...
        'MarkerEdgeColor', 'none', ...
        'MarkerFaceAlpha', alphaVal);
end

function color_boxplot_medians_by_position_epochsplit(ax, positions, colorMap)
    hMed = findobj(ax, 'Tag', 'Median');

    for k = 1:numel(hMed)
        xmid = mean(hMed(k).XData, 'omitnan');
        [~, idx] = min(abs(positions - xmid));

        hMed(k).Color = colorMap(idx, :);
        hMed(k).LineWidth = 3;
    end
end

function add_pairwise_p_horizontal_epochsplit(ax, x1, x2, y, pVal, labelText)

    if nargin < 6 || isempty(labelText)
        labelText = '';
    end

    plot(ax, [x1 x2], [y y], 'k-', 'LineWidth', 1.2);

    if isnan(pVal)
        pText = 'p = NaN';
    elseif pVal < 0.001
        pText = sprintf('p = %.2e', pVal);
    else
        pText = sprintf('p = %.3f', pVal);
    end

    if ~isempty(labelText)
        pText = sprintf('%s, %s', labelText, pText);
    end

    yl = ylim(ax);
    textOffset = 0.015 * (yl(2) - yl(1));

    text(ax, mean([x1 x2]), y + textOffset, pText, ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 11, ...
        'Color', 'k');
end

function [bestFamily, summaryTbl] = choose_best_family(x, families, shiftVal)
    famNames = strings(numel(families),1);
    AICs     = nan(numel(families),1);
    logLs    = nan(numel(families),1);
    ns       = nan(numel(families),1);

    for i = 1:numel(families)
        fam = families{i};
        try
            [~, stats] = fit_one_family(x, fam, shiftVal);
            famNames(i) = string(fam);
            AICs(i)     = stats.AIC;
            logLs(i)    = stats.logL;
            ns(i)       = stats.n;
        catch
            famNames(i) = string(fam);
            AICs(i)     = inf;
            logLs(i)    = -inf;
            ns(i)       = nan;
        end
    end

    summaryTbl = table(famNames, AICs, logLs, ns, ...
        'VariableNames', {'Family','AIC','logL','n'});
    [~, idx] = min(AICs);
    bestFamily = char(famNames(idx));
end

function [fitObj, stats] = fit_one_family(x, familyName, shiftVal)
    x = x(:);
    x = x(isfinite(x));

    if shiftVal ~= 0
        xFit = x - shiftVal;
    else
        xFit = x;
    end

    if strcmpi(familyName,'stable')
        xUse = xFit;
    else
        xUse = xFit(xFit > 0);
    end

    if isempty(xUse)
        error('No valid samples left after preprocessing.');
    end

    switch lower(familyName)
        case 'gamma'
            pd = fitdist(xUse, 'Gamma');
            logL = sum(log(pdf(pd, xUse)));
            k = 2;
            params = struct('a', pd.a, 'b', pd.b, 'shift', shiftVal);
            fitObj = struct('type','gamma','pd',pd,'shift',shiftVal);

        case 'lognormal'
            pd = fitdist(xUse, 'Lognormal');
            logL = sum(log(pdf(pd, xUse)));
            k = 2;
            params = struct('mu', pd.mu, 'sigma', pd.sigma, 'shift', shiftVal);
            fitObj = struct('type','lognormal','pd',pd,'shift',shiftVal);

        case 'stable'
            pd = fitdist(xUse, 'Stable');
            logL = sum(log(pdf(pd, xUse)));
            k = 4;
            params = struct('alpha', pd.alpha, 'beta', pd.beta, ...
                            'gam', pd.gam, 'delta', pd.delta, ...
                            'shift', shiftVal);
            fitObj = struct('type','stable','pd',pd,'shift',shiftVal);

        otherwise
            error('Unsupported family: %s', familyName);
    end

    n = numel(xUse);
    AIC = 2*k - 2*logL;

    stats = struct();
    stats.AIC    = AIC;
    stats.logL   = logL;
    stats.n      = n;
    stats.params = params;
end

function yy = eval_fit_pdf(xx, fitObj, familyName, shiftVal)
    xx = xx(:)';
    xEval = xx - shiftVal;
    yy = nan(size(xx));

    switch lower(familyName)
        case 'gamma'
            valid = xEval > 0;
            yy(valid) = pdf(fitObj.pd, xEval(valid));
            yy(~valid) = 0;

        case 'lognormal'
            valid = xEval > 0;
            yy(valid) = pdf(fitObj.pd, xEval(valid));
            yy(~valid) = 0;

        case 'stable'
            yy = pdf(fitObj.pd, xEval);

        otherwise
            error('Unsupported family in eval_fit_pdf.');
    end
end

function analysisUnits = build_task_analysis_units_epochaware( ...
    swrFiles, swrPath, trackingFiles, trackingPaths, epochInfoPath, seqRanges, lateSplitRange)

    swrFiles      = make_cellstr_epochsplit(swrFiles);
    trackingFiles = make_cellstr_epochsplit(trackingFiles);
    trackingPaths = make_cellstr_epochsplit(trackingPaths);

    if ischar(swrPath) || isstring(swrPath)
        swrPathCell = repmat({char(string(swrPath))}, numel(swrFiles), 1);
    elseif iscell(swrPath)
        swrPathCell = make_cellstr_epochsplit(swrPath);
    else
        error('swrPath must be char/string or cell.');
    end

    analysisUnits = struct( ...
        'swrFile', {}, 'swrFullPath', {}, 'swrPath', {}, ...
        'trackingFile', {}, 'trackingFullPath', {}, 'trackingPath', {}, ...
        'sessionID', {}, 'subject', {}, ...
        'conditionCode', {}, 'conditionLabel', {}, ...
        'epochLabel', {}, 'epochStart', {}, 'epochEnd', {}, ...
        'isSplitDerived', {}, 'originalSessionIndex', {});

    epochMeta = [];
    if exist(epochInfoPath, 'file') == 2
        try
            epochMeta = readcell(epochInfoPath);
        catch
            warning('Could not read epoch split file: %s', epochInfoPath);
        end
    else
        warning('Epoch split file not found: %s', epochInfoPath);
    end

    nSessions = numel(swrFiles);

    for s = 1:nSessions
        swrName   = swrFiles{s};
        swrDir    = swrPathCell{s};
        trackName = trackingFiles{s};
        trackPath = trackingPaths{s};

        combo = [swrName ' ' trackName ' ' trackPath];
        sessionID = extract_session_id_epochsplit(combo);
        subject   = infer_subject_epochsplit(combo);

        inSeqRange      = is_in_ranges_epochsplit(s, seqRanges, nSessions);
        inLateSplitZone = is_in_ranges_epochsplit(s, lateSplitRange, nSessions);

        [forageStart, memoryStart] = lookup_epoch_starts_epochsplit(epochMeta, sessionID);

        if ~inSeqRange
            analysisUnits(end+1) = make_task_unit_epochsplit( ...
                swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                0, 'Foraging', 'ForagingFull', -inf, inf, false, s);

        else
            if inLateSplitZone && isfinite(forageStart) && isfinite(memoryStart) && (memoryStart > forageStart)
                analysisUnits(end+1) = make_task_unit_epochsplit( ...
                    swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                    0, 'Foraging', 'ForagingEpoch', forageStart, memoryStart, true, s);

                analysisUnits(end+1) = make_task_unit_epochsplit( ...
                    swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                    1, 'Memory Alternation', 'MemoryEpoch', memoryStart, inf, true, s);
            else
                analysisUnits(end+1) = make_task_unit_epochsplit( ...
                    swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                    1, 'Memory Alternation', 'MemoryFull', -inf, inf, false, s);
            end
        end
    end
end

function unit = make_task_unit_epochsplit( ...
    swrName, swrDir, trackName, trackPath, sessionID, subject, ...
    conditionCode, conditionLabel, epochLabel, epochStart, epochEnd, isSplitDerived, originalSessionIndex)

    unit.swrFile = swrName;
    unit.swrFullPath = fullfile(swrDir, swrName);
    unit.swrPath = swrDir;

    unit.trackingFile = trackName;
    unit.trackingFullPath = fullfile(trackPath, trackName);
    unit.trackingPath = trackPath;

    unit.sessionID = sessionID;
    unit.subject   = subject;

    unit.conditionCode  = conditionCode;
    unit.conditionLabel = conditionLabel;
    unit.epochLabel     = epochLabel;
    unit.epochStart     = epochStart;
    unit.epochEnd       = epochEnd;
    unit.isSplitDerived = isSplitDerived;
    unit.originalSessionIndex = originalSessionIndex;
end

function tf = is_in_ranges_epochsplit(idx, ranges, nSessions)
    tf = false;
    for r = 1:size(ranges,1)
        a = ranges(r,1);
        b = min(ranges(r,2), nSessions);
        if idx >= a && idx <= b
            tf = true;
            return;
        end
    end
end

function out = make_cellstr_epochsplit(x)
    if ischar(x)
        out = {x};
    elseif isstring(x)
        out = cellstr(x);
    elseif iscell(x)
        out = cellfun(@char, cellfun(@string, x, 'UniformOutput', false), 'UniformOutput', false);
    else
        error('Input must be char, string, or cell.');
    end
end

function sessionID = extract_session_id_epochsplit(textIn)
    tokens = regexp(char(string(textIn)), '(\d{6})', 'tokens', 'once');
    if isempty(tokens)
        sessionID = '';
    else
        sessionID = tokens{1};
    end
end

function subject = infer_subject_epochsplit(textIn)
    s = lower(char(string(textIn)));
    if contains(s, 'pb')
        subject = 'PB';
    elseif contains(s, 'l_seq') || contains(s, 'leop') || ~isempty(regexp(s, '(^|[^a-z])l([^a-z]|$)', 'once'))
        subject = 'L';
    elseif contains(s, 'cel') || ~isempty(regexp(s, '(^|[^a-z])c([^a-z]|$)', 'once'))
        subject = 'C';
    else
        subject = 'UNK';
    end
end

function [forageStart, memoryStart] = lookup_epoch_starts_epochsplit(epochMeta, sessionID)
    forageStart = NaN;
    memoryStart = NaN;

    if isempty(epochMeta) || isempty(sessionID)
        return;
    end

    sessionCol = epochMeta(:,1);
    rowIdx = [];

    for r = 2:size(epochMeta,1)
        candidate = normalize_session_id_epochsplit(sessionCol{r});
        if strcmp(candidate, sessionID)
            rowIdx = r;
            break;
        end
    end

    if isempty(rowIdx)
        return;
    end

    if size(epochMeta,2) >= 6
        forageStart = parse_epoch_value_epochsplit(epochMeta{rowIdx,6});
    end

    if size(epochMeta,2) >= 7
        memoryStart = parse_epoch_value_epochsplit(epochMeta{rowIdx,7});
    end
end

function sessionID = normalize_session_id_epochsplit(val)
    if isnumeric(val)
        if isempty(val) || all(isnan(val(:)))
            sessionID = '';
        else
            sessionID = sprintf('%06d', round(val(1)));
        end
        return;
    end

    s = strtrim(char(string(val)));
    if isempty(s) || strcmpi(s,'<missing>') || strcmpi(s,'NA')
        sessionID = '';
        return;
    end

    digitsOnly = regexp(s, '\d+', 'match');
    if isempty(digitsOnly)
        sessionID = '';
        return;
    end

    token = digitsOnly{1};
    if numel(token) >= 6
        sessionID = token(1:6);
    else
        sessionID = sprintf('%06d', str2double(token));
    end
end

function value = parse_epoch_value_epochsplit(x)
    if isnumeric(x)
        if isempty(x) || isnan(x)
            value = NaN;
        else
            value = double(x);
        end
    else
        s = strtrim(char(string(x)));
        if isempty(s) || strcmpi(s,'NA') || strcmpi(s,'NaN') || strcmpi(s,'<missing>')
            value = NaN;
        else
            value = str2double(s);
            if isnan(value)
                value = NaN;
            end
        end
    end
end

function epochStart = resolve_epoch_start_epochsplit(epochStartIn, neural_time)
    if isempty(epochStartIn) || ~isfinite(epochStartIn)
        epochStart = neural_time(1);
    else
        epochStart = max(epochStartIn, neural_time(1));
    end
end

function epochEnd = resolve_epoch_end_epochsplit(epochEndIn, neural_time)
    if isempty(epochEndIn) || ~isfinite(epochEndIn)
        epochEnd = neural_time(end);
    else
        epochEnd = min(epochEndIn, neural_time(end));
    end
end