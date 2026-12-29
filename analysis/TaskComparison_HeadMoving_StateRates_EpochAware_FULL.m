%% ============================================================
% TASK COMPARISON ONLY: FORAGING vs MEMORY, EPOCH-AWARE
%
% Exact-method state-rate script using the SAME epoch-aware condition logic
% as Fig5_FULL_inScript_EpochAware_FIXED.m
%
% CONDITION RULE:
%   - Rows 11–16: full-session Memory
%   - Rows 25–49: split into ForagingEpoch + MemoryEpoch only if valid
%                 foraging/memory split times exist
%                 otherwise treat as full-session Memory
%   - All other rows: full-session Foraging
%
% TWO-STATE HEAD MOVEMENT DEFINITIONS:
%   Head Not Moving = fixation / no head movement epochs
%   Head Moving     = saccade / head movement epochs
%
% OUTPUTS:
%   - Per-analysis-unit table
%   - Raw rate values printed for Head Not Moving and Head Moving
%   - Statistical comparison for each head state: Foraging vs Memory
%   - Full pairwise comparisons across all 4 task/head-state groups
%   - 4 boxplots total: F/M for Head Not Moving and F/M for Head Moving
%% ============================================================

% clear; clc; close all;

%% ---------------- USER SETTINGS ----------------
epochInfoPath   = swr_path('recording_notes.xlsx');
sessionsToSkip  = [];      % original row indices to skip manually, e.g. 35
jitterWidth     = 0.06;
dotSize         = 12;
dotAlpha        = 0.30;

seqRanges      = [11 16; 25 49];
lateSplitRange = [25 49];

%% ---------------- SANITY CHECKS ----------------
assert(exist('swrFiles','var')==1 && exist('swrPath','var')==1, ...
    'Need swrFiles + swrPath in workspace');
assert(exist('trackingFiles','var')==1 && exist('trackingPaths','var')==1, ...
    'Need trackingFiles + trackingPaths in workspace');

if ischar(swrFiles), swrFiles = {swrFiles}; end
if ischar(trackingFiles), trackingFiles = {trackingFiles}; end

assert(numel(swrFiles)==numel(trackingFiles), ...
    'swrFiles and trackingFiles must match 1-to-1');
assert(numel(trackingPaths)==numel(trackingFiles), ...
    'trackingPaths must match trackingFiles');

nSessions = numel(swrFiles);
seqRanges(:,2)      = min(seqRanges(:,2), nSessions);
lateSplitRange(:,2) = min(lateSplitRange(:,2), nSessions);

fprintf('Loaded sessions: %d\n', nSessions);
fprintf('Using sequence ranges: [%d %d] and [%d %d]\n', ...
    seqRanges(1,1), seqRanges(1,2), seqRanges(2,1), seqRanges(2,2));
fprintf('Rows in late split zone: [%d %d]\n', lateSplitRange(1), lateSplitRange(2));
fprintf('Skipping original row(s): %s\n', mat2str(sessionsToSkip));

%% ---------------- BUILD ANALYSIS UNITS ----------------
analysisUnits = build_task_analysis_units_epochaware( ...
    swrFiles, swrPath, trackingFiles, trackingPaths, epochInfoPath, ...
    seqRanges, lateSplitRange);

if isempty(analysisUnits)
    error('No analysis units were created.');
end

if ~isempty(sessionsToSkip)
    keepMask = ~ismember([analysisUnits.originalSessionIndex], sessionsToSkip);
    analysisUnits = analysisUnits(keepMask);
end

nUnits = numel(analysisUnits);

fprintf('\n===== Analysis Unit Summary =====\n');
fprintf('Total analysis units: %d\n', nUnits);
fprintf('Foraging units:       %d\n', sum([analysisUnits.conditionCode] == 0));
fprintf('Memory units:         %d\n', sum([analysisUnits.conditionCode] == 1));
fprintf('Split-derived units:  %d\n', sum([analysisUnits.isSplitDerived] == 1));

unitSummary = table( ...
    (1:nUnits)', ...
    [analysisUnits.originalSessionIndex]', ...
    string({analysisUnits.sessionID})', ...
    string({analysisUnits.conditionLabel})', ...
    string({analysisUnits.epochLabel})', ...
    [analysisUnits.epochStart]', ...
    [analysisUnits.epochEnd]', ...
    [analysisUnits.isSplitDerived]', ...
    'VariableNames', {'AnalysisUnit','OriginalSessionRow','SessionID','Task','EpochLabel','EpochStart_s','EpochEnd_s','IsSplitDerived'});
disp(unitSummary);

%% ---------------- STORAGE: TWO HEAD STATES ----------------
totalTime_HeadNotMoving = zeros(nUnits,1);
totalTime_HeadMoving    = zeros(nUnits,1);

count_HeadNotMoving = zeros(nUnits,1);
count_HeadMoving    = zeros(nUnits,1);

Dur_HeadNotMoving = cell(nUnits,1);
Dur_HeadMoving    = cell(nUnits,1);

Monkey       = strings(nUnits,1);
Task         = strings(nUnits,1);
EpochLabel   = strings(nUnits,1);
SessionID    = strings(nUnits,1);
SWRFile      = strings(nUnits,1);
TrackingFile = strings(nUnits,1);
OriginalRow  = zeros(nUnits,1);
EpochStart_s = nan(nUnits,1);
EpochEnd_s   = nan(nUnits,1);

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

    Monkey(u)       = string(currentUnit.subject);
    Task(u)         = string(currentUnit.conditionLabel);
    EpochLabel(u)   = string(currentUnit.epochLabel);
    SessionID(u)    = string(currentUnit.sessionID);
    SWRFile(u)      = string(currentUnit.swrFile);
    TrackingFile(u) = string(currentUnit.trackingFile);
    OriginalRow(u)  = currentUnit.originalSessionIndex;
    EpochStart_s(u) = epochStart;
    EpochEnd_s(u)   = epochEnd;

    % ----- Head movement epochs only -----
    % Head Not Moving = fixation / no head movement epochs
    % Head Moving     = saccade / head movement epochs
    [~, start_end_sac, ~, start_end_fix, ~, ~, ~] = fixsacepoch(TrackingData);

    [start_end_fix, ~] = epochsToTime(start_end_fix, TrackingData.neural_time);
    [start_end_sac, ~] = epochsToTime(start_end_sac, TrackingData.neural_time);

    start_end_fix = clip_intervals_to_epoch_epochsplit(start_end_fix, epochStart, epochEnd);
    start_end_sac = clip_intervals_to_epoch_epochsplit(start_end_sac, epochStart, epochEnd);

    % ----- Head-state durations -----
    if ~isempty(start_end_fix)
        totalTime_HeadNotMoving(u) = sum(start_end_fix(:,2) - start_end_fix(:,1), 'omitnan');
    else
        totalTime_HeadNotMoving(u) = 0;
    end

    if ~isempty(start_end_sac)
        totalTime_HeadMoving(u) = sum(start_end_sac(:,2) - start_end_sac(:,1), 'omitnan');
    else
        totalTime_HeadMoving(u) = 0;
    end

    Dur_HeadNotMoving{u} = intervalDurations(start_end_fix);
    Dur_HeadMoving{u}    = intervalDurations(start_end_sac);

    % ----- SWR event assignment: Head Not Moving vs Head Moving -----
    minTime = epochStart;
    maxTime = epochEnd;

    cHeadNotMoving = 0;
    cHeadMoving    = 0;

    for ch = 1:numel(SWR_results)
        if ~isfield(SWR_results(ch),'Indices') || isempty(SWR_results(ch).Indices)
            continue;
        end
        if ~isfield(SWR_results(ch),'time') || isempty(SWR_results(ch).time)
            continue;
        end

        % EXACT-METHOD FIX: use each channel's time vector
        tSec_ch = double(SWR_results(ch).time(:)) / 1000;
        idxMat  = double(SWR_results(ch).Indices);

        idxMat(:,1) = max(idxMat(:,1), 1);
        idxMat(:,2) = min(idxMat(:,2), numel(tSec_ch));

        swrTimes = [tSec_ch(idxMat(:,1)), tSec_ch(idxMat(:,2))];

        validMask = (swrTimes(:,1) >= minTime) & (swrTimes(:,2) <= maxTime);
        swrTimes = swrTimes(validMask,:);

        for swrIdx = 1:size(swrTimes,1)
            swrStart = swrTimes(swrIdx,1);
            swrEnd   = swrTimes(swrIdx,2);

            timeInHeadNotMoving = 0;
            timeInHeadMoving    = 0;

            % ---- Head Not Moving: fixation/no-head-movement overlap ----
            for i = 1:size(start_end_fix,1)
                overlapSWR = max(0, min(swrEnd, start_end_fix(i,2)) - max(swrStart, start_end_fix(i,1)));
                if overlapSWR > 0
                    timeInHeadNotMoving = timeInHeadNotMoving + overlapSWR;
                end
            end

            % ---- Head Moving: saccade/head-movement overlap ----
            for i = 1:size(start_end_sac,1)
                overlapSWR = max(0, min(swrEnd, start_end_sac(i,2)) - max(swrStart, start_end_sac(i,1)));
                if overlapSWR > 0
                    timeInHeadMoving = timeInHeadMoving + overlapSWR;
                end
            end

            % Assign every SWR to whichever head state has the greatest overlap.
            % If both overlaps are zero, this preserves the old behavior by assigning to category 1.
            [~, categoryIdx] = max([timeInHeadNotMoving, timeInHeadMoving]);

            if categoryIdx == 1
                cHeadNotMoving = cHeadNotMoving + 1;
            elseif categoryIdx == 2
                cHeadMoving = cHeadMoving + 1;
            end
        end
    end

    count_HeadNotMoving(u) = cHeadNotMoving;
    count_HeadMoving(u)    = cHeadMoving;

    fprintf('  Head counts: HeadNotMoving=%d | HeadMoving=%d\n', cHeadNotMoving, cHeadMoving);
    fprintf('  Head times:  HeadNotMoving=%.3f s | HeadMoving=%.3f s\n', ...
        totalTime_HeadNotMoving(u), totalTime_HeadMoving(u));
end

%% ---------------- Head-state rates ----------------
rate_HeadNotMoving = count_HeadNotMoving ./ totalTime_HeadNotMoving;
rate_HeadMoving    = count_HeadMoving    ./ totalTime_HeadMoving;

rate_HeadNotMoving(~isfinite(rate_HeadNotMoving)) = 0;
rate_HeadMoving(~isfinite(rate_HeadMoving))       = 0;

%% ---------------- Table ----------------
T_taskCompare = table( ...
    (1:nUnits)', OriginalRow, SessionID, Monkey, Task, EpochLabel, SWRFile, TrackingFile, EpochStart_s, EpochEnd_s, ...
    totalTime_HeadNotMoving, totalTime_HeadMoving, ...
    count_HeadNotMoving, count_HeadMoving, ...
    rate_HeadNotMoving, rate_HeadMoving, ...
    'VariableNames', {'AnalysisUnit','OriginalRow','SessionID','Monkey','Task','EpochLabel','SWRFile','TrackingFile','EpochStart_s','EpochEnd_s', ...
                      'HeadNotMovingTime_s','HeadMovingTime_s', ...
                      'HeadNotMovingCount','HeadMovingCount', ...
                      'HeadNotMovingRate','HeadMovingRate'});

disp(' ');
disp('=== Per-analysis-unit task comparison table: Head Not Moving vs Head Moving ===');
disp(T_taskCompare);

%% ---------------- Split by task ----------------
isForaging = strcmpi(Task, "Foraging");
isMemory   = strcmpi(Task, "Memory Alternation");

if ~any(isForaging)
    error('No Foraging analysis units were identified.');
end

if ~any(isMemory)
    error('No Memory analysis units were identified.');
end

headNotMoving_F = rate_HeadNotMoving(isForaging);
headNotMoving_M = rate_HeadNotMoving(isMemory);

headMoving_F = rate_HeadMoving(isForaging);
headMoving_M = rate_HeadMoving(isMemory);

headNotMoving_F = headNotMoving_F(isfinite(headNotMoving_F));
headNotMoving_M = headNotMoving_M(isfinite(headNotMoving_M));
headMoving_F    = headMoving_F(isfinite(headMoving_F));
headMoving_M    = headMoving_M(isfinite(headMoving_M));

%% ---------------- Print raw rate values ----------------
disp(' ');
disp('=== Raw rate values by task and head state ===');

fprintf('Head Not Moving Foraging rates:\n%s\n', mat2str(headNotMoving_F(:)', 6));
fprintf('Head Not Moving Memory rates:\n%s\n\n', mat2str(headNotMoving_M(:)', 6));

fprintf('Head Moving Foraging rates:\n%s\n', mat2str(headMoving_F(:)', 6));
fprintf('Head Moving Memory rates:\n%s\n\n', mat2str(headMoving_M(:)', 6));

%% ---------------- Print total times and counts ----------------
disp(' ');
disp('=== Total time and SWR counts by task/head state ===');

fprintf('Foraging Head Not Moving: total time = %.6f s | total count = %d | pooled rate = %.6f events/s\n', ...
    sum(totalTime_HeadNotMoving(isForaging), 'omitnan'), ...
    sum(count_HeadNotMoving(isForaging), 'omitnan'), ...
    sum(count_HeadNotMoving(isForaging), 'omitnan') ./ sum(totalTime_HeadNotMoving(isForaging), 'omitnan'));

fprintf('Memory Head Not Moving:   total time = %.6f s | total count = %d | pooled rate = %.6f events/s\n', ...
    sum(totalTime_HeadNotMoving(isMemory), 'omitnan'), ...
    sum(count_HeadNotMoving(isMemory), 'omitnan'), ...
    sum(count_HeadNotMoving(isMemory), 'omitnan') ./ sum(totalTime_HeadNotMoving(isMemory), 'omitnan'));

fprintf('Foraging Head Moving:     total time = %.6f s | total count = %d | pooled rate = %.6f events/s\n', ...
    sum(totalTime_HeadMoving(isForaging), 'omitnan'), ...
    sum(count_HeadMoving(isForaging), 'omitnan'), ...
    sum(count_HeadMoving(isForaging), 'omitnan') ./ sum(totalTime_HeadMoving(isForaging), 'omitnan'));

fprintf('Memory Head Moving:       total time = %.6f s | total count = %d | pooled rate = %.6f events/s\n', ...
    sum(totalTime_HeadMoving(isMemory), 'omitnan'), ...
    sum(count_HeadMoving(isMemory), 'omitnan'), ...
    sum(count_HeadMoving(isMemory), 'omitnan') ./ sum(totalTime_HeadMoving(isMemory), 'omitnan'));

%% ---------------- Statistical comparisons ----------------
cmpHeadNotMoving = compare_task_groups_epochsplit(headNotMoving_F, headNotMoving_M);
cmpHeadMoving    = compare_task_groups_epochsplit(headMoving_F, headMoving_M);

disp(' ');
disp('=== Memory vs Foraging statistical comparisons ===');
print_task_comparison_epochsplit('Head Not Moving', headNotMoving_F, headNotMoving_M, cmpHeadNotMoving);
print_task_comparison_epochsplit('Head Moving', headMoving_F, headMoving_M, cmpHeadMoving);

%% ---------------- Full pairwise statistical comparisons across all 4 conditions ----------------
disp(' ');
disp('=== FULL PAIRWISE STATISTICAL COMPARISONS ACROSS ALL 4 CONDITIONS ===');

groupData = { ...
    headNotMoving_F, ...
    headNotMoving_M, ...
    headMoving_F, ...
    headMoving_M};

groupLabels = { ...
    'HeadNotMoving_Foraging', ...
    'HeadNotMoving_Memory', ...
    'HeadMoving_Foraging', ...
    'HeadMoving_Memory'};

AllPairwiseComparisons = build_all_pairwise_comparisons_epochsplit(groupData, groupLabels);

disp(AllPairwiseComparisons);

fprintf('\n----- Readable pairwise summary -----\n');
for k = 1:height(AllPairwiseComparisons)
    fprintf('%s vs %s\n', ...
        string(AllPairwiseComparisons.Group1(k)), ...
        string(AllPairwiseComparisons.Group2(k)));

    fprintf('  n1=%d | mean1=%.6f | median1=%.6f | std1=%.6f\n', ...
        AllPairwiseComparisons.n1(k), ...
        AllPairwiseComparisons.mean1(k), ...
        AllPairwiseComparisons.median1(k), ...
        AllPairwiseComparisons.std1(k));

    fprintf('  n2=%d | mean2=%.6f | median2=%.6f | std2=%.6f\n', ...
        AllPairwiseComparisons.n2(k), ...
        AllPairwiseComparisons.mean2(k), ...
        AllPairwiseComparisons.median2(k), ...
        AllPairwiseComparisons.std2(k));

    fprintf('  normality p: g1=%.6g | g2=%.6g\n', ...
        AllPairwiseComparisons.normP_1(k), ...
        AllPairwiseComparisons.normP_2(k));

    fprintf('  test=%s | p=%.6g | statistic=%.6f | Bonferroni p=%.6g\n\n', ...
        string(AllPairwiseComparisons.TestUsed(k)), ...
        AllPairwiseComparisons.pValue(k), ...
        AllPairwiseComparisons.TestStatistic(k), ...
        AllPairwiseComparisons.pValue_Bonferroni(k));
end

%% ---------------- Figure: 4 boxplots ----------------
foragingColor = [0.10 0.50 0.80];
memoryColor   = [0.80 0.20 0.20];

figure;
hold on;

pos = [1.00 1.30  2.10 2.40];

boxplot(headNotMoving_F, 'Positions', pos(1), 'Colors', 'k', 'Widths', 0.10, 'Symbol', '');
boxplot(headNotMoving_M, 'Positions', pos(2), 'Colors', 'k', 'Widths', 0.10, 'Symbol', '');

boxplot(headMoving_F, 'Positions', pos(3), 'Colors', 'k', 'Widths', 0.10, 'Symbol', '');
boxplot(headMoving_M, 'Positions', pos(4), 'Colors', 'k', 'Widths', 0.10, 'Symbol', '');

set(findobj(gca, 'Tag', 'Box'),     'LineWidth', 1.5, 'Color', 'k');
set(findobj(gca, 'Tag', 'Whisker'), 'LineWidth', 1.5, 'Color', 'k');
set(findobj(gca, 'Tag', 'Cap'),     'LineWidth', 1.5, 'Color', 'k');

medianColorMap = [foragingColor; memoryColor; ...
                  foragingColor; memoryColor];

color_boxplot_medians_by_position_epochsplit(gca, pos, medianColorMap);

plotJitteredDots(gca, pos(1), headNotMoving_F, foragingColor, jitterWidth, dotSize, dotAlpha);
plotJitteredDots(gca, pos(2), headNotMoving_M, memoryColor,   jitterWidth, dotSize, dotAlpha);

plotJitteredDots(gca, pos(3), headMoving_F, foragingColor, jitterWidth, dotSize, dotAlpha);
plotJitteredDots(gca, pos(4), headMoving_M, memoryColor,   jitterWidth, dotSize, dotAlpha);

xticks(pos);
xticklabels({'F','M','F','M'});

ylabel('SWR Rate (events/s)', 'FontSize', 12);
title('Foraging vs Memory SWR Rates: Head Not Moving vs Head Moving', 'FontSize', 14);
set(gca, 'FontSize', 18);

ymax = max([headNotMoving_F; headNotMoving_M; headMoving_F; headMoving_M; 0.1]);
ylim([0, ymax*1.30]);

yl = ylim;

text(mean(pos(1:2)), yl(1) - 0.08*(yl(2)-yl(1)), ...
    'Head Not Moving', ...
    'HorizontalAlignment','center', ...
    'FontSize', 14, ...
    'Clipping','off');

text(mean(pos(3:4)), yl(1) - 0.08*(yl(2)-yl(1)), ...
    'Head Moving', ...
    'HorizontalAlignment','center', ...
    'FontSize', 14, ...
    'Clipping','off');

add_pairwise_p_epochsplit(gca, pos(1), pos(2), headNotMoving_F, headNotMoving_M, cmpHeadNotMoving.p);
add_pairwise_p_epochsplit(gca, pos(3), pos(4), headMoving_F, headMoving_M, cmpHeadMoving.p);

hold off;

%% ---------------- Optional export ----------------
writetable(T_taskCompare, 'TaskComparison_HeadMoving_StateRates_EpochAware.xlsx');
writetable(AllPairwiseComparisons, 'TaskComparison_HeadMoving_AllPairwiseStats_EpochAware.xlsx');
%% ============================================================
% SPLIT ANALYSES BY INDEPENDENCE STRUCTURE
%
% UNPAIRED:
%   PB + C only
%   Full pairwise comparisons across:
%       1) HeadNotMoving_Foraging
%       2) HeadNotMoving_Memory
%       3) HeadMoving_Foraging
%       4) HeadMoving_Memory
%   Test rule:
%       if both groups normal -> ttest2
%       if either group non-normal -> Wilcoxon rank-sum
%
% PAIRED:
%   Leopold only
%   Full pairwise comparisons across the same 4 conditions,
%   paired by OriginalRow + SessionID.
%   Test rule:
%       if paired differences normal -> paired t-test
%       if paired differences non-normal -> Wilcoxon signed-rank
%% ============================================================

foragingColor = [0.10 0.50 0.80];
memoryColor   = [0.80 0.20 0.20];

%% ---------------- Build long table ----------------
Tlong = build_long_head_state_table_epochsplit(T_taskCompare);

disp(' ');
disp('=== Long-format table used for split analyses ===');
disp(Tlong);

%% ============================================================
% 1) UNPAIRED ANALYSIS: PB + C ONLY
%% ============================================================

isPBC = strcmpi(string(Tlong.Monkey), "PB") | strcmpi(string(Tlong.Monkey), "C");
T_unpaired = Tlong(isPBC, :);

groupOrder = [ ...
    "HeadNotMoving_Foraging"
    "HeadNotMoving_Memory"
    "HeadMoving_Foraging"
    "HeadMoving_Memory"];

groupLabelsPretty = { ...
    'Head Not Moving - Foraging', ...
    'Head Not Moving - Memory', ...
    'Head Moving - Foraging', ...
    'Head Moving - Memory'};

Stats_Unpaired_PBC = build_unpaired_pairwise_table_epochsplit(T_unpaired, groupOrder);

disp(' ');
disp('============================================================');
disp('PB + C UNPAIRED FULL PAIRWISE COMPARISONS');
disp('============================================================');
disp(Stats_Unpaired_PBC);

print_pairwise_table_readable_epochsplit(Stats_Unpaired_PBC);

plot_unpaired_four_group_figure_epochsplit( ...
    T_unpaired, groupOrder, groupLabelsPretty, Stats_Unpaired_PBC, ...
    foragingColor, memoryColor, jitterWidth, dotSize, dotAlpha, ...
    'PB + C: Unpaired Session-Level Comparisons');

%% ============================================================
% 2) PAIRED ANALYSIS: LEOPOLD ONLY
%% ============================================================

T_paired_wide_L = build_leopold_paired_wide_table_epochsplit(T_taskCompare);

disp(' ');
disp('============================================================');
disp('LEOPOLD PAIRED WIDE TABLE');
disp('============================================================');
disp(T_paired_wide_L);

Stats_Paired_Leopold = build_paired_pairwise_table_epochsplit(T_paired_wide_L, groupOrder);

disp(' ');
disp('============================================================');
disp('LEOPOLD PAIRED FULL PAIRWISE COMPARISONS');
disp('============================================================');
disp(Stats_Paired_Leopold);

print_pairwise_table_readable_epochsplit(Stats_Paired_Leopold);

plot_paired_four_group_figure_epochsplit( ...
    T_paired_wide_L, groupOrder, groupLabelsPretty, Stats_Paired_Leopold, ...
    foragingColor, memoryColor, dotSize, ...
    'Leopold: Paired Session-Level Comparisons');

%% ---------------- Export ----------------
writetable(T_taskCompare, 'TaskComparison_HeadMoving_StateRates_EpochAware.xlsx');
writetable(Tlong, 'TaskComparison_LongFormat_HeadMoving.xlsx');
writetable(Stats_Unpaired_PBC, 'TaskComparison_PB_C_Unpaired_AllPairwiseStats.xlsx');
writetable(T_paired_wide_L, 'TaskComparison_Leopold_PairedWideTable.xlsx');
writetable(Stats_Paired_Leopold, 'TaskComparison_Leopold_Paired_AllPairwiseStats.xlsx');
%% ============================================================
% HELPERS
%% ============================================================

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
            analysisUnits(end+1) = make_task_unit_epochsplit( ... %#ok<AGROW>
                swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                0, 'Foraging', 'ForagingFull', -inf, inf, false, s);

        else
            if inLateSplitZone && isfinite(forageStart) && isfinite(memoryStart) && (memoryStart > forageStart)
                analysisUnits(end+1) = make_task_unit_epochsplit( ... %#ok<AGROW>
                    swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                    0, 'Foraging', 'ForagingEpoch', forageStart, memoryStart, true, s);

                analysisUnits(end+1) = make_task_unit_epochsplit( ... %#ok<AGROW>
                    swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                    1, 'Memory Alternation', 'MemoryEpoch', memoryStart, inf, true, s);
            else
                analysisUnits(end+1) = make_task_unit_epochsplit( ... %#ok<AGROW>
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

function intervals = clip_intervals_to_epoch_epochsplit(intervals, epochStart, epochEnd)
    if isempty(intervals)
        return;
    end

    intervals(:,1) = max(intervals(:,1), epochStart);
    intervals(:,2) = min(intervals(:,2), epochEnd);

    keep = intervals(:,2) > intervals(:,1);
    intervals = intervals(keep,:);
end

function intervals = intersectIntervals(A, B)
    intervals = [];

    if isempty(A) || isempty(B)
        return;
    end

    A = sortrows(A,1);
    B = sortrows(B,1);

    i = 1;
    j = 1;

    while i <= size(A,1) && j <= size(B,1)
        s = max(A(i,1), B(j,1));
        e = min(A(i,2), B(j,2));

        if e > s
            intervals = [intervals; s e]; %#ok<AGROW>
        end

        if A(i,2) < B(j,2)
            i = i + 1;
        else
            j = j + 1;
        end
    end
end

function durs = intervalDurations(intervals)
    if isempty(intervals)
        durs = [];
    else
        durs = intervals(:,2) - intervals(:,1);
        durs = durs(durs > 0);
    end
end

function [E_t, mode] = epochsToTime(E, neural_time)
    mode = "empty";
    E_t = [];

    if isempty(E)
        return;
    end

    E = double(E);

    if size(E,2) == 2
        shape_mode = "Nx2";
    elseif size(E,1) == 2
        E = E.';
        shape_mode = "2xN->Nx2";
    else
        error('epochsToTime expected Nx2 or 2xN matrix, got %dx%d', size(E,1), size(E,2));
    end

    E = E(all(isfinite(E),2), :);

    if isempty(E)
        mode = shape_mode + "_empty_after_clean";
        return;
    end

    nt   = numel(neural_time);
    tmin = neural_time(1);
    tmax = neural_time(end);

    isIntegerish = all(abs(E(:) - round(E(:))) < 1e-6);
    inIndexRange = all(E(:) >= 1) && all(E(:) <= nt);
    fracInTimeRange = mean(E(:) >= tmin & E(:) <= tmax);

    if isIntegerish && inIndexRange
        idx1 = round(E(:,1));
        idx2 = round(E(:,2));

        idx1 = max(1, min(nt, idx1));
        idx2 = max(1, min(nt, idx2));

        E_t = [neural_time(idx1), neural_time(idx2)];
        mode = shape_mode + "_indices->time";

    elseif fracInTimeRange > 0.75
        E_t = E;
        mode = shape_mode + "_time";

    else
        E_t = E;
        mode = shape_mode + "_ambiguous_assumed_time";
    end

    swapMask = E_t(:,2) < E_t(:,1);
    if any(swapMask)
        E_t(swapMask,:) = [E_t(swapMask,2), E_t(swapMask,1)];
    end

    E_t(:,1) = max(tmin, min(tmax, E_t(:,1)));
    E_t(:,2) = max(tmin, min(tmax, E_t(:,2)));

    good = E_t(:,2) > E_t(:,1);
    E_t = E_t(good,:);

    E_t = sortrows(E_t,1);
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

function out = compare_task_groups_epochsplit(xF, xM)
    xF = xF(:);
    xM = xM(:);

    xF = xF(isfinite(xF));
    xM = xM(isfinite(xM));

    out.p = NaN;
    out.testName = "insufficient data";
    out.stat = NaN;
    out.normP_F = NaN;
    out.normP_M = NaN;

    if isempty(xF) || isempty(xM)
        return;
    end

    useT = false;

    if numel(xF) >= 4 && std(xF) > 0
        [~, out.normP_F] = lillietest(xF);
    end

    if numel(xM) >= 4 && std(xM) > 0
        [~, out.normP_M] = lillietest(xM);
    end

    if ~isnan(out.normP_F) && ~isnan(out.normP_M) && out.normP_F > 0.05 && out.normP_M > 0.05
        useT = true;
    end

    if useT
        [~, out.p, ~, stats] = ttest2(xF, xM);
        out.testName = "ttest2";
        out.stat = stats.tstat;
    else
        [out.p, ~, stats] = ranksum(xF, xM);
        out.testName = "ranksum";

        if isfield(stats, 'zval')
            out.stat = stats.zval;
        elseif isfield(stats, 'ranksum')
            out.stat = stats.ranksum;
        end
    end
end

function print_task_comparison_epochsplit(stateLabel, xF, xM, cmp)
    fprintf('%s\n', stateLabel);

    fprintf('  Foraging: n=%d | mean=%.6f | median=%.6f | std=%.6f\n', ...
        numel(xF), mean(xF), median(xF), std(xF));

    fprintf('  Memory:   n=%d | mean=%.6f | median=%.6f | std=%.6f\n', ...
        numel(xM), mean(xM), median(xM), std(xM));

    fprintf('  Normality p-values | Foraging=%.6g | Memory=%.6g\n', ...
        cmp.normP_F, cmp.normP_M);

    fprintf('  Test used: %s | p = %.6g | statistic = %.6f\n\n', ...
        cmp.testName, cmp.p, cmp.stat);
end

function add_pairwise_p_epochsplit(ax, x1, x2, y1, y2, pVal)
    ymax_pair = max([y1(:); y2(:); 0]);
    y = ymax_pair * 1.08 + 0.005;

    if y <= 0
        y = 0.02;
    end

    plot(ax, [x1 x1 x2 x2], [y-0.005 y y y-0.005], 'k-', 'LineWidth', 1.2);

    text(mean([x1 x2]), y + 0.005, sprintf('p = %.3g', pVal), ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 12, ...
        'Color', 'k');
end

function T = build_all_pairwise_comparisons_epochsplit(groupData, groupLabels)
    nGroups = numel(groupData);
    nComparisons = nchoosek(nGroups, 2);

    Group1 = strings(nComparisons,1);
    Group2 = strings(nComparisons,1);

    n1 = nan(nComparisons,1);
    n2 = nan(nComparisons,1);

    mean1 = nan(nComparisons,1);
    mean2 = nan(nComparisons,1);

    median1 = nan(nComparisons,1);
    median2 = nan(nComparisons,1);

    std1 = nan(nComparisons,1);
    std2 = nan(nComparisons,1);

    normP_1 = nan(nComparisons,1);
    normP_2 = nan(nComparisons,1);

    TestUsed = strings(nComparisons,1);
    pValue = nan(nComparisons,1);
    TestStatistic = nan(nComparisons,1);

    row = 0;

    for i = 1:nGroups-1
        x1 = groupData{i};
        x1 = x1(:);
        x1 = x1(isfinite(x1));

        for j = i+1:nGroups
            row = row + 1;

            x2 = groupData{j};
            x2 = x2(:);
            x2 = x2(isfinite(x2));

            Group1(row) = string(groupLabels{i});
            Group2(row) = string(groupLabels{j});

            n1(row) = numel(x1);
            n2(row) = numel(x2);

            if ~isempty(x1)
                mean1(row)   = mean(x1);
                median1(row) = median(x1);
                std1(row)    = std(x1);
            end

            if ~isempty(x2)
                mean2(row)   = mean(x2);
                median2(row) = median(x2);
                std2(row)    = std(x2);
            end

            cmp = compare_task_groups_epochsplit(x1, x2);

            normP_1(row) = cmp.normP_F;
            normP_2(row) = cmp.normP_M;
            TestUsed(row) = cmp.testName;
            pValue(row) = cmp.p;
            TestStatistic(row) = cmp.stat;
        end
    end

    pValue_Bonferroni = pValue * nComparisons;
    pValue_Bonferroni(pValue_Bonferroni > 1) = 1;

    T = table(Group1, Group2, ...
        n1, mean1, median1, std1, ...
        n2, mean2, median2, std2, ...
        normP_1, normP_2, ...
        TestUsed, pValue, TestStatistic, pValue_Bonferroni);
end
function cmp = compare_ranksum_only_epochsplit(xF, xM)
    xF = xF(:);
    xM = xM(:);

    xF = xF(isfinite(xF));
    xM = xM(isfinite(xM));

    cmp.p = NaN;
    cmp.stat = NaN;
    cmp.testName = "ranksum";
    cmp.nF = numel(xF);
    cmp.nM = numel(xM);

    if isempty(xF) || isempty(xM)
        cmp.testName = "insufficient data";
        return;
    end

    [cmp.p, ~, stats] = ranksum(xF, xM);

    if isfield(stats, 'zval')
        cmp.stat = stats.zval;
    elseif isfield(stats, 'ranksum')
        cmp.stat = stats.ranksum;
    end
end

function cmp = compare_signrank_only_epochsplit(xF, xM)
    xF = xF(:);
    xM = xM(:);

    good = isfinite(xF) & isfinite(xM);
    xF = xF(good);
    xM = xM(good);

    d = xM - xF;

    cmp.p = NaN;
    cmp.stat = NaN;
    cmp.testName = "signrank";
    cmp.nPairs = numel(d);
    cmp.meanDiff = mean(d, 'omitnan');
    cmp.medianDiff = median(d, 'omitnan');

    if isempty(d)
        cmp.testName = "insufficient data";
        return;
    end

    if all(d == 0)
        cmp.p = 1;
        cmp.stat = 0;
        return;
    end

    [cmp.p, ~, stats] = signrank(d);

    if isfield(stats, 'signedrank')
        cmp.stat = stats.signedrank;
    elseif isfield(stats, 'zval')
        cmp.stat = stats.zval;
    end
end

function [xF, xM, pairKeys] = get_paired_task_vectors_epochsplit(T, monkeyName, rateVarName)
    isMonkey = strcmpi(string(T.Monkey), monkeyName);
    isF = strcmpi(string(T.Task), "Foraging");
    isM = strcmpi(string(T.Task), "Memory Alternation");

    sessionKey = strcat(string(T.Monkey), "_row", string(T.OriginalRow), "_", string(T.SessionID));

    TF = T(isMonkey & isF, :);
    TM = T(isMonkey & isM, :);

    keyF = sessionKey(isMonkey & isF);
    keyM = sessionKey(isMonkey & isM);

    [pairKeys, iF, iM] = intersect(keyF, keyM, 'stable');

    xF = TF.(rateVarName)(iF);
    xM = TM.(rateVarName)(iM);

    good = isfinite(xF) & isfinite(xM);

    xF = xF(good);
    xM = xM(good);
    pairKeys = pairKeys(good);
end

function print_unpaired_comparison_epochsplit(label, xF, xM, cmp)
    fprintf('\n%s\n', label);

    fprintf('  Foraging: n=%d | mean=%.6f | median=%.6f | std=%.6f\n', ...
        numel(xF), mean(xF,'omitnan'), median(xF,'omitnan'), std(xF,'omitnan'));

    fprintf('  Memory:   n=%d | mean=%.6f | median=%.6f | std=%.6f\n', ...
        numel(xM), mean(xM,'omitnan'), median(xM,'omitnan'), std(xM,'omitnan'));

    fprintf('  Test: Wilcoxon rank-sum | p=%.6g | statistic=%.6f\n', ...
        cmp.p, cmp.stat);
end

function print_paired_comparison_epochsplit(label, xF, xM, pairKeys, cmp)
    d = xM(:) - xF(:);

    fprintf('\n%s\n', label);
    fprintf('  Paired sessions: n=%d\n', numel(d));

    fprintf('  Foraging: mean=%.6f | median=%.6f | std=%.6f\n', ...
        mean(xF,'omitnan'), median(xF,'omitnan'), std(xF,'omitnan'));

    fprintf('  Memory:   mean=%.6f | median=%.6f | std=%.6f\n', ...
        mean(xM,'omitnan'), median(xM,'omitnan'), std(xM,'omitnan'));

    fprintf('  Difference Memory - Foraging: mean=%.6f | median=%.6f | std=%.6f\n', ...
        mean(d,'omitnan'), median(d,'omitnan'), std(d,'omitnan'));

    fprintf('  Test: Wilcoxon signed-rank | p=%.6g | statistic=%.6f\n', ...
        cmp.p, cmp.stat);

    if ~isempty(pairKeys)
        fprintf('  Paired keys:\n');
        for i = 1:numel(pairKeys)
            fprintf('    %s | F=%.6f | M=%.6f | M-F=%.6f\n', ...
                string(pairKeys(i)), xF(i), xM(i), d(i));
        end
    end
end

function safe_boxplot_epochsplitss(ax, data, pos, colorVal, widthVal)
    data = data(:);
    data = data(isfinite(data));

    if isempty(data)
        return;
    end

    axes(ax); %#ok<LAXES>
    boxplot(data, ...
        'Positions', pos, ...
        'Colors', colorVal, ...
        'Widths', widthVal, ...
        'Symbol', '');
end

function plot_paired_points_epochsplit(ax, xFpos, xMpos, xF, xM, colorF, colorM, lineColor, markerSize)
    xF = xF(:);
    xM = xM(:);

    good = isfinite(xF) & isfinite(xM);
    xF = xF(good);
    xM = xM(good);

    if isempty(xF)
        return;
    end

    for i = 1:numel(xF)
        plot(ax, [xFpos xMpos], [xF(i) xM(i)], '-', ...
            'Color', [lineColor 0.35], ...
            'LineWidth', 1.0);

        scatter(ax, xFpos, xF(i), markerSize + 15, ...
            'MarkerFaceColor', colorF, ...
            'MarkerEdgeColor', 'k', ...
            'MarkerFaceAlpha', 0.80);

        scatter(ax, xMpos, xM(i), markerSize + 15, ...
            'MarkerFaceColor', colorM, ...
            'MarkerEdgeColor', 'k', ...
            'MarkerFaceAlpha', 0.80);
    end
end
function Tlong = build_long_head_state_table_epochsplit(T)
    n = height(T);

    SessionKey = strcat(string(T.Monkey), "_row", string(T.OriginalRow), "_", string(T.SessionID));

    Trest = table;
    Trest.AnalysisUnit = T.AnalysisUnit;
    Trest.OriginalRow  = T.OriginalRow;
    Trest.SessionID    = string(T.SessionID);
    Trest.SessionKey   = SessionKey;
    Trest.Monkey       = string(T.Monkey);
    Trest.Task         = string(T.Task);
    Trest.EpochLabel   = string(T.EpochLabel);
    Trest.HeadState    = repmat("HeadNotMoving", n, 1);
    Trest.Group        = strcat(Trest.HeadState, "_", clean_task_label_epochsplit(Trest.Task));
    Trest.Rate         = T.HeadNotMovingRate;
    Trest.Count        = T.HeadNotMovingCount;
    Trest.Time_s       = T.HeadNotMovingTime_s;

    Tmove = table;
    Tmove.AnalysisUnit = T.AnalysisUnit;
    Tmove.OriginalRow  = T.OriginalRow;
    Tmove.SessionID    = string(T.SessionID);
    Tmove.SessionKey   = SessionKey;
    Tmove.Monkey       = string(T.Monkey);
    Tmove.Task         = string(T.Task);
    Tmove.EpochLabel   = string(T.EpochLabel);
    Tmove.HeadState    = repmat("HeadMoving", n, 1);
    Tmove.Group        = strcat(Tmove.HeadState, "_", clean_task_label_epochsplit(Tmove.Task));
    Tmove.Rate         = T.HeadMovingRate;
    Tmove.Count        = T.HeadMovingCount;
    Tmove.Time_s       = T.HeadMovingTime_s;

    Tlong = [Trest; Tmove];

    good = isfinite(Tlong.Rate) & isfinite(Tlong.Time_s);
    Tlong = Tlong(good, :);
end

function out = clean_task_label_epochsplit(taskText)
    taskText = string(taskText);
    out = strings(size(taskText));

    out(strcmpi(taskText, "Foraging")) = "Foraging";
    out(strcmpi(taskText, "Memory Alternation")) = "Memory";

    missingMask = out == "";
    out(missingMask) = regexprep(taskText(missingMask), '\s+', '');
end

function Stats = build_unpaired_pairwise_table_epochsplit(Tlong, groupOrder)
    nGroups = numel(groupOrder);
    nCmp = nchoosek(nGroups, 2);

    Group1 = strings(nCmp,1);
    Group2 = strings(nCmp,1);

    n1 = nan(nCmp,1);
    n2 = nan(nCmp,1);

    mean1 = nan(nCmp,1);
    mean2 = nan(nCmp,1);

    median1 = nan(nCmp,1);
    median2 = nan(nCmp,1);

    std1 = nan(nCmp,1);
    std2 = nan(nCmp,1);

    normP_1 = nan(nCmp,1);
    normP_2 = nan(nCmp,1);

    TestUsed = strings(nCmp,1);
    pValue = nan(nCmp,1);
    TestStatistic = nan(nCmp,1);

    row = 0;

    for i = 1:nGroups-1
        for j = i+1:nGroups
            row = row + 1;

            g1 = groupOrder(i);
            g2 = groupOrder(j);

            x1 = Tlong.Rate(strcmpi(string(Tlong.Group), g1));
            x2 = Tlong.Rate(strcmpi(string(Tlong.Group), g2));

            x1 = x1(:);
            x2 = x2(:);

            x1 = x1(isfinite(x1));
            x2 = x2(isfinite(x2));

            Group1(row) = g1;
            Group2(row) = g2;

            n1(row) = numel(x1);
            n2(row) = numel(x2);

            mean1(row)   = mean(x1, 'omitnan');
            mean2(row)   = mean(x2, 'omitnan');
            median1(row) = median(x1, 'omitnan');
            median2(row) = median(x2, 'omitnan');
            std1(row)    = std(x1, 'omitnan');
            std2(row)    = std(x2, 'omitnan');

            [normP_1(row), normP_2(row), TestUsed(row), pValue(row), TestStatistic(row)] = ...
                compare_unpaired_auto_epochsplit(x1, x2);
        end
    end

    pValue_Bonferroni = pValue * nCmp;
    pValue_Bonferroni(pValue_Bonferroni > 1) = 1;

    Stats = table(Group1, Group2, ...
        n1, mean1, median1, std1, ...
        n2, mean2, median2, std2, ...
        normP_1, normP_2, ...
        TestUsed, pValue, TestStatistic, pValue_Bonferroni);
end

function [pNorm1, pNorm2, testName, pVal, statVal] = compare_unpaired_auto_epochsplit(x1, x2)
    x1 = x1(:);
    x2 = x2(:);

    x1 = x1(isfinite(x1));
    x2 = x2(isfinite(x2));

    pNorm1 = NaN;
    pNorm2 = NaN;
    pVal = NaN;
    statVal = NaN;
    testName = "insufficient data";

    if isempty(x1) || isempty(x2)
        return;
    end

    if numel(x1) >= 4 && std(x1) > 0
        [~, pNorm1] = lillietest(x1);
    end

    if numel(x2) >= 4 && std(x2) > 0
        [~, pNorm2] = lillietest(x2);
    end

    bothNormal = ~isnan(pNorm1) && ~isnan(pNorm2) && pNorm1 > 0.05 && pNorm2 > 0.05;

    if bothNormal
        [~, pVal, ~, stats] = ttest2(x1, x2);
        testName = "ttest2";
        statVal = stats.tstat;
    else
        [pVal, ~, stats] = ranksum(x1, x2);
        testName = "ranksum";

        if isfield(stats, 'zval')
            statVal = stats.zval;
        elseif isfield(stats, 'ranksum')
            statVal = stats.ranksum;
        end
    end
end

function Twide = build_leopold_paired_wide_table_epochsplit(T)
    isL = strcmpi(string(T.Monkey), "L");

    TL = T(isL, :);

    if isempty(TL)
        warning('No Leopold rows found.');
        Twide = table;
        return;
    end

    sessionKey = strcat(string(TL.Monkey), "_row", string(TL.OriginalRow), "_", string(TL.SessionID));
    TL.SessionKey = sessionKey;

    keys = unique(TL.SessionKey, 'stable');

    SessionKey = strings(0,1);
    OriginalRow = [];
    SessionID = strings(0,1);

    HeadNotMoving_Foraging = [];
    HeadNotMoving_Memory = [];
    HeadMoving_Foraging = [];
    HeadMoving_Memory = [];

    for k = 1:numel(keys)
        thisKey = keys(k);
        rows = strcmpi(TL.SessionKey, thisKey);

        thisRows = TL(rows, :);

        idxF = find(strcmpi(string(thisRows.Task), "Foraging"), 1, 'first');
        idxM = find(strcmpi(string(thisRows.Task), "Memory Alternation"), 1, 'first');

        % Keep only sessions with both foraging and memory.
        if isempty(idxF) || isempty(idxM)
            continue;
        end

        SessionKey(end+1,1) = thisKey; %#ok<AGROW>
        OriginalRow(end+1,1) = thisRows.OriginalRow(1); %#ok<AGROW>
        SessionID(end+1,1) = string(thisRows.SessionID(1)); %#ok<AGROW>

        HeadNotMoving_Foraging(end+1,1) = thisRows.HeadNotMovingRate(idxF); %#ok<AGROW>
        HeadNotMoving_Memory(end+1,1) = thisRows.HeadNotMovingRate(idxM); %#ok<AGROW>

        HeadMoving_Foraging(end+1,1) = thisRows.HeadMovingRate(idxF); %#ok<AGROW>
        HeadMoving_Memory(end+1,1) = thisRows.HeadMovingRate(idxM); %#ok<AGROW>
    end

    Twide = table(SessionKey, OriginalRow, SessionID, ...
        HeadNotMoving_Foraging, HeadNotMoving_Memory, ...
        HeadMoving_Foraging, HeadMoving_Memory);

    good = isfinite(Twide.HeadNotMoving_Foraging) & ...
           isfinite(Twide.HeadNotMoving_Memory) & ...
           isfinite(Twide.HeadMoving_Foraging) & ...
           isfinite(Twide.HeadMoving_Memory);

    Twide = Twide(good, :);
end

function Stats = build_paired_pairwise_table_epochsplit(Twide, groupOrder)
    nGroups = numel(groupOrder);
    nCmp = nchoosek(nGroups, 2);

    Group1 = strings(nCmp,1);
    Group2 = strings(nCmp,1);

    nPairs = nan(nCmp,1);

    mean1 = nan(nCmp,1);
    mean2 = nan(nCmp,1);

    median1 = nan(nCmp,1);
    median2 = nan(nCmp,1);

    std1 = nan(nCmp,1);
    std2 = nan(nCmp,1);

    meanDiff_2minus1 = nan(nCmp,1);
    medianDiff_2minus1 = nan(nCmp,1);
    stdDiff_2minus1 = nan(nCmp,1);

    normP_diff = nan(nCmp,1);

    TestUsed = strings(nCmp,1);
    pValue = nan(nCmp,1);
    TestStatistic = nan(nCmp,1);

    row = 0;

    for i = 1:nGroups-1
        for j = i+1:nGroups
            row = row + 1;

            g1 = groupOrder(i);
            g2 = groupOrder(j);

            x1 = get_wide_group_column_epochsplit(Twide, g1);
            x2 = get_wide_group_column_epochsplit(Twide, g2);

            good = isfinite(x1) & isfinite(x2);
            x1 = x1(good);
            x2 = x2(good);

            d = x2 - x1;

            Group1(row) = g1;
            Group2(row) = g2;

            nPairs(row) = numel(d);

            mean1(row)   = mean(x1, 'omitnan');
            mean2(row)   = mean(x2, 'omitnan');
            median1(row) = median(x1, 'omitnan');
            median2(row) = median(x2, 'omitnan');
            std1(row)    = std(x1, 'omitnan');
            std2(row)    = std(x2, 'omitnan');

            meanDiff_2minus1(row)   = mean(d, 'omitnan');
            medianDiff_2minus1(row) = median(d, 'omitnan');
            stdDiff_2minus1(row)    = std(d, 'omitnan');

            [normP_diff(row), TestUsed(row), pValue(row), TestStatistic(row)] = ...
                compare_paired_auto_epochsplit(x1, x2);
        end
    end

    pValue_Bonferroni = pValue * nCmp;
    pValue_Bonferroni(pValue_Bonferroni > 1) = 1;

    Stats = table(Group1, Group2, ...
        nPairs, ...
        mean1, median1, std1, ...
        mean2, median2, std2, ...
        meanDiff_2minus1, medianDiff_2minus1, stdDiff_2minus1, ...
        normP_diff, ...
        TestUsed, pValue, TestStatistic, pValue_Bonferroni);
end

function x = get_wide_group_column_epochsplit(Twide, groupName)
    groupName = string(groupName);

    switch groupName
        case "HeadNotMoving_Foraging"
            x = Twide.HeadNotMoving_Foraging;
        case "HeadNotMoving_Memory"
            x = Twide.HeadNotMoving_Memory;
        case "HeadMoving_Foraging"
            x = Twide.HeadMoving_Foraging;
        case "HeadMoving_Memory"
            x = Twide.HeadMoving_Memory;
        otherwise
            error('Unknown paired group name: %s', groupName);
    end

    x = x(:);
end

function [pNormDiff, testName, pVal, statVal] = compare_paired_auto_epochsplit(x1, x2)
    x1 = x1(:);
    x2 = x2(:);

    good = isfinite(x1) & isfinite(x2);
    x1 = x1(good);
    x2 = x2(good);

    d = x2 - x1;

    pNormDiff = NaN;
    pVal = NaN;
    statVal = NaN;
    testName = "insufficient data";

    if isempty(d)
        return;
    end

    if all(d == 0)
        pVal = 1;
        statVal = 0;
        testName = "all differences zero";
        return;
    end

    if numel(d) >= 4 && std(d) > 0
        [~, pNormDiff] = lillietest(d);
    end

    diffNormal = ~isnan(pNormDiff) && pNormDiff > 0.05;

    if diffNormal
        [~, pVal, ~, stats] = ttest(x2, x1);
        testName = "paired ttest";
        statVal = stats.tstat;
    else
        [pVal, ~, stats] = signrank(x1, x2);
        testName = "signrank";

        if isfield(stats, 'signedrank')
            statVal = stats.signedrank;
        elseif isfield(stats, 'zval')
            statVal = stats.zval;
        end
    end
end

function plot_unpaired_four_group_figure_epochsplit( ...
    Tlong, groupOrder, groupLabelsPretty, Stats, ...
    foragingColor, memoryColor, jitterWidth, dotSize, dotAlpha, figTitle)

    figure('Color','w', 'Units','normalized', 'OuterPosition',[0 0 1 1]);
    hold on;

    pos = 1:numel(groupOrder);
    groupColors = [foragingColor; memoryColor; foragingColor; memoryColor];

    allY = [];

    for g = 1:numel(groupOrder)
        data = Tlong.Rate(strcmpi(string(Tlong.Group), groupOrder(g)));
        data = data(:);
        data = data(isfinite(data));

        allY = [allY; data]; %#ok<AGROW>

        safe_boxplot_epochsplit(gca, data, pos(g), 'k', 0.18);
        plotJitteredDots(gca, pos(g), data, groupColors(g,:), jitterWidth, dotSize, dotAlpha);
    end

    set(findobj(gca, 'Tag', 'Box'),     'LineWidth', 1.5, 'Color', 'k');
    set(findobj(gca, 'Tag', 'Whisker'), 'LineWidth', 1.5, 'Color', 'k');
    set(findobj(gca, 'Tag', 'Cap'),     'LineWidth', 1.5, 'Color', 'k');

    color_boxplot_medians_by_position_epochsplit(gca, pos, groupColors);

    xticks(pos);
    xticklabels(groupLabelsPretty);
    xtickangle(25);

    ylabel('SWR Rate (events/s)', 'FontSize', 14);
    title(figTitle, 'FontSize', 17);
    set(gca, 'FontSize', 14);

    ymax = max([allY; 0.1], [], 'omitnan');
    ylim([0 ymax * 1.65]);

    add_all_pairwise_pbars_epochsplit(gca, Stats, groupOrder, pos, ymax);

    hold off;
end

function plot_paired_four_group_figure_epochsplit( ...
    Twide, groupOrder, groupLabelsPretty, Stats, ...
    foragingColor, memoryColor, dotSize, figTitle)

    figure('Color','w', 'Units','normalized', 'OuterPosition',[0 0 1 1]);
    hold on;

    pos = 1:numel(groupOrder);
    groupColors = [foragingColor; memoryColor; foragingColor; memoryColor];

    allY = [];

    X = nan(height(Twide), numel(groupOrder));

    for g = 1:numel(groupOrder)
        X(:,g) = get_wide_group_column_epochsplit(Twide, groupOrder(g));
        allY = [allY; X(:,g)]; %#ok<AGROW>
    end

    % Thin gray lines connecting all four matched values from each Leopold session.
    for r = 1:size(X,1)
        plot(pos, X(r,:), '-', ...
            'Color', [0.25 0.25 0.25 0.35], ...
            'LineWidth', 1.0);
    end

    for g = 1:numel(groupOrder)
        data = X(:,g);
        data = data(isfinite(data));

        safe_boxplot_epochsplit(gca, data, pos(g), 'k', 0.18);

        scatter(repmat(pos(g), size(data)), data, dotSize + 25, ...
            'MarkerFaceColor', groupColors(g,:), ...
            'MarkerEdgeColor', 'k', ...
            'MarkerFaceAlpha', 0.85);
    end

    set(findobj(gca, 'Tag', 'Box'),     'LineWidth', 1.5, 'Color', 'k');
    set(findobj(gca, 'Tag', 'Whisker'), 'LineWidth', 1.5, 'Color', 'k');
    set(findobj(gca, 'Tag', 'Cap'),     'LineWidth', 1.5, 'Color', 'k');

    color_boxplot_medians_by_position_epochsplit(gca, pos, groupColors);

    xticks(pos);
    xticklabels(groupLabelsPretty);
    xtickangle(25);

    ylabel('SWR Rate (events/s)', 'FontSize', 14);
    title(figTitle, 'FontSize', 17);
    set(gca, 'FontSize', 14);

    ymax = max([allY; 0.1], [], 'omitnan');
    ylim([0 ymax * 1.65]);

    add_all_pairwise_pbars_epochsplit(gca, Stats, groupOrder, pos, ymax);

    hold off;
end

function add_all_pairwise_pbars_epochsplit(ax, Stats, groupOrder, pos, ymaxBase)
    if isempty(Stats)
        return;
    end

    yStep = ymaxBase * 0.075;
    if yStep <= 0
        yStep = 0.02;
    end

    yStart = ymaxBase * 1.08;

    for k = 1:height(Stats)
        g1 = string(Stats.Group1(k));
        g2 = string(Stats.Group2(k));

        idx1 = find(strcmpi(groupOrder, g1), 1);
        idx2 = find(strcmpi(groupOrder, g2), 1);

        if isempty(idx1) || isempty(idx2)
            continue;
        end

        x1 = pos(idx1);
        x2 = pos(idx2);

        y = yStart + (k-1) * yStep;

        plot(ax, [x1 x1 x2 x2], [y-yStep*0.25 y y y-yStep*0.25], ...
            'k-', 'LineWidth', 1.0);

        pTxt = format_pvalue_epochsplit(Stats.pValue(k));

        text(ax, mean([x1 x2]), y + yStep*0.05, pTxt, ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'FontSize', 10, ...
            'Color','k');
    end
end

function pTxt = format_pvalue_epochsplit(p)
    if isnan(p)
        pTxt = 'p = NaN';
    elseif p < 0.001
        pTxt = sprintf('p = %.2e', p);
    else
        pTxt = sprintf('p = %.3f', p);
    end
end

function print_pairwise_table_readable_epochsplit(T)
    fprintf('\n----- Readable pairwise summary -----\n');

    for k = 1:height(T)
        fprintf('%s vs %s\n', string(T.Group1(k)), string(T.Group2(k)));

        if ismember('nPairs', T.Properties.VariableNames)
            fprintf('  nPairs=%d\n', T.nPairs(k));
            fprintf('  group1 mean=%.6f | median=%.6f | std=%.6f\n', ...
                T.mean1(k), T.median1(k), T.std1(k));
            fprintf('  group2 mean=%.6f | median=%.6f | std=%.6f\n', ...
                T.mean2(k), T.median2(k), T.std2(k));
            fprintf('  diff group2-group1 mean=%.6f | median=%.6f | std=%.6f\n', ...
                T.meanDiff_2minus1(k), T.medianDiff_2minus1(k), T.stdDiff_2minus1(k));
            fprintf('  normality p of paired differences=%.6g\n', T.normP_diff(k));
        else
            fprintf('  n1=%d | mean1=%.6f | median1=%.6f | std1=%.6f\n', ...
                T.n1(k), T.mean1(k), T.median1(k), T.std1(k));
            fprintf('  n2=%d | mean2=%.6f | median2=%.6f | std2=%.6f\n', ...
                T.n2(k), T.mean2(k), T.median2(k), T.std2(k));
            fprintf('  normality p: g1=%.6g | g2=%.6g\n', ...
                T.normP_1(k), T.normP_2(k));
        end

        fprintf('  test=%s | p=%.6g | statistic=%.6f | Bonferroni p=%.6g\n\n', ...
            string(T.TestUsed(k)), T.pValue(k), T.TestStatistic(k), T.pValue_Bonferroni(k));
    end
end

function safe_boxplot_epochsplit(ax, data, pos, colorVal, widthVal)
    data = data(:);
    data = data(isfinite(data));

    if isempty(data)
        return;
    end

    axes(ax); %#ok<LAXES>
    boxplot(data, ...
        'Positions', pos, ...
        'Colors', colorVal, ...
        'Widths', widthVal, ...
        'Symbol', '');
end