%% ============================================================
% Body Rest/Movement and Head Movement Context Pie Charts
% FULL + TASK-SPLIT VERSION
%
% FIGURES CREATED:
%   Figure 1:
%       All-task pooled Body Rest vs Body Movement
%       3 pies: C, PB, L
%
%   Figure 2:
%       All-task pooled proportion of Head Movement occurring during:
%           - Body rest
%           - Body movement
%       3 pies: C, PB, L
%
%   Figure 3:
%       Task-split Body Rest vs Body Movement
%       Only subjects with BOTH Foraging and Memory Alternation
%       Expected: 2 subjects x 2 tasks = 4 pies
%
%   Figure 4:
%       Task-split proportion of Head Movement occurring during:
%           - Body rest
%           - Body movement
%       Only subjects with BOTH Foraging and Memory Alternation
%       Expected: 2 subjects x 2 tasks = 4 pies
%
% NOTES:
%   - Uses recording_notes.xlsx for epoch splitting.
%   - Uses original logic:
%       Rows outside seqRanges = ForagingFull
%       Rows 11-16 = MemoryFull
%       Rows 25-49 = split into ForagingEpoch + MemoryEpoch if valid
%                    epoch times exist in recording_notes.xlsx.
%       Rows 25-49 without valid split times = MemoryFull.
%
% EXPECTS IN WORKSPACE:
%   trackingFiles
%   trackingPaths
%
% REQUIRED FILE:
%   recording_notes.xlsx
%
% REQUIRED FUNCTIONS ON MATLAB PATH:
%   movrestepoch
%   fixsacepoch
%% ============================================================

% clear; clc; close all;

%% ---------------- USER SETTINGS ----------------
epochInfoPath = swr_path('recording_notes.xlsx');

outputDir = fullfile(pwd, 'BodyHead_Time_PieCharts_FullAndTaskSplit');

if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

saveFigures = true;
exportDPI   = 600;

sessionsToSkip = [];  % original row indices to skip manually, e.g. [35]

% Original task logic
seqRanges      = [11 16; 25 49];
lateSplitRange = [25 49];

% Colors for body rest vs body movement
bodyRestColor = [1.00 0.40 0.70];  % pink
bodyMoveColor = [0.00 0.00 0.00];  % black

% Colors for head-movement context pie
headMoveDuringRestColor = [0.60 0.60 0.60];  % grey
headMoveDuringMoveColor = bodyMoveColor;     % black

subjectOrder = ["C", "PB", "L"];
taskOrder    = ["Foraging", "Memory Alternation"];

%% ---------------- SANITY CHECKS ----------------
assert(exist('trackingFiles','var') == 1, 'trackingFiles is missing from workspace.');
assert(exist('trackingPaths','var') == 1, 'trackingPaths is missing from workspace.');

trackingFiles = make_cellstr_epochsplit(trackingFiles);
trackingPaths = make_cellstr_epochsplit(trackingPaths);

assert(numel(trackingFiles) == numel(trackingPaths), ...
    'trackingFiles and trackingPaths must have the same number of entries.');

nSessions = numel(trackingFiles);

if nSessions ~= 49
    warning('Expected 49 sessions from your table, but found %d tracking files.', nSessions);
end

seqRanges(:,2)      = min(seqRanges(:,2), nSessions);
lateSplitRange(:,2) = min(lateSplitRange(:,2), nSessions);

fprintf('\n=====================================================\n');
fprintf('Loaded tracking sessions: %d\n', nSessions);
fprintf('Using sequence ranges: [%d %d] and [%d %d]\n', ...
    seqRanges(1,1), seqRanges(1,2), seqRanges(2,1), seqRanges(2,2));
fprintf('Rows in late split zone: [%d %d]\n', lateSplitRange(1), lateSplitRange(2));
fprintf('Skipping original row(s): %s\n', mat2str(sessionsToSkip));
fprintf('=====================================================\n\n');

%% ---------------- BUILD TASK-SPLIT ANALYSIS UNITS ----------------
analysisUnits = build_tracking_task_analysis_units_epochaware( ...
    trackingFiles, trackingPaths, epochInfoPath, seqRanges, lateSplitRange);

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
fprintf('Foraging units:             %d\n', sum([analysisUnits.conditionCode] == 0));
fprintf('Memory Alternation units:   %d\n', sum([analysisUnits.conditionCode] == 1));
fprintf('Split-derived units:        %d\n', sum([analysisUnits.isSplitDerived] == 1));

unitSummary = table( ...
    (1:nUnits)', ...
    [analysisUnits.originalSessionIndex]', ...
    string({analysisUnits.subject})', ...
    string({analysisUnits.sessionID})', ...
    string({analysisUnits.conditionLabel})', ...
    string({analysisUnits.epochLabel})', ...
    [analysisUnits.epochStart]', ...
    [analysisUnits.epochEnd]', ...
    [analysisUnits.isSplitDerived]', ...
    string({analysisUnits.trackingFile})', ...
    'VariableNames', { ...
        'AnalysisUnit','OriginalSessionRow','Subject','SessionID','Task', ...
        'EpochLabel','EpochStart_s','EpochEnd_s','IsSplitDerived','TrackingFile'});

disp(unitSummary);

%% ---------------- STORAGE ----------------
BodyRest_s = zeros(nUnits, 1);
BodyMove_s = zeros(nUnits, 1);

HeadMoveDuringBodyRest_s = zeros(nUnits, 1);
HeadMoveDuringBodyMove_s = zeros(nUnits, 1);

OriginalRow  = zeros(nUnits, 1);
Subject      = strings(nUnits, 1);
Task         = strings(nUnits, 1);
EpochLabel   = strings(nUnits, 1);
SessionID    = strings(nUnits, 1);
TrackingFile = strings(nUnits, 1);
EpochStart_s = nan(nUnits, 1);
EpochEnd_s   = nan(nUnits, 1);
IsSplitDerived = false(nUnits, 1);

%% ============================================================
% MAIN LOOP OVER ANALYSIS UNITS
%% ============================================================
for u = 1:nUnits

    currentUnit = analysisUnits(u);

    fprintf('\nProcessing analysis unit %d/%d | Row %d | Subject %s | %s | %s\n', ...
        u, nUnits, currentUnit.originalSessionIndex, currentUnit.subject, ...
        currentUnit.conditionLabel, currentUnit.epochLabel);

    trackFullPath = currentUnit.trackingFullPath;

    OriginalRow(u)    = currentUnit.originalSessionIndex;
    Subject(u)        = string(currentUnit.subject);
    Task(u)           = string(currentUnit.conditionLabel);
    EpochLabel(u)     = string(currentUnit.epochLabel);
    SessionID(u)      = string(currentUnit.sessionID);
    TrackingFile(u)   = string(currentUnit.trackingFile);
    IsSplitDerived(u) = currentUnit.isSplitDerived;

    if exist(trackFullPath, 'file') ~= 2
        warning('Tracking file not found: %s', trackFullPath);
        continue;
    end

    S = load(trackFullPath);

    TrackingData = [];
    if isfield(S, 'TrackingData')
        TrackingData = S.TrackingData;
    else
        fn = fieldnames(S);
        for k = 1:numel(fn)
            if isstruct(S.(fn{k})) && isfield(S.(fn{k}), 'neural_time')
                TrackingData = S.(fn{k});
                break;
            end
        end
    end

    if isempty(TrackingData) || ~isfield(TrackingData, 'neural_time') || isempty(TrackingData.neural_time)
        warning('Could not find TrackingData.neural_time in %s. Skipping.', currentUnit.trackingFile);
        continue;
    end

    neural_time = TrackingData.neural_time(:);

    if numel(neural_time) < 2
        warning('Not enough neural_time samples in %s. Skipping.', currentUnit.trackingFile);
        continue;
    end

    epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, neural_time);
    epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd, neural_time);

    EpochStart_s(u) = epochStart;
    EpochEnd_s(u)   = epochEnd;

    if ~(isfinite(epochStart) && isfinite(epochEnd)) || epochEnd <= epochStart
        warning('Invalid epoch bounds for analysis unit %d. Skipping.', u);
        continue;
    end

    % ------------------------------------------------------------
    % Body movement/rest epochs
    % ------------------------------------------------------------
    [~, ~, start_end_mov,  ~, start_end_rest, ~, ~, ~] = movrestepoch(TrackingData);

    % ------------------------------------------------------------
    % Head movement epochs
    % start_end_sac = head movement/saccade
    % ------------------------------------------------------------
    [~, start_end_sac, ~, ~, ~, ~, ~] = fixsacepoch(TrackingData);

    % Convert intervals to time if they are indices
    [start_end_mov,  ~] = epochsToTime(start_end_mov,  neural_time);
    [start_end_rest, ~] = epochsToTime(start_end_rest, neural_time);
    [start_end_sac,  ~] = epochsToTime(start_end_sac,  neural_time);

    % Clip to current task epoch
    start_end_mov  = clip_intervals_to_epoch_epochsplit(start_end_mov,  epochStart, epochEnd);
    start_end_rest = clip_intervals_to_epoch_epochsplit(start_end_rest, epochStart, epochEnd);
    start_end_sac  = clip_intervals_to_epoch_epochsplit(start_end_sac,  epochStart, epochEnd);

    % ------------------------------------------------------------
    % Body rest vs body movement total time
    % ------------------------------------------------------------
    BodyRest_s(u) = sum_interval_durations_epochsplit(start_end_rest);
    BodyMove_s(u) = sum_interval_durations_epochsplit(start_end_mov);

    % ------------------------------------------------------------
    % Head movement context
    % ------------------------------------------------------------
    HeadMoveDuringBodyRest_s(u) = overlap_time_between_interval_sets_epochsplit(start_end_sac, start_end_rest);
    HeadMoveDuringBodyMove_s(u) = overlap_time_between_interval_sets_epochsplit(start_end_sac, start_end_mov);

    fprintf('  Body rest: %.3f s | Body movement: %.3f s\n', ...
        BodyRest_s(u), BodyMove_s(u));

    fprintf('  Head movement during body rest: %.3f s | Head movement during body movement: %.3f s\n', ...
        HeadMoveDuringBodyRest_s(u), HeadMoveDuringBodyMove_s(u));
end

%% ============================================================
% BUILD TABLES
%% ============================================================
PerUnitTable = table( ...
    (1:nUnits)', OriginalRow, Subject, Task, EpochLabel, SessionID, TrackingFile, ...
    EpochStart_s, EpochEnd_s, IsSplitDerived, ...
    BodyRest_s, BodyMove_s, ...
    HeadMoveDuringBodyRest_s, HeadMoveDuringBodyMove_s, ...
    'VariableNames', { ...
        'AnalysisUnit', 'OriginalRow', 'Subject', 'Task', 'EpochLabel', ...
        'SessionID', 'TrackingFile', 'EpochStart_s', 'EpochEnd_s', 'IsSplitDerived', ...
        'BodyRest_s', 'BodyMove_s', ...
        'HeadMoveDuringBodyRest_s', 'HeadMoveDuringBodyMove_s'});

disp(' ');
disp('=== Per-analysis-unit time table ===');
disp(PerUnitTable);

SubjectTaskSummary = table();

for tt = 1:numel(taskOrder)
    taskName = taskOrder(tt);

    for ss = 1:numel(subjectOrder)
        subj = subjectOrder(ss);
        mask = Subject == subj & Task == taskName;

        row = table( ...
            subj, ...
            taskName, ...
            sum(mask), ...
            sum(BodyRest_s(mask), 'omitnan'), ...
            sum(BodyMove_s(mask), 'omitnan'), ...
            sum(HeadMoveDuringBodyRest_s(mask), 'omitnan'), ...
            sum(HeadMoveDuringBodyMove_s(mask), 'omitnan'), ...
            'VariableNames', { ...
                'Subject', 'Task', 'nAnalysisUnits', ...
                'TotalBodyRest_s', 'TotalBodyMove_s', ...
                'TotalHeadMoveDuringBodyRest_s', ...
                'TotalHeadMoveDuringBodyMove_s'});

        SubjectTaskSummary = [SubjectTaskSummary; row]; %#ok<AGROW>
    end
end

disp(' ');
disp('=== Subject x task summary time table ===');
disp(SubjectTaskSummary);

SubjectPooledSummary = table();

for ss = 1:numel(subjectOrder)
    subj = subjectOrder(ss);
    mask = Subject == subj;

    row = table( ...
        subj, ...
        sum(mask), ...
        sum(BodyRest_s(mask), 'omitnan'), ...
        sum(BodyMove_s(mask), 'omitnan'), ...
        sum(HeadMoveDuringBodyRest_s(mask), 'omitnan'), ...
        sum(HeadMoveDuringBodyMove_s(mask), 'omitnan'), ...
        'VariableNames', { ...
            'Subject', 'nAnalysisUnits', ...
            'TotalBodyRest_s', 'TotalBodyMove_s', ...
            'TotalHeadMoveDuringBodyRest_s', ...
            'TotalHeadMoveDuringBodyMove_s'});

    SubjectPooledSummary = [SubjectPooledSummary; row]; %#ok<AGROW>
end

disp(' ');
disp('=== Subject pooled summary time table, regardless of task ===');
disp(SubjectPooledSummary);

%% ============================================================
% DETERMINE SUBJECTS WITH BOTH TASKS
%% ============================================================
subjectsWithBothTasks = strings(0, 1);

for ss = 1:numel(subjectOrder)
    subj = subjectOrder(ss);

    hasForaging = any(Subject == subj & Task == "Foraging");
    hasMemory   = any(Subject == subj & Task == "Memory Alternation");

    foragingTime = sum(BodyRest_s(Subject == subj & Task == "Foraging"), 'omitnan') + ...
                   sum(BodyMove_s(Subject == subj & Task == "Foraging"), 'omitnan');

    memoryTime = sum(BodyRest_s(Subject == subj & Task == "Memory Alternation"), 'omitnan') + ...
                 sum(BodyMove_s(Subject == subj & Task == "Memory Alternation"), 'omitnan');

    if hasForaging && hasMemory && foragingTime > 0 && memoryTime > 0
        subjectsWithBothTasks(end+1, 1) = subj; %#ok<AGROW>
    end
end

fprintf('\nSubjects with both Foraging and Memory Alternation data:\n');
disp(subjectsWithBothTasks);

if numel(subjectsWithBothTasks) ~= 2
    warning('Expected 2 subjects with both tasks, but found %d.', numel(subjectsWithBothTasks));
end

%% ============================================================
% PRINT CLEAN TOTALS IN SECONDS ONLY
%% ============================================================

fprintf('\n=====================================================\n');
fprintf('POOLED TOTALS BY SUBJECT, REGARDLESS OF TASK\n');
fprintf('=====================================================\n');

for ss = 1:numel(subjectOrder)
    subj = subjectOrder(ss);
    mask = Subject == subj;

    rest_s = sum(BodyRest_s(mask), 'omitnan');
    move_s = sum(BodyMove_s(mask), 'omitnan');
    total_s = rest_s + move_s;

    hmove_rest_s = sum(HeadMoveDuringBodyRest_s(mask), 'omitnan');
    hmove_move_s = sum(HeadMoveDuringBodyMove_s(mask), 'omitnan');
    hmove_total_s = hmove_rest_s + hmove_move_s;

    fprintf('\nSubject %s\n', subj);

    fprintf('  Body rest: %.3f s', rest_s);
    if total_s > 0
        fprintf(' | %.2f%%\n', 100 * rest_s / total_s);
    else
        fprintf('\n');
    end

    fprintf('  Body movement: %.3f s', move_s);
    if total_s > 0
        fprintf(' | %.2f%%\n', 100 * move_s / total_s);
    else
        fprintf('\n');
    end

    fprintf('  Head movement during body rest: %.3f s', hmove_rest_s);
    if hmove_total_s > 0
        fprintf(' | %.2f%% of head movement\n', 100 * hmove_rest_s / hmove_total_s);
    else
        fprintf('\n');
    end

    fprintf('  Head movement during body movement: %.3f s', hmove_move_s);
    if hmove_total_s > 0
        fprintf(' | %.2f%% of head movement\n', 100 * hmove_move_s / hmove_total_s);
    else
        fprintf('\n');
    end
end

fprintf('\n=====================================================\n');
fprintf('TASK-SPLIT TOTALS BY SUBJECT\n');
fprintf('Only subjects with both Foraging and Memory Alternation are printed here\n');
fprintf('=====================================================\n');

for ss = 1:numel(subjectsWithBothTasks)
    subj = subjectsWithBothTasks(ss);

    fprintf('\n================ Subject %s ================\n', subj);

    for tt = 1:numel(taskOrder)
        taskName = taskOrder(tt);
        mask = Subject == subj & Task == taskName;

        rest_s = sum(BodyRest_s(mask), 'omitnan');
        move_s = sum(BodyMove_s(mask), 'omitnan');
        total_s = rest_s + move_s;

        hmove_rest_s = sum(HeadMoveDuringBodyRest_s(mask), 'omitnan');
        hmove_move_s = sum(HeadMoveDuringBodyMove_s(mask), 'omitnan');
        hmove_total_s = hmove_rest_s + hmove_move_s;

        fprintf('\n%s\n', taskName);

        fprintf('  Body rest: %.3f s', rest_s);
        if total_s > 0
            fprintf(' | %.2f%%\n', 100 * rest_s / total_s);
        else
            fprintf('\n');
        end

        fprintf('  Body movement: %.3f s', move_s);
        if total_s > 0
            fprintf(' | %.2f%%\n', 100 * move_s / total_s);
        else
            fprintf('\n');
        end

        fprintf('  Head movement during body rest: %.3f s', hmove_rest_s);
        if hmove_total_s > 0
            fprintf(' | %.2f%% of head movement\n', 100 * hmove_rest_s / hmove_total_s);
        else
            fprintf('\n');
        end

        fprintf('  Head movement during body movement: %.3f s', hmove_move_s);
        if hmove_total_s > 0
            fprintf(' | %.2f%% of head movement\n', 100 * hmove_move_s / hmove_total_s);
        else
            fprintf('\n');
        end
    end
end

fprintf('\n=====================================================\n\n');

%% ============================================================
% FIGURE 1: POOLED BODY REST VS BODY MOVEMENT
% 3 pie graphs: C, PB, L
%% ============================================================
fig_body_pooled = figure('Color', 'w', 'Units', 'normalized', ...
    'OuterPosition', [0.05 0.20 0.90 0.45]);

tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for ss = 1:numel(subjectOrder)
    subj = subjectOrder(ss);
    mask = Subject == subj;

    subjRest = sum(BodyRest_s(mask), 'omitnan');
    subjMove = sum(BodyMove_s(mask), 'omitnan');

    nexttile;
    plot_two_slice_pie_percent_with_time_in_label_local( ...
        [subjRest, subjMove], ...
        [bodyRestColor; bodyMoveColor], ...
        sprintf('Subject %s', subj));
end

sgtitle('Body Rest vs Body Movement', ...
    'FontSize', 20, 'FontWeight', 'bold');

if saveFigures
    exportgraphics(fig_body_pooled, ...
        fullfile(outputDir, 'Pooled_BodyRest_vs_BodyMovement_ThreeSubjects.png'), ...
        'Resolution', exportDPI);
end

%% ============================================================
% FIGURE 2: POOLED HEAD MOVEMENT CONTEXT
% 3 pie graphs: C, PB, L
%% ============================================================
fig_head_pooled = figure('Color', 'w', 'Units', 'normalized', ...
    'OuterPosition', [0.05 0.20 0.90 0.45]);

tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for ss = 1:numel(subjectOrder)
    subj = subjectOrder(ss);
    mask = Subject == subj;

    subjHeadMoveDuringRest = sum(HeadMoveDuringBodyRest_s(mask), 'omitnan');
    subjHeadMoveDuringMove = sum(HeadMoveDuringBodyMove_s(mask), 'omitnan');

    nexttile;
    plot_two_slice_pie_percent_only_local( ...
        [subjHeadMoveDuringRest, subjHeadMoveDuringMove], ...
        [headMoveDuringRestColor; headMoveDuringMoveColor], ...
        sprintf('Subject %s', subj));
end

sgtitle('Proportion of Head Movements During Body Rest vs Body Movement', ...
    'FontSize', 20, 'FontWeight', 'bold');

if saveFigures
    exportgraphics(fig_head_pooled, ...
        fullfile(outputDir, 'Pooled_HeadMovement_DuringBodyRest_vs_BodyMovement_ThreeSubjects.png'), ...
        'Resolution', exportDPI);
end
%% ============================================================
% FIGURE 3: TASK-SPECIFIC BODY + HEAD MOVEMENT CONTEXT
% Row 1 = Body Rest vs Body Movement
% Row 2 = Proportion of Head Movements During Body Rest vs Body Movement
%
% Columns are grouped by subject, with Foraging and Memory Alternation adjacent:
%   Subject C | Foraging
%   Subject C | Memory Alternation
%   Subject L | Foraging
%   Subject L | Memory Alternation
%% ============================================================

fig_taskspecific_combined = figure('Color', 'w', 'Units', 'normalized', ...
    'OuterPosition', [0.03 0.08 0.94 0.82]);

tiledlayout(2, numel(subjectsWithBothTasks) * numel(taskOrder), ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

% ------------------------------------------------------------
% Row 1: Body Rest vs Body Movement
% ------------------------------------------------------------
for ss = 1:numel(subjectsWithBothTasks)
    subj = subjectsWithBothTasks(ss);

    for tt = 1:numel(taskOrder)
        taskName = taskOrder(tt);
        mask = Subject == subj & Task == taskName;

        subjRest = sum(BodyRest_s(mask), 'omitnan');
        subjMove = sum(BodyMove_s(mask), 'omitnan');

        nexttile;
        plot_two_slice_pie_percent_with_time_in_label_local( ...
            [subjRest, subjMove], ...
            [bodyRestColor; bodyMoveColor], ...
            sprintf('Subject %s | %s', subj, taskName));
    end
end

% ------------------------------------------------------------
% Row 2: Head Movement During Body Rest vs Body Movement
% ------------------------------------------------------------
for ss = 1:numel(subjectsWithBothTasks)
    subj = subjectsWithBothTasks(ss);

    for tt = 1:numel(taskOrder)
        taskName = taskOrder(tt);
        mask = Subject == subj & Task == taskName;

        subjHeadMoveDuringRest = sum(HeadMoveDuringBodyRest_s(mask), 'omitnan');
        subjHeadMoveDuringMove = sum(HeadMoveDuringBodyMove_s(mask), 'omitnan');

        nexttile;
        plot_two_slice_pie_percent_only_local( ...
            [subjHeadMoveDuringRest, subjHeadMoveDuringMove], ...
            [headMoveDuringRestColor; headMoveDuringMoveColor], ...
            sprintf('Subject %s | %s', subj, taskName));
    end
end

sgtitle('Task-Specific Body and Head Movement Context', ...
    'FontSize', 20, 'FontWeight', 'bold');

if saveFigures
    exportgraphics(fig_taskspecific_combined, ...
        fullfile(outputDir, 'TaskSpecific_BodyAndHeadMovement_Combined_OnlySubjectsWithBothTasks.png'), ...
        'Resolution', exportDPI);
end

%% ============================================================
% STANDALONE LEGEND: BODY REST VS BODY MOVEMENT
%% ============================================================
fig_body_legend = figure('Color','w', 'Units','normalized', ...
    'OuterPosition', [0.35 0.35 0.28 0.18]);

ax = axes(fig_body_legend);
hold(ax, 'on');

h1 = patch(ax, nan, nan, bodyRestColor, 'EdgeColor', 'none');
h2 = patch(ax, nan, nan, bodyMoveColor, 'EdgeColor', 'none');

legend(ax, [h1 h2], ...
    {'Pause', 'Locomotion'}, ...
    'Location', 'northwest', ...
    'Box', 'off', ...
    'FontSize', 16);

axis(ax, 'off');

if saveFigures
    exportgraphics(fig_body_legend, ...
        fullfile(outputDir, 'Legend_BodyRest_vs_BodyMovement.png'), ...
        'Resolution', exportDPI);
end

%% ============================================================
% STANDALONE LEGEND: HEAD MOVEMENT CONTEXT
%% ============================================================
fig_head_legend = figure('Color','w', 'Units','normalized', ...
    'OuterPosition', [0.35 0.35 0.34 0.18]);

ax = axes(fig_head_legend);
hold(ax, 'on');

h1 = patch(ax, nan, nan, headMoveDuringRestColor, 'EdgeColor', 'none');
h2 = patch(ax, nan, nan, headMoveDuringMoveColor, 'EdgeColor', 'none');

legend(ax, [h1 h2], ...
    {'Head movement during pause', ...
     'Head movement during locomotion'}, ...
    'Location', 'northwest', ...
    'Box', 'off', ...
    'FontSize', 16);

axis(ax, 'off');

if saveFigures
    exportgraphics(fig_head_legend, ...
        fullfile(outputDir, 'Legend_HeadMovement_Context.png'), ...
        'Resolution', exportDPI);
end
%% ============================================================
% GRAND FIGURE: BODY MOVEMENT + HEAD MOVEMENT CONTEXT
% Across all sessions / all subjects / all tasks
%
% Left pie:
%   Body rest vs Body movement
%
% Right pie:
%   Proportion of head movements occurring during:
%       - Body rest
%       - Body movement
%% ============================================================

fig_grand = figure('Color', 'w', 'Units', 'normalized', ...
    'OuterPosition', [0.15 0.20 0.70 0.45]);

tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% ------------------------------------------------------------
% Grand body rest vs body movement
% ------------------------------------------------------------
grandBodyRest = sum(BodyRest_s, 'omitnan');
grandBodyMove = sum(BodyMove_s, 'omitnan');

nexttile;
plot_two_slice_pie_percent_with_time_in_label_local( ...
    [grandBodyRest, grandBodyMove], ...
    [bodyRestColor; bodyMoveColor], ...
    '');

% ------------------------------------------------------------
% Grand head movement context
% ------------------------------------------------------------
grandHeadMoveDuringRest = sum(HeadMoveDuringBodyRest_s, 'omitnan');
grandHeadMoveDuringMove = sum(HeadMoveDuringBodyMove_s, 'omitnan');

nexttile;
plot_two_slice_pie_percent_only_local( ...
    [grandHeadMoveDuringRest, grandHeadMoveDuringMove], ...
    [headMoveDuringRestColor; headMoveDuringMoveColor],...
    '');

if saveFigures
    exportgraphics(fig_grand, ...
        fullfile(outputDir, 'Grand_BodyAndHeadMovement_AllSessions.png'), ...
        'Resolution', exportDPI);
end

grandBodyRest = sum(BodyRest_s, 'omitnan');
grandBodyMove = sum(BodyMove_s, 'omitnan');
grandBodyTotal = grandBodyRest + grandBodyMove;

grandHeadMoveDuringRest = sum(HeadMoveDuringBodyRest_s, 'omitnan');
grandHeadMoveDuringMove = sum(HeadMoveDuringBodyMove_s, 'omitnan');
grandHeadMoveTotal = grandHeadMoveDuringRest + grandHeadMoveDuringMove;

fprintf('\n=====================================================\n');
fprintf('GRAND TOTALS ACROSS ALL SESSIONS\n');
fprintf('=====================================================\n');

fprintf('\nBody movement context\n');
fprintf('  Body rest: %.3f s', grandBodyRest);
if grandBodyTotal > 0
    fprintf(' | %.2f%%\n', 100 * grandBodyRest / grandBodyTotal);
else
    fprintf('\n');
end

fprintf('  Body movement: %.3f s', grandBodyMove);
if grandBodyTotal > 0
    fprintf(' | %.2f%%\n', 100 * grandBodyMove / grandBodyTotal);
else
    fprintf('\n');
end

fprintf('\nHead movement context\n');
fprintf('  Head movement during pause: %.3f s', grandHeadMoveDuringRest);
if grandHeadMoveTotal > 0
    fprintf(' | %.2f%% of head movement\n', 100 * grandHeadMoveDuringRest / grandHeadMoveTotal);
else
    fprintf('\n');
end

fprintf('  Head movement during locomotion: %.3f s', grandHeadMoveDuringMove);
if grandHeadMoveTotal > 0
    fprintf(' | %.2f%% of head movement\n', 100 * grandHeadMoveDuringMove / grandHeadMoveTotal);
else
    fprintf('\n');
end

fprintf('=====================================================\n\n');
%% ============================================================
% SAVE TABLES
%% ============================================================
writetable(PerUnitTable, ...
    fullfile(outputDir, 'PerAnalysisUnit_BodyHead_TimeTotals_TaskSplit.xlsx'));

writetable(SubjectTaskSummary, ...
    fullfile(outputDir, 'SubjectTaskSummary_BodyHead_TimeTotals.xlsx'));

writetable(SubjectPooledSummary, ...
    fullfile(outputDir, 'SubjectPooledSummary_BodyHead_TimeTotals.xlsx'));

writetable(unitSummary, ...
    fullfile(outputDir, 'AnalysisUnitSummary_TaskSplit.xlsx'));

fprintf('Saved tables and figures to:\n%s\n', outputDir);

%% ============================================================
% HELPER FUNCTIONS
%% ============================================================

function analysisUnits = build_tracking_task_analysis_units_epochaware( ...
    trackingFiles, trackingPaths, epochInfoPath, seqRanges, lateSplitRange)

    trackingFiles = make_cellstr_epochsplit(trackingFiles);
    trackingPaths = make_cellstr_epochsplit(trackingPaths);

    if numel(trackingFiles) ~= numel(trackingPaths)
        error('trackingFiles and trackingPaths must have the same length.');
    end

    analysisUnits = struct( ...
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
        warning('Epoch split file not found: %s. Proceeding without epoch split.', epochInfoPath);
    end

    nSessions = numel(trackingFiles);

    for s = 1:nSessions
        trackName = trackingFiles{s};
        trackPath = trackingPaths{s};

        combo = [trackName ' ' trackPath];
        sessionID = extract_session_id_epochsplit(combo);

        subject = subject_from_original_row(s);

        inSeqRange      = is_in_ranges_epochsplit(s, seqRanges, nSessions);
        inLateSplitZone = is_in_ranges_epochsplit(s, lateSplitRange, nSessions);

        [forageStart, memoryStart] = lookup_epoch_starts_epochsplit(epochMeta, sessionID);

        if ~inSeqRange
            analysisUnits(end+1) = make_tracking_task_unit_epochsplit( ...
                trackName, trackPath, sessionID, subject, ...
                0, 'Foraging', 'ForagingFull', -inf, inf, false, s); %#ok<AGROW>
        else
            if inLateSplitZone && isfinite(forageStart) && isfinite(memoryStart) && (memoryStart > forageStart)
                analysisUnits(end+1) = make_tracking_task_unit_epochsplit( ...
                    trackName, trackPath, sessionID, subject, ...
                    0, 'Foraging', 'ForagingEpoch', forageStart, memoryStart, true, s); %#ok<AGROW>

                analysisUnits(end+1) = make_tracking_task_unit_epochsplit( ...
                    trackName, trackPath, sessionID, subject, ...
                    1, 'Memory Alternation', 'MemoryEpoch', memoryStart, inf, true, s); %#ok<AGROW>
            else
                analysisUnits(end+1) = make_tracking_task_unit_epochsplit( ...
                    trackName, trackPath, sessionID, subject, ...
                    1, 'Memory Alternation', 'MemoryFull', -inf, inf, false, s); %#ok<AGROW>
            end
        end
    end
end

function unit = make_tracking_task_unit_epochsplit( ...
    trackName, trackPath, sessionID, subject, ...
    conditionCode, conditionLabel, epochLabel, epochStart, epochEnd, isSplitDerived, originalSessionIndex)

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

function subject = subject_from_original_row(rowIdx)
    if ismember(rowIdx, [1:9, 11:16])
        subject = 'C';
    elseif ismember(rowIdx, [10, 17:24])
        subject = 'PB';
    elseif rowIdx >= 25 && rowIdx <= 49
        subject = 'L';
    else
        subject = 'UNK';
    end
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
        intervals = [];
        return;
    end

    intervals = double(intervals);

    if size(intervals,2) ~= 2
        intervals = [];
        return;
    end

    intervals(:,1) = max(intervals(:,1), epochStart);
    intervals(:,2) = min(intervals(:,2), epochEnd);

    keep = intervals(:,2) > intervals(:,1);
    intervals = intervals(keep,:);
end

function totalDur = sum_interval_durations_epochsplit(intervals)
    if isempty(intervals)
        totalDur = 0;
    else
        intervals = double(intervals);
        totalDur = sum(intervals(:,2) - intervals(:,1), 'omitnan');
    end
end

function totalOverlap = overlap_time_between_interval_sets_epochsplit(A, B)
    totalOverlap = 0;

    if isempty(A) || isempty(B)
        return;
    end

    A = double(A);
    B = double(B);

    if size(A,2) ~= 2 || size(B,2) ~= 2
        return;
    end

    for i = 1:size(A,1)
        for j = 1:size(B,1)
            overlap = max(0, min(A(i,2), B(j,2)) - max(A(i,1), B(j,1)));
            totalOverlap = totalOverlap + overlap;
        end
    end
end

function [E_t, mode] = epochsToTime(E, neural_time)
    mode = "empty";
    E_t = [];

    if isempty(E)
        return;
    end

    E = double(E);

    if isempty(E) || any(size(E) == 0)
        return;
    end

    if size(E,2) == 2
        shape_mode = "Nx2";
    elseif size(E,1) == 2
        E = E.';
        shape_mode = "2xN_to_Nx2";
    else
        warning('epochsToTime expected Nx2 or 2xN matrix, got %dx%d. Returning empty.', size(E,1), size(E,2));
        E_t = [];
        mode = "bad_shape";
        return;
    end

    E = E(all(isfinite(E), 2), :);

    if isempty(E)
        mode = shape_mode + "_empty_after_clean";
        return;
    end

    neural_time = neural_time(:);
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
        mode = shape_mode + "_indices_to_time";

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
    E_t = E_t(good, :);

    E_t = sortrows(E_t, 1);
end

function plot_two_slice_pie_percent_only_local(vals, colorMat, titleText)
    vals = vals(:)';

    vals(~isfinite(vals)) = 0;
    totalVal = sum(vals);

    if totalVal <= 0
        text(0.5, 0.5, 'No valid time found', ...
            'HorizontalAlignment', 'center', ...
            'FontSize', 14);
        axis off;
        title(titleText, 'FontSize', 16, 'FontWeight', 'bold');
        return;
    end

    pctVals = 100 * vals ./ totalVal;
    p = pie(vals);

    patchIdx = 1;
    textIdx = 1;

    for k = 1:numel(p)
        if isa(p(k), 'matlab.graphics.primitive.Patch')
            p(k).FaceColor = colorMat(patchIdx, :);
            p(k).EdgeColor = 'w';
            p(k).LineWidth = 1.5;
            patchIdx = patchIdx + 1;

        elseif isa(p(k), 'matlab.graphics.primitive.Text')
            p(k).String = sprintf('%.1f%%', pctVals(textIdx));
            p(k).FontSize = 14;
            p(k).FontWeight = 'bold';
            textIdx = textIdx + 1;
        end
    end

    title(titleText, 'FontSize', 16, 'FontWeight', 'bold');
end

function plot_two_slice_pie_percent_with_time_in_label_local(vals, colorMat, titleText)
    vals = vals(:)';

    vals(~isfinite(vals)) = 0;
    totalVal = sum(vals);

    if totalVal <= 0
        text(0.5, 0.5, 'No valid time found', ...
            'HorizontalAlignment', 'center', ...
            'FontSize', 14);
        axis off;
        title(titleText, 'FontSize', 16, 'FontWeight', 'bold');
        return;
    end

    pctVals = 100 * vals ./ totalVal;
    p = pie(vals);

    patchIdx = 1;
    textIdx = 1;

    for k = 1:numel(p)
        if isa(p(k), 'matlab.graphics.primitive.Patch')
            p(k).FaceColor = colorMat(patchIdx, :);
            p(k).EdgeColor = 'w';
            p(k).LineWidth = 1.5;
            patchIdx = patchIdx + 1;

        elseif isa(p(k), 'matlab.graphics.primitive.Text')
            p(k).String = sprintf('%.1f%% (Total time: %.1f s)', ...
                pctVals(textIdx), vals(textIdx));
            p(k).FontSize = 12;
            p(k).FontWeight = 'bold';
            textIdx = textIdx + 1;
        end
    end

    title(titleText, 'FontSize', 16, 'FontWeight', 'bold');
end