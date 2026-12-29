%% AHV vs TS DISTRIBUTION: BODY REST VS BODY MOVEMENT
% This script:
% 1) Computes angular head velocity (AHV) and body translational speed (TS)
% 2) Separates samples into BODY REST vs BODY MOVEMENT
% 3) Plots AHV vs TS with TS < 30 cm/s in pink and TS >= 30 cm/s in black
% 4) Computes total body-rest time and body-move time across sessions
% 5) Builds a pie chart showing the percentage of head-movement time
%    that occurs during body rest vs body movement
% 6) Plots one example REST epoch and one low-AHV MOVE epoch
%    showing AHV and TS traces
% 7) Creates a standalone legend-only figure for the trace styles/colors
%
% Expected inputs already in workspace:
%   trackingFiles, trackingPaths
%
% Required files in current folder / on path:
%   recording_notes.xlsx
%
% Required helper functions on MATLAB path:
%   HeadSpeed, movrestepoch, fixsacepoch
%
% NOTE:
%   splitMode = 'all' matches your current latest script.

%% -----------------------------
% User settings
% ------------------------------
epochInfoPath       = swr_path('recording_notes.xlsx');
splitMode           = 'all';   % 'foraging', 'sequence', or 'all'
outputDir           = fullfile(pwd, 'AHV_TS_exports');

maxScatterPts       = 1000000000000000;  % plotting subsample only
exampleMaxPlotSec   = 5;      % max duration shown for each example trace
minExampleDurSec    = 3.1;     % minimum interval duration to allow as an example

% Colors
restColor = [1 0.4 0.7];   % pink
moveColor = [0 0 0];       % black

if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

%% -----------------------------
% Build analysis units
% ------------------------------
analysisUnits = build_tracking_analysis_units_with_epoch_split( ...
    trackingFiles, trackingPaths, epochInfoPath, splitMode);

fprintf('Total analysis units: %d\n', numel(analysisUnits));

%% -----------------------------
% Accumulators
% ------------------------------
all_AHV_rest = [];
all_TS_rest  = [];

all_AHV_move = [];
all_TS_move  = [];

total_rest_time_s = 0;
total_move_time_s = 0;

% Pie chart: head movement time during body rest vs body movement
% Using saccade/head-movement epochs from fixsacepoch
total_headmove_during_rest_s = 0;
total_headmove_during_move_s = 0;

% Example epochs
bestRestExample = init_example_struct_epochsplit('Rest');
bestMoveExample = init_example_struct_epochsplit('Move');

% Collect all move candidates so we can later choose a low-AHV move example
moveCandidates = [];

%% -----------------------------
% Main loop
% ------------------------------
for session = 1:length(analysisUnits)
    currentUnit = analysisUnits(session);

    if exist(currentUnit.trackingFullPath, 'file') ~= 2
        warning('Tracking file not found: %s', currentUnit.trackingFullPath);
        continue;
    end

    S = load(currentUnit.trackingFullPath, 'TrackingData');
    if ~isfield(S, 'TrackingData') || isempty(S.TrackingData)
        warning('TrackingData missing in: %s', currentUnit.trackingFullPath);
        continue;
    end
    TrackingData = S.TrackingData;

    if ~isfield(TrackingData, 'neural_time') || isempty(TrackingData.neural_time)
        warning('neural_time missing in: %s', currentUnit.trackingFullPath);
        continue;
    end

    epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, TrackingData.neural_time);
    epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd, TrackingData.neural_time);

    epochMask = TrackingData.neural_time >= epochStart & TrackingData.neural_time <= epochEnd;
    TrackingTime = TrackingData.neural_time(epochMask);

    if numel(TrackingTime) < 3
        continue;
    end

    % -----------------------------
    % Angular head speed (AHV)
    % ------------------------------
    dt_tracking = median(diff(TrackingData.neural_time));
    if isempty(dt_tracking) || ~isfinite(dt_tracking) || dt_tracking <= 0
        dt_tracking = 1;
    end

    ang_vel_full = HeadSpeed(TrackingData, dt_tracking, []);
    AHV = abs(force_column_epochsplit(ang_vel_full(epochMask, :)));

    % -----------------------------
    % Translational speed from body position
    % ------------------------------
    if ~all(isfield(TrackingData, {'XPosition','YPosition','ZPosition'}))
        warning('Body position fields missing in: %s', currentUnit.trackingFullPath);
        continue;
    end

    bodyPos_full = [TrackingData.XPosition, TrackingData.YPosition, TrackingData.ZPosition];
    bodyPos = bodyPos_full(epochMask, :);

    TS = compute_translational_speed_epochsplit(bodyPos, TrackingTime);

    % -----------------------------
    % Rest / Move / Fix / Sac epochs
    % ------------------------------
    [~, ~, start_end_mov,  ~, start_end_rest, ~, ~, ~] = movrestepoch(TrackingData);
    [~, start_end_sac, ~, start_end_fix,      ~, ~, ~] = fixsacepoch(TrackingData);

    [start_end_mov,  ~] = epochsToTime(start_end_mov,  TrackingData.neural_time);
    [start_end_rest, ~] = epochsToTime(start_end_rest, TrackingData.neural_time);
    [start_end_fix,  ~] = epochsToTime(start_end_fix,  TrackingData.neural_time);
    [start_end_sac,  ~] = epochsToTime(start_end_sac,  TrackingData.neural_time);

    start_end_mov  = clip_intervals_to_epoch_epochsplit(start_end_mov,  epochStart, epochEnd);
    start_end_rest = clip_intervals_to_epoch_epochsplit(start_end_rest, epochStart, epochEnd);
    start_end_fix  = clip_intervals_to_epoch_epochsplit(start_end_fix,  epochStart, epochEnd);
    start_end_sac  = clip_intervals_to_epoch_epochsplit(start_end_sac,  epochStart, epochEnd);

    % -----------------------------
    % Masks on tracking samples
    % ------------------------------
    isRest = intervals_to_mask_epochsplit(TrackingTime, start_end_rest);
    isMove = intervals_to_mask_epochsplit(TrackingTime, start_end_mov);

    % Clean possible overlap at boundaries
    overlapMask = isRest & isMove;
    isRest(overlapMask) = false;

    validMask = isfinite(AHV) & isfinite(TS) & (isRest | isMove);

    % -----------------------------
    % Accumulate scatter data
    % ------------------------------
    all_AHV_rest = [all_AHV_rest; AHV(validMask & isRest)];
    all_TS_rest  = [all_TS_rest;  TS(validMask & isRest)];

    all_AHV_move = [all_AHV_move; AHV(validMask & isMove)];
    all_TS_move  = [all_TS_move;  TS(validMask & isMove)];

    % -----------------------------
    % Total time across sessions
    % ------------------------------
    total_rest_time_s = total_rest_time_s + sum_interval_durations_epochsplit(start_end_rest);
    total_move_time_s = total_move_time_s + sum_interval_durations_epochsplit(start_end_mov);

    % -----------------------------
    % Pie chart quantities:
    % head-movement time during rest vs movement
    % ------------------------------
    total_headmove_during_rest_s = total_headmove_during_rest_s + ...
        overlap_time_between_interval_sets_epochsplit(start_end_sac, start_end_rest);

    total_headmove_during_move_s = total_headmove_during_move_s + ...
        overlap_time_between_interval_sets_epochsplit(start_end_sac, start_end_mov);

    % -----------------------------
    % Example epochs
    % ------------------------------
    bestRestExample = update_best_example_epochsplit( ...
        bestRestExample, start_end_rest, TrackingTime, AHV, TS, ...
        currentUnit.sessionID, currentUnit.trackingFile, currentUnit.epochLabel, ...
        exampleMaxPlotSec, minExampleDurSec);

    moveCandidates = collect_move_candidates_epochsplit( ...
        moveCandidates, start_end_mov, TrackingTime, AHV, TS, ...
        currentUnit.sessionID, currentUnit.trackingFile, currentUnit.epochLabel, ...
        exampleMaxPlotSec, minExampleDurSec);
end

%% -----------------------------
% Select low-AHV move example relative to rest example
% ------------------------------
if bestRestExample.found
    restMedianAHV = median(bestRestExample.ahv, 'omitnan');
    bestMoveExample = select_low_ahv_move_example_epochsplit(moveCandidates, restMedianAHV);
else
    fprintf('No REST example found. Selecting overall lowest-AHV MOVE example instead.\n');
    bestMoveExample = select_low_ahv_move_example_epochsplit(moveCandidates, NaN);
end

%% -----------------------------
% Scatter plot: AHV vs TS
% ONLY CHANGE:
%   TS < 30 cm/s  = pink
%   TS >= 30 cm/s = black
% ------------------------------

[ts_rest_plot, ahv_rest_plot] = subsample_xy_epochsplit(all_TS_rest, all_AHV_rest, maxScatterPts*100);
[ts_move_plot, ahv_move_plot] = subsample_xy_epochsplit(all_TS_move, all_AHV_move, maxScatterPts*100);

% Combine rest and move samples ONLY for scatter coloring.
% This keeps all previous rest/move calculations unchanged.
ts_plot  = [ts_rest_plot;  ts_move_plot];
ahv_plot = [ahv_rest_plot; ahv_move_plot];

% Convert TS to cm/s for plotting and thresholding
ts_plot_cm = ts_plot * 100;

% Threshold masks
pinkMask  = ts_plot_cm < 30;
blackMask = ts_plot_cm >= 30;

fig_scatter = figure('Units','normalized','Position',[0.23515625,0.028240740740741,0.382291666666667,0.916203703703704], 'Color','w');
hold on;

% Plot black first, then pink on top
hMove = plot(ahv_plot(blackMask), ts_plot_cm(blackMask), '.', 'Color', moveColor, 'MarkerSize', 1);
hRest = plot(ahv_plot(pinkMask),  ts_plot_cm(pinkMask),  '.', 'Color', restColor, 'MarkerSize', 1);

ylabel('TS (cm/s)');
xlabel('AHS (^\circ/s)');
set(gca, 'FontSize', 36);
xlim([0,1600])
ylim([0,250])
box off;
drawnow;
exportgraphics(fig_scatter, fullfile(outputDir, 'AHV_vs_TS_rest_vs_move.png'), 'Resolution', 800);

%% -----------------------------
% Pie chart
% ------------------------------
pieVals = [total_headmove_during_rest_s, total_headmove_during_move_s];

fig_pie = figure('Units','normalized','OuterPosition',[0.2 0.2 0.5 0.6], 'Color','w');

if sum(pieVals) > 0
    p = pie(pieVals);
    colormap([restColor; moveColor]);

    % Force colors onto the pie patches
    patchIdx = 1;
    for k = 1:numel(p)
        if isa(p(k), 'matlab.graphics.primitive.Patch')
            if patchIdx == 1
                p(k).FaceColor = restColor;
            elseif patchIdx == 2
                p(k).FaceColor = moveColor;
            end
            patchIdx = patchIdx + 1;
        end
    end

    legend({ ...
        sprintf('Head movement during pauses (%.1f%%)', 100*pieVals(1)/sum(pieVals)), ...
        sprintf('Head movement during locomotion (%.1f%%)', 100*pieVals(2)/sum(pieVals))}, ...
        'Location', 'bestoutside');

    title(sprintf('Head Movements During Pauses vs Locomotion [%s]', splitMode));
else
    text(0.5, 0.5, 'No head-movement time found', ...
        'HorizontalAlignment', 'center', 'FontSize', 14);
    axis off;
end

drawnow;
exportgraphics(fig_pie, fullfile(outputDir, 'HeadMovement_Rest_vs_Move_Pie.png'), 'Resolution', 300);

%% -----------------------------
% Print totals
% ------------------------------
fprintf('\n=====================================================\n');
fprintf('SPLIT MODE: %s\n', splitMode);
fprintf('TOTAL BODY REST TIME ACROSS ALL SESSIONS: %.2f s (%.2f min)\n', ...
    total_rest_time_s, total_rest_time_s/60);
fprintf('TOTAL BODY MOVE TIME ACROSS ALL SESSIONS: %.2f s (%.2f min)\n', ...
    total_move_time_s, total_move_time_s/60);

fprintf('HEAD-MOVEMENT TIME DURING BODY REST: %.2f s', total_headmove_during_rest_s);
if sum(pieVals) > 0
    fprintf(' (%.2f%%)\n', 100*total_headmove_during_rest_s/sum(pieVals));
else
    fprintf('\n');
end

fprintf('HEAD-MOVEMENT TIME DURING BODY MOVE: %.2f s', total_headmove_during_move_s);
if sum(pieVals) > 0
    fprintf(' (%.2f%%)\n', 100*total_headmove_during_move_s/sum(pieVals));
else
    fprintf('\n');
end
fprintf('=====================================================\n\n');

%% -----------------------------
% Example REST epoch
% AHV = solid, TS = dashed
% ------------------------------
if bestRestExample.found
    fig_rest = figure('Units','normalized','OuterPosition',[0.1 0.1 0.7 0.7], 'Color','w');

    subplot(2,1,1);
    plot(bestRestExample.t, bestRestExample.ahv, '-', 'Color', restColor, 'LineWidth', 1.5);
    ylabel('Angular Head Speed (^\circ/s)');
    title(sprintf('REST Example | Session %s | %s | %s | %.2f s shown', ...
        bestRestExample.sessionID, bestRestExample.fileLabel, ...
        bestRestExample.epochLabel, bestRestExample.plotDuration));
    box off;
    set(gca, 'FontSize', 12);

    subplot(2,1,2);
    plot(bestRestExample.t, bestRestExample.ts*100, '--', 'Color', restColor, 'LineWidth', 1.5);
    xlabel('Time (s)');
    ylabel('Translational Speed (cm/s)');
    box off;
    set(gca, 'FontSize', 12);

    drawnow;
    exportgraphics(fig_rest, fullfile(outputDir, 'Example_REST_epoch_AHV_TS.png'), 'Resolution', 300);
else
    fprintf('No valid REST example epoch found.\n');
end

%% -----------------------------
% Example MOVE epoch
% Low-AHV move example relative to rest
% AHV = solid, TS = dashed
% ------------------------------
if bestMoveExample.found
    fig_mov = figure('Units','normalized','OuterPosition',[0.1 0.1 0.7 0.7], 'Color','w');

    subplot(2,1,1);
    plot(bestMoveExample.t, bestMoveExample.ahv, '-', 'Color', moveColor, 'LineWidth', 1.5);
    ylabel('Angular Head Speed (^\circ/s)');
    title(sprintf('LOW-AHV MOVE Example | Session %s | %s | %s | %.2f s shown', ...
        bestMoveExample.sessionID, bestMoveExample.fileLabel, ...
        bestMoveExample.epochLabel, bestMoveExample.plotDuration));
    box off;
    set(gca, 'FontSize', 12);

    subplot(2,1,2);
    plot(bestMoveExample.t, bestMoveExample.ts*100, '--', 'Color', moveColor, 'LineWidth', 1.5);
    xlabel('Time (s)');
    ylabel('Translational Speed (cm/s)');
    box off;
    set(gca, 'FontSize', 12);

    drawnow;
    exportgraphics(fig_mov, fullfile(outputDir, 'Example_LOW_AHV_MOVE_epoch_AHV_TS.png'), 'Resolution', 300);
else
    fprintf('No valid MOVE example epoch found.\n');
end

%% -----------------------------
% Standalone legend-only figure for trace styles
% AHV = solid, TS = dashed
% ------------------------------
fig_trace_legend = figure('Units','normalized','OuterPosition',[0.35 0.35 0.30 0.20], 'Color','w');
ax_leg = axes(fig_trace_legend);
hold(ax_leg, 'on');

h1 = plot(ax_leg, nan, nan, '-',  'Color', restColor, 'LineWidth', 2);
h2 = plot(ax_leg, nan, nan, '--', 'Color', restColor, 'LineWidth', 2);
h3 = plot(ax_leg, nan, nan, '-',  'Color', moveColor, 'LineWidth', 2);
h4 = plot(ax_leg, nan, nan, '--', 'Color', moveColor, 'LineWidth', 2);

legend(ax_leg, [h4 h2 h3 h1], ...
    {'Locomotion TS', 'Pause TS', ...
     'Locomotion AHS', 'Pause AHS'}, ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', 12);

axis(ax_leg, 'off');
drawnow;
exportgraphics(fig_trace_legend, fullfile(outputDir, 'Trace_Legend_Only.png'), 'Resolution', 300);

%% -----------------------------
% Standalone legend-only figure for scatter dots
% Rest = pink dot, Movement = black dot
% ------------------------------
fig_dot_legend = figure('Units','normalized','OuterPosition',[0.35 0.35 0.22 0.16], 'Color','w');
ax_dot_leg = axes(fig_dot_legend);
hold(ax_dot_leg, 'on');

hRestDot = plot(ax_dot_leg, nan, nan, '.', 'Color', restColor, 'MarkerSize', 18);
hMoveDot = plot(ax_dot_leg, nan, nan, '.', 'Color', moveColor, 'MarkerSize', 18);

legend(ax_dot_leg, [hRestDot hMoveDot], ...
    {'Pause', 'Locomotion'}, ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', 12);

axis(ax_dot_leg, 'off');
drawnow;
exportgraphics(fig_dot_legend, fullfile(outputDir, 'Scatter_Dot_Legend_Only.png'), 'Resolution', 300);

%% =========================================================
% Helper functions
% =========================================================
function analysisUnits = build_tracking_analysis_units_with_epoch_split(trackingFiles, trackingPaths, epochInfoPath, splitMode)
    trackingFiles = make_cellstr_epochsplit(trackingFiles);
    trackingPaths = make_cellstr_epochsplit(trackingPaths);

    if numel(trackingFiles) ~= numel(trackingPaths)
        error('trackingFiles and trackingPaths must have the same length.');
    end

    analysisUnits = struct('trackingFile', {}, 'trackingFullPath', {}, 'trackingPath', {}, ...
                           'subject', {}, 'sessionID', {}, 'epochLabel', {}, ...
                           'epochStart', {}, 'epochEnd', {}, 'originalIndex', {});

    epochMeta = [];
    if exist(epochInfoPath, 'file') == 2
        try
            epochMeta = readcell(epochInfoPath);
        catch
            warning('Could not read epoch split file: %s', epochInfoPath);
        end
    else
        warning('Epoch split not found: %s. Proceeding without seq2 splitting.', epochInfoPath);
    end

    for i = 1:numel(trackingFiles)
        trackName = trackingFiles{i};
        trackPath = trackingPaths{i};

        combo = [trackName ' ' trackPath];
        sessionID = extract_session_id_epochsplit(combo);
        subject = infer_subject_epochsplit(combo);

        [forageStart, memoryStart] = lookup_epoch_starts_epochsplit(epochMeta, sessionID);
        isSplitCandidate = contains(lower(combo), 'l_seq2') || contains(lower(combo), 'seq2');

        switch lower(splitMode)
            case 'foraging'
                if isSplitCandidate
                    if isfinite(forageStart)
                        analysisUnits(end+1) = make_tracking_unit_epochsplit(trackName, trackPath, subject, sessionID, ...
                            'Foraging', forageStart, memoryStart, i); %#ok<AGROW>
                    end
                else
                    analysisUnits(end+1) = make_tracking_unit_epochsplit(trackName, trackPath, subject, sessionID, ...
                        'Foraging', -inf, inf, i); %#ok<AGROW>
                end

            case {'sequence','memory'}
                if isSplitCandidate
                    if isfinite(memoryStart)
                        analysisUnits(end+1) = make_tracking_unit_epochsplit(trackName, trackPath, subject, sessionID, ...
                            'Memory', memoryStart, inf, i); %#ok<AGROW>
                    end
                else
                    analysisUnits(end+1) = make_tracking_unit_epochsplit(trackName, trackPath, subject, sessionID, ...
                        'Memory', -inf, inf, i); %#ok<AGROW>
                end

            otherwise % 'all'
                if isSplitCandidate
                    addedAny = false;
                    if isfinite(forageStart)
                        analysisUnits(end+1) = make_tracking_unit_epochsplit(trackName, trackPath, subject, sessionID, ...
                            'Foraging', forageStart, memoryStart, i); %#ok<AGROW>
                        addedAny = true;
                    end
                    if isfinite(memoryStart)
                        analysisUnits(end+1) = make_tracking_unit_epochsplit(trackName, trackPath, subject, sessionID, ...
                            'Memory', memoryStart, inf, i); %#ok<AGROW>
                        addedAny = true;
                    end
                    if ~addedAny
                        analysisUnits(end+1) = make_tracking_unit_epochsplit(trackName, trackPath, subject, sessionID, ...
                            'Full', -inf, inf, i); %#ok<AGROW>
                    end
                else
                    analysisUnits(end+1) = make_tracking_unit_epochsplit(trackName, trackPath, subject, sessionID, ...
                        'Full', -inf, inf, i); %#ok<AGROW>
                end
        end
    end
end

function unit = make_tracking_unit_epochsplit(trackName, trackPath, subject, sessionID, epochLabel, epochStart, epochEnd, originalIndex)
    unit.trackingFile = trackName;
    unit.trackingFullPath = fullfile(trackPath, trackName);
    unit.trackingPath = trackPath;
    unit.subject = subject;
    unit.sessionID = sessionID;
    unit.epochLabel = epochLabel;
    unit.epochStart = epochStart;
    unit.epochEnd = epochEnd;
    unit.originalIndex = originalIndex;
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

function x = force_column_epochsplit(x)
    if isempty(x)
        x = [];
        return;
    end

    x = double(x);
    if isrow(x)
        x = x.';
    end

    if size(x,2) > 1
        x = x(:,1);
    end
end

function TS = compute_translational_speed_epochsplit(bodyPos, t)
    bodyPos = double(bodyPos);
    t = force_column_epochsplit(t);

    if size(bodyPos,1) ~= numel(t)
        error('bodyPos and t must have the same number of rows/samples.');
    end

    if size(bodyPos,1) < 2
        TS = zeros(size(t));
        return;
    end

    dt = diff(t);
    validDt = dt(isfinite(dt) & dt > 0);
    if isempty(validDt)
        medDt = 1;
    else
        medDt = median(validDt);
    end

    dt = [medDt; dt];
    dt(~isfinite(dt) | dt <= 0) = medDt;

    dpos = [zeros(1,size(bodyPos,2)); diff(bodyPos,1,1)];
    TS = sqrt(sum(dpos.^2, 2)) ./ dt;
end

function mask = intervals_to_mask_epochsplit(t, intervals)
    t = force_column_epochsplit(t);
    mask = false(size(t));

    if isempty(intervals) || isempty(t)
        return;
    end

    for ii = 1:size(intervals,1)
        mask = mask | (t >= intervals(ii,1) & t <= intervals(ii,2));
    end
end

function totalDur = sum_interval_durations_epochsplit(intervals)
    if isempty(intervals)
        totalDur = 0;
    else
        totalDur = sum(intervals(:,2) - intervals(:,1));
    end
end

function totalOverlap = overlap_time_between_interval_sets_epochsplit(A, B)
    totalOverlap = 0;

    if isempty(A) || isempty(B)
        return;
    end

    for i = 1:size(A,1)
        for j = 1:size(B,1)
            overlap = max(0, min(A(i,2), B(j,2)) - max(A(i,1), B(j,1)));
            totalOverlap = totalOverlap + overlap;
        end
    end
end

function [xPlot, yPlot] = subsample_xy_epochsplit(x, y, maxPts)
    x = force_column_epochsplit(x);
    y = force_column_epochsplit(y);

    keep = isfinite(x) & isfinite(y);
    x = x(keep);
    y = y(keep);

    if numel(x) <= maxPts
        xPlot = x;
        yPlot = y;
        return;
    end

    idx = randperm(numel(x), maxPts);
    xPlot = x(idx);
    yPlot = y(idx);
end

function ex = init_example_struct_epochsplit(labelStr)
    ex = struct();
    ex.found = false;
    ex.type = labelStr;
    ex.duration = -inf;
    ex.plotDuration = NaN;
    ex.sessionID = '';
    ex.fileLabel = '';
    ex.epochLabel = '';
    ex.t = [];
    ex.ahv = [];
    ex.ts = [];
    ex.meanAHV = NaN;
    ex.medianAHV = NaN;
    ex.meanTS = NaN;
end

function bestExample = update_best_example_epochsplit(bestExample, intervals, t, ahv, ts, sessionID, fileLabel, epochLabel, exampleMaxPlotSec, minExampleDurSec)
    if isempty(intervals)
        return;
    end

    durations = intervals(:,2) - intervals(:,1);
    [durSorted, order] = sort(durations, 'descend');

    for kk = 1:numel(order)
        dur = durSorted(kk);

        if dur < minExampleDurSec
            break;
        end

        if dur <= bestExample.duration
            break;
        end

        idx = order(kk);
        interval = intervals(idx,:);

        plotStart = interval(1);
        plotEnd = min(interval(2), interval(1) + exampleMaxPlotSec);

        mask = t >= plotStart & t <= plotEnd;
        if sum(mask) < 2
            continue;
        end

        tSeg = t(mask);
        ahvSeg = ahv(mask);
        tsSeg = ts(mask);

        keep = isfinite(tSeg) & isfinite(ahvSeg) & isfinite(tsSeg);
        if sum(keep) < 2
            continue;
        end

        tSeg = tSeg(keep);
        ahvSeg = ahvSeg(keep);
        tsSeg = tsSeg(keep);

        bestExample.found = true;
        bestExample.duration = dur;
        bestExample.plotDuration = tSeg(end) - tSeg(1);
        bestExample.sessionID = sessionID;
        bestExample.fileLabel = fileLabel;
        bestExample.epochLabel = epochLabel;
        bestExample.t = tSeg - tSeg(1);
        bestExample.ahv = ahvSeg;
        bestExample.ts = tsSeg;
        bestExample.meanAHV = mean(ahvSeg, 'omitnan');
        bestExample.medianAHV = median(ahvSeg, 'omitnan');
        bestExample.meanTS = mean(tsSeg, 'omitnan');
        return;
    end
end

function moveCandidates = collect_move_candidates_epochsplit(moveCandidates, intervals, t, ahv, ts, sessionID, fileLabel, epochLabel, exampleMaxPlotSec, minExampleDurSec)

    if isempty(intervals)
        return;
    end

    for idx = 1:size(intervals,1)
        interval = intervals(idx,:);
        dur = interval(2) - interval(1);

        if dur < minExampleDurSec
            continue;
        end

        plotStart = interval(1);
        plotEnd = min(interval(2), interval(1) + exampleMaxPlotSec);

        mask = t >= plotStart & t <= plotEnd;
        if sum(mask) < 2
            continue;
        end

        tSeg = t(mask);
        ahvSeg = ahv(mask);
        tsSeg = ts(mask);

        keep = isfinite(tSeg) & isfinite(ahvSeg) & isfinite(tsSeg);
        if sum(keep) < 2
            continue;
        end

        tSeg = tSeg(keep);
        ahvSeg = ahvSeg(keep);
        tsSeg = tsSeg(keep);

        cand = init_example_struct_epochsplit('Move');
        cand.found = true;
        cand.duration = dur;
        cand.plotDuration = tSeg(end) - tSeg(1);
        cand.sessionID = sessionID;
        cand.fileLabel = fileLabel;
        cand.epochLabel = epochLabel;
        cand.t = tSeg - tSeg(1);
        cand.ahv = ahvSeg;
        cand.ts = tsSeg;
        cand.meanAHV = mean(ahvSeg, 'omitnan');
        cand.medianAHV = median(ahvSeg, 'omitnan');
        cand.meanTS = mean(tsSeg, 'omitnan');

        if isempty(moveCandidates)
            moveCandidates = cand;
        else
            moveCandidates(end+1) = cand; %#ok<AGROW>
        end
    end
end

function bestMoveExample = select_low_ahv_move_example_epochsplit(moveCandidates, restMedianAHV)

    bestMoveExample = init_example_struct_epochsplit('Move');

    if isempty(moveCandidates)
        fprintf('No MOVE candidates found.\n');
        return;
    end

    medAHV = [moveCandidates.medianAHV];
    durVec = [moveCandidates.duration];

    if isfinite(restMedianAHV)
        belowMask = medAHV < restMedianAHV;
    else
        belowMask = true(size(medAHV));
    end

    if any(belowMask)
        candidateIdx = find(belowMask);
    else
        fprintf('No MOVE candidates had median AHV below REST median AHV. Using overall lowest-AHV MOVE candidate.\n');
        candidateIdx = 1:numel(moveCandidates);
    end

    candidateMedAHV = medAHV(candidateIdx);
    candidateDurVec = durVec(candidateIdx);

    scoreMat = [candidateMedAHV(:), -candidateDurVec(:)];
    [~, localOrder] = sortrows(scoreMat, [1 2]);
    pickIdx = candidateIdx(localOrder(1));

    bestMoveExample = moveCandidates(pickIdx);

    fprintf('Selected MOVE example:\n');
    fprintf('  Session: %s\n', bestMoveExample.sessionID);
    fprintf('  File: %s\n', bestMoveExample.fileLabel);
    fprintf('  Epoch: %s\n', bestMoveExample.epochLabel);
    fprintf('  Duration shown: %.2f s\n', bestMoveExample.plotDuration);
    fprintf('  MOVE median AHV: %.2f deg/s\n', bestMoveExample.medianAHV);
    if isfinite(restMedianAHV)
        fprintf('  REST median AHV reference: %.2f deg/s\n', restMedianAHV);
    end
end

function [E_t, mode] = epochsToTime(E, neural_time)
% Accepts Nx2 or 2xN and converts to time intervals.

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