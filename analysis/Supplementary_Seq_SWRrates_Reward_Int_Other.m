%% =========================================================
% Sequence_only_reward_intermediate_other_violin.m
%
% PURPOSE:
%   Load only MEMORY ALTERNATION / sequence epochs once,
%   compute reward / intermediate / other SWR rates from body position,
%   and plot the violin plot.
%
% EXPECTED IN WORKSPACE:
%   swrFiles        - cell array of SWR .mat filenames
%   swrPath         - folder containing SWR files
%   trackingFiles   - cell array of tracking .mat filenames
%   trackingPaths   - cell array of folders for tracking files
%
% REQUIRED FILES:
%   wallfaceceters.mat
%   3Dpartionswithfloor.mat
%   recording_notes.xlsx
%
% REQUIRED HELPERS ON PATH:
%   gym.m
%   violinplot.m
%
% OUTPUT:
%   Violin plot comparing:
%       Reward faces
%       Intermediate faces
%       Other faces
%
% NOTES:
%   - Loads each sequence session ONCE
%   - Uses body-position labels only
%   - Boxplots stay black
%   - Median lines match violin edge colors with linewidth 3
%% =========================================================

% clc; clear; close all;

%% ---------------- checks ----------------
assert(exist('swrFiles','var')==1, 'Need swrFiles in workspace.');
assert(exist('swrPath','var')==1, 'Need swrPath in workspace.');
assert(exist('trackingFiles','var')==1, 'Need trackingFiles in workspace.');
assert(exist('trackingPaths','var')==1, 'Need trackingPaths in workspace.');

if ischar(swrFiles),      swrFiles = {swrFiles}; end
if ischar(trackingFiles), trackingFiles = {trackingFiles}; end

assert(numel(swrFiles) == numel(trackingFiles), ...
    'swrFiles and trackingFiles must be the same length.');
assert(numel(trackingPaths) == numel(trackingFiles), ...
    'trackingPaths and trackingFiles must be the same length.');

%% ---------------- load static files ----------------
facecenterspath = swr_path('maze','wallfaceceters.mat');
quadrantspath   = swr_path('maze','3Dpartionswithfloor.mat');
epochInfoPath   = swr_path('recording_notes.xlsx');

load(facecenterspath);   %#ok<LOAD>
load(quadrantspath);     %#ok<LOAD>

%% ---------------- build sequence-only units ----------------
sequenceUnits = build_analysis_units_with_epoch_split( ...
    swrFiles, swrPath, trackingPaths, trackingFiles, epochInfoPath, 'sequence');

fprintf('\nTotal sequence units to process: %d\n', numel(sequenceUnits));

%% ---------------- accumulators ----------------
seq_session_rippleCounts_body      = [];
seq_session_durationInSeconds_body = [];
seq_all_heatm_body                 = [];
seq_all_labels_body                = [];
seq_all_SWR_labels_body            = [];
seq_centers_body                   = [];

%% ---------------- process each sequence unit ONCE ----------------
for session = 1:length(sequenceUnits)
    fprintf('\n--- Sequence session %d/%d ---\n', session, length(sequenceUnits));

    currentUnit = sequenceUnits(session);

    load(currentUnit.swrFullPath, 'SWR_results');
    load(currentUnit.trackingFullPath, 'TrackingData');

    if ~exist('SWR_results','var') || isempty(SWR_results)
        warning('Missing SWR_results in %s. Skipping.', currentUnit.swrFullPath);
        continue;
    end
    if ~exist('TrackingData','var') || isempty(TrackingData) || ~isfield(TrackingData,'neural_time')
        warning('Missing TrackingData.neural_time in %s. Skipping.', currentUnit.trackingFullPath);
        continue;
    end

    % Restrict to sequence epoch
    epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, TrackingData.neural_time);
    epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd, TrackingData.neural_time);
    epochMask  = TrackingData.neural_time >= epochStart & TrackingData.neural_time <= epochEnd;

    SWR_results = filter_swr_results_to_epoch_epochsplit(SWR_results, epochStart, epochEnd);

    if isempty(SWR_results) || isempty(SWR_results(1).time)
        warning('No valid SWR results left after epoch restriction for %s. Skipping.', currentUnit.swrFile);
        clear SWR_results TrackingData
        continue;
    end

    % Body position only
    XPosition = TrackingData.XPosition;
    YPosition = TrackingData.YPosition;
    ZPosition = TrackingData.ZPosition;
    heatm_body_full = [XPosition, YPosition, ZPosition];
    heatm_body      = heatm_body_full(epochMask, :);

    TrackingTime = TrackingData.neural_time(epochMask);
    time         = SWR_results(1).time / 1000;

    if isempty(heatm_body) || isempty(TrackingTime)
        warning('Empty body position or tracking time for %s. Skipping.', currentUnit.swrFile);
        clear SWR_results TrackingData
        continue;
    end

    % Match SWR events to tracking samples
    [~, matching_indices] = find_SWR_indices(SWR_results, TrackingTime, time);

    % Assign quadrant labels to body positions
    [labels_body, seq_centers_body] = assign_quadrant_labels(heatm_body, all_quads);

    % Pool full body heatmap + labels
    seq_all_heatm_body  = [seq_all_heatm_body; heatm_body];
    seq_all_labels_body = [seq_all_labels_body; labels_body];

    % Build per-event labels
    SWR_quadlabel_body = cell(size(matching_indices, 1), 1);
    for x = 1:size(matching_indices, 1)
        SWR_quadlabel_body{x} = labels_body(matching_indices(x,1):matching_indices(x,2));
    end

    % Pool all SWR labels
    for x = 1:numel(SWR_quadlabel_body)
        seq_all_SWR_labels_body = [seq_all_SWR_labels_body; SWR_quadlabel_body{x}];
    end

    % Compute duration + ripple counts for this sequence epoch
    [tmp_rippleCounts_body, tmp_durationInSeconds_body] = ...
        compute_sequence_body_metrics_current_epoch(SWR_quadlabel_body, labels_body, TrackingTime);

    seq_session_rippleCounts_body      = [seq_session_rippleCounts_body; tmp_rippleCounts_body];
    seq_session_durationInSeconds_body = [seq_session_durationInSeconds_body; tmp_durationInSeconds_body];

    clear SWR_results TrackingData
end

%% ---------------- define reward/intermediate/other faces ----------------
sequence_reward_faces_all   = [5, 6, 9, 10];
sequence_intermediate_faces = [37,39,41,53,55,57];
sequence_other_faces_all    = setdiff(1:72, [sequence_reward_faces_all, sequence_intermediate_faces]); %#ok<NASGU>

%% ---------------- session-specific rate extraction ----------------
threshold_time_seq = 1; % seconds
useKruskalWallis_sequence = 1;
sequenceRewardFaceMap = get_sequence_reward_face_map_epochsplit();

session_reward_rates_body_seq       = [];
session_intermediate_rates_body_seq = [];
session_other_rates_body_seq        = [];

for i = 1:size(seq_session_durationInSeconds_body, 1)
    reward_faces_seq = lookup_sequence_reward_faces_epochsplit(sequenceUnits(i), sequenceRewardFaceMap);

    valid_faces_seq = find(seq_session_durationInSeconds_body(i, :) >= threshold_time_seq);

    session_selected_faces_seq     = intersect(reward_faces_seq, valid_faces_seq);
    session_intermediate_faces_seq = intersect(sequence_intermediate_faces, valid_faces_seq);
    session_other_faces_seq        = setdiff(valid_faces_seq, [session_selected_faces_seq, session_intermediate_faces_seq]);

    session_reward_rates_body_seq = [session_reward_rates_body_seq, ...
        safe_rate_divide( ...
            seq_session_rippleCounts_body(i, session_selected_faces_seq), ...
            seq_session_durationInSeconds_body(i, session_selected_faces_seq))];

    session_intermediate_rates_body_seq = [session_intermediate_rates_body_seq, ...
        safe_rate_divide( ...
            seq_session_rippleCounts_body(i, session_intermediate_faces_seq), ...
            seq_session_durationInSeconds_body(i, session_intermediate_faces_seq))];

    session_other_rates_body_seq = [session_other_rates_body_seq, ...
        safe_rate_divide( ...
            seq_session_rippleCounts_body(i, session_other_faces_seq), ...
            seq_session_durationInSeconds_body(i, session_other_faces_seq))];
end

% Replace NaNs with zero to match your prior workflow
sequence_conditions = { ...
    session_reward_rates_body_seq, ...
    session_intermediate_rates_body_seq, ...
    session_other_rates_body_seq};

for i = 1:length(sequence_conditions)
    sequence_conditions{i}(isnan(sequence_conditions{i})) = 0;
end

[session_reward_rates_body_seq, session_intermediate_rates_body_seq, session_other_rates_body_seq] = deal(sequence_conditions{:});

%% ---------------- make the violin plot ----------------
plot_sequence_location_violin_epochsplit( ...
    session_reward_rates_body_seq, ...
    session_intermediate_rates_body_seq, ...
    session_other_rates_body_seq);

%% ---------------- stats ----------------
[h_sel_seq, ~] = kstest((session_reward_rates_body_seq - mean(session_reward_rates_body_seq)) / std(session_reward_rates_body_seq));
[h_int_seq, ~] = kstest((session_intermediate_rates_body_seq - mean(session_intermediate_rates_body_seq)) / std(session_intermediate_rates_body_seq));
[h_oth_seq, ~] = kstest((session_other_rates_body_seq - mean(session_other_rates_body_seq)) / std(session_other_rates_body_seq));

if useKruskalWallis_sequence
    all_groups_body_seq = [session_reward_rates_body_seq'; ...
                           session_intermediate_rates_body_seq'; ...
                           session_other_rates_body_seq'];

    group_labels_body_seq = [ones(size(session_reward_rates_body_seq))'; ...
                             2 * ones(size(session_intermediate_rates_body_seq))'; ...
                             3 * ones(size(session_other_rates_body_seq))'];

    [p_kw_seq, ~, ~] = kruskalwallis(all_groups_body_seq, group_labels_body_seq, 'off');
    disp(['Sequence Kruskal-Wallis p-value: ', num2str(p_kw_seq)]);

    if p_kw_seq < 0.06
        [p_rs_sel_int_seq, ~, ~] = ranksum(session_reward_rates_body_seq, session_intermediate_rates_body_seq, 'tail', 'right');
        [p_rs_sel_oth_seq, ~, ~] = ranksum(session_reward_rates_body_seq, session_other_rates_body_seq, 'tail', 'right');
        [p_rs_int_oth_seq, ~, ~] = ranksum(session_intermediate_rates_body_seq, session_other_rates_body_seq, 'tail', 'right');

        disp(['Sequence Wilcoxon rank-sum (Reward vs Intermediate) p-value: ', num2str(p_rs_sel_int_seq)]);
        disp(['Sequence Wilcoxon rank-sum (Reward vs Other) p-value: ', num2str(p_rs_sel_oth_seq)]);
        disp(['Sequence Wilcoxon rank-sum (Intermediate vs Other) p-value: ', num2str(p_rs_int_oth_seq)]);
    else
        disp('No significant difference detected by sequence Kruskal-Wallis test.');
    end
else
    all_groups_body_seq = [session_reward_rates_body_seq'; ...
                           session_intermediate_rates_body_seq'; ...
                           session_other_rates_body_seq'];

    group_labels_body_seq = [ones(size(session_reward_rates_body_seq))'; ...
                             2 * ones(size(session_intermediate_rates_body_seq))'; ...
                             3 * ones(size(session_other_rates_body_seq))'];

    [p_anova_seq, ~, stats_anova_seq] = anova1(all_groups_body_seq, group_labels_body_seq, 'off');
    disp(['Sequence ANOVA p-value: ', num2str(p_anova_seq)]);

    if p_anova_seq < 0.05
        fprintf('Sequence analysis significant difference detected; performing post hoc pairwise comparisons (Bonferroni correction).\n');
        postHocResults_seq = multcompare(stats_anova_seq, 'CType', 'bonferroni', 'Display', 'off');
        groupNames_seq = {'Reward', 'Intermediate', 'Other'};

        for i = 1:size(postHocResults_seq, 1)
            g1 = postHocResults_seq(i, 1);
            g2 = postHocResults_seq(i, 2);
            p  = postHocResults_seq(i, 6);

            significance = 'Not Significant';
            if p < 0.05
                significance = 'Significant';
            end

            fprintf('Sequence %s vs. %s: p = %.15e (Bonferroni) - %s\n', ...
                groupNames_seq{g1}, groupNames_seq{g2}, p, significance);
        end
    else
        fprintf('No significant difference detected by sequence ANOVA.\n');
    end
end

disp(['Sequence Reward Rates (Body) - Mean: ', num2str(mean(session_reward_rates_body_seq)), ...
      ', Std: ', num2str(std(session_reward_rates_body_seq)), ...
      ', Median: ', num2str(median(session_reward_rates_body_seq))]);

disp(['Sequence Intermediate Rates (Body) - Mean: ', num2str(mean(session_intermediate_rates_body_seq)), ...
      ', Std: ', num2str(std(session_intermediate_rates_body_seq)), ...
      ', Median: ', num2str(median(session_intermediate_rates_body_seq))]);

disp(['Sequence Other Rates (Body) - Mean: ', num2str(mean(session_other_rates_body_seq)), ...
      ', Std: ', num2str(std(session_other_rates_body_seq)), ...
      ', Median: ', num2str(median(session_other_rates_body_seq))]);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% ============================== HELPERS ================================
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function rates = safe_rate_divide(counts, durations)
    rates = counts ./ durations;
    rates(~isfinite(rates)) = NaN;
end

function [tmp_rippleCounts_body, tmp_durationInSeconds_body] = ...
    compute_sequence_body_metrics_current_epoch(SWR_quadlabel_body, labels_body, TrackingTime)

    tmp_rippleCounts_body      = zeros(1,72);
    tmp_durationInSeconds_body = zeros(1,72);

    min_length = min([length(labels_body), length(TrackingTime)]);
    labels_body_use  = labels_body(1:min_length);
    TrackingTime_use = TrackingTime(1:min_length);

    % Total duration in each face for this epoch
    for label = 1:72
        valid_indices = find(labels_body_use == label);
        tmp_durationInSeconds_body(label) = compute_duration(valid_indices, TrackingTime_use);
    end

    % Assign each SWR to the label present during that SWR whose
    % overall epoch occupancy is largest
    for x = 1:numel(SWR_quadlabel_body)
        body_labels = unique(SWR_quadlabel_body{x}(:))';
        body_labels(body_labels == 0 | isnan(body_labels)) = [];

        if isempty(body_labels)
            continue;
        end

        dominantLabel_body = [];
        maxDuration_body   = -inf;

        for ii = 1:numel(body_labels)
            label = body_labels(ii);
            thisDur = tmp_durationInSeconds_body(label);

            if thisDur > maxDuration_body
                maxDuration_body   = thisDur;
                dominantLabel_body = label;
            end
        end

        if ~isempty(dominantLabel_body)
            tmp_rippleCounts_body(dominantLabel_body) = ...
                tmp_rippleCounts_body(dominantLabel_body) + 1;
        end
    end
end

function total_duration = compute_duration(valid_indices, neural_time)
    if isempty(valid_indices)
        total_duration = 0;
        return;
    end

    segment_breaks = find(diff(valid_indices) > 1);
    segment_starts = [1; segment_breaks + 1];
    segment_ends   = [segment_breaks; length(valid_indices)];

    total_duration = 0;
    for seg = 1:length(segment_starts)
        idx_range = valid_indices(segment_starts(seg):segment_ends(seg));
        total_duration = total_duration + (neural_time(idx_range(end)) - neural_time(idx_range(1)));
    end
end

function [included_ripples, matching_indices] = find_SWR_indices(SWR_results, TrackingTime, time)
    included_ripples = [];
    matching_indices = [];

    for x = 1:numel(SWR_results)
        if ~isfield(SWR_results(x),'Indices') || isempty(SWR_results(x).Indices)
            continue;
        end

        indices = SWR_results(x).Indices;
        for event = 1:size(indices, 1)
            ripple_start_seconds = time(indices(event, 1));
            ripple_end_seconds   = time(indices(event, 2));

            for j = 1:numel(TrackingTime)
                if j < numel(TrackingTime) && ...
                        ripple_start_seconds >= TrackingTime(j) && ...
                        ripple_start_seconds < TrackingTime(j + 1)

                    for k = j:numel(TrackingTime)
                        if ripple_end_seconds <= TrackingTime(k)
                            included_ripples = [included_ripples; ripple_start_seconds, ripple_end_seconds];
                            matching_indices = [matching_indices; j, k];
                            break;
                        end
                    end
                    break;
                end
            end
        end
    end
end

function [labels, centers] = assign_quadrant_labels(heatm, all_quads)
    num_quadrants = size(all_quads, 1) / 4;
    centers = zeros(num_quadrants, 3);

    for i = 1:num_quadrants
        startIdx = (i-1)*4 + 1;
        quad_points = all_quads(startIdx:startIdx+3, :);
        centers(i, :) = mean(quad_points, 1);
    end

    labels = zeros(size(heatm, 1), 1);
    for idx = 1:size(heatm, 1)
        point = heatm(idx, :);
        distances = sqrt(sum((centers - point).^2, 2));
        [~, closest_center] = min(distances);
        labels(idx) = closest_center;
    end
end

function analysisUnits = build_analysis_units_with_epoch_split(swrFiles, swrPath, trackingPaths, trackingFiles, epochInfoPath, splitMode)
    if ischar(swrFiles), swrFiles = {swrFiles}; end

    analysisUnits = struct('swrFile', {}, 'swrFullPath', {}, ...
                           'trackingFile', {}, 'trackingFullPath', {}, ...
                           'trackingPath', {}, 'subject', {}, ...
                           'sessionID', {}, 'epochLabel', {}, ...
                           'epochStart', {}, 'epochEnd', {}, ...
                           'originalIndex', {});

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

    for i = 1:numel(swrFiles)
        swrName   = swrFiles{i};
        trackName = trackingFiles{i};
        combo     = [swrName ' ' trackName ' ' trackingPaths{i}];

        sessionID = extract_session_id_epochsplit(combo);
        subject   = infer_subject_epochsplit(combo);
        [forageStart, memoryStart] = lookup_epoch_starts_epochsplit(epochMeta, sessionID);

        isSplitCandidate = contains(lower(combo), 'l_seq2') || contains(lower(combo), 'seq2');

        switch lower(splitMode)
            case 'foraging'
                if isSplitCandidate
                    if isfinite(forageStart)
                        analysisUnits(end+1) = make_unit_epochsplit( ...
                            swrName, swrPath, trackName, trackingPaths{i}, ...
                            subject, sessionID, 'Foraging', forageStart, memoryStart, i); %#ok<AGROW>
                    end
                else
                    analysisUnits(end+1) = make_unit_epochsplit( ...
                        swrName, swrPath, trackName, trackingPaths{i}, ...
                        subject, sessionID, 'Foraging', -inf, inf, i); %#ok<AGROW>
                end

            case {'sequence','memory'}
                if isSplitCandidate
                    if isfinite(memoryStart)
                        analysisUnits(end+1) = make_unit_epochsplit( ...
                            swrName, swrPath, trackName, trackingPaths{i}, ...
                            subject, sessionID, 'Memory', memoryStart, inf, i); %#ok<AGROW>
                    end
                else
                    analysisUnits(end+1) = make_unit_epochsplit( ...
                        swrName, swrPath, trackName, trackingPaths{i}, ...
                        subject, sessionID, 'Memory', -inf, inf, i); %#ok<AGROW>
                end

            otherwise
                if isSplitCandidate
                    if isfinite(forageStart)
                        analysisUnits(end+1) = make_unit_epochsplit( ...
                            swrName, swrPath, trackName, trackingPaths{i}, ...
                            subject, sessionID, 'Foraging', forageStart, memoryStart, i); %#ok<AGROW>
                    end
                    if isfinite(memoryStart)
                        analysisUnits(end+1) = make_unit_epochsplit( ...
                            swrName, swrPath, trackName, trackingPaths{i}, ...
                            subject, sessionID, 'Memory', memoryStart, inf, i); %#ok<AGROW>
                    end
                else
                    analysisUnits(end+1) = make_unit_epochsplit( ...
                        swrName, swrPath, trackName, trackingPaths{i}, ...
                        subject, sessionID, 'Full', -inf, inf, i); %#ok<AGROW>
                end
        end
    end
end

function unit = make_unit_epochsplit(swrName, swrPath, trackName, trackPath, subject, sessionID, epochLabel, epochStart, epochEnd, originalIndex)
    unit.swrFile          = swrName;
    unit.swrFullPath      = fullfile(swrPath, swrName);
    unit.trackingFile     = trackName;
    unit.trackingFullPath = fullfile(trackPath, trackName);
    unit.trackingPath     = trackPath;
    unit.subject          = subject;
    unit.sessionID        = sessionID;
    unit.epochLabel       = epochLabel;
    unit.epochStart       = epochStart;
    unit.epochEnd         = epochEnd;
    unit.originalIndex    = originalIndex;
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
        val = sessionCol{r};
        candidate = normalize_session_id_epochsplit(val);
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

function sessionID = extract_session_id_epochsplit(textIn)
    tokens = regexp(textIn, '(\d{6})', 'tokens', 'once');
    if isempty(tokens)
        sessionID = '';
    else
        sessionID = tokens{1};
    end
end

function subject = infer_subject_epochsplit(textIn)
    s = lower(textIn);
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

function SWR_results_out = filter_swr_results_to_epoch_epochsplit(SWR_results_in, epochStart, epochEnd)
    SWR_results_out = SWR_results_in;

    for ch = 1:numel(SWR_results_out)
        if isempty(SWR_results_out(ch)) || ...
           ~isfield(SWR_results_out(ch), 'Indices') || ...
           isempty(SWR_results_out(ch).Indices)
            continue;
        end

        keep = true(size(SWR_results_out(ch).Indices,1),1);

        if isfield(SWR_results_out(ch), 'time') && ~isempty(SWR_results_out(ch).time)
            tSec = SWR_results_out(ch).time(:) / 1000;
            idx = SWR_results_out(ch).Indices;
            idx(:,1) = max(idx(:,1),1);
            idx(:,2) = min(idx(:,2), numel(tSec));
            eventStarts = tSec(idx(:,1));
            eventEnds   = tSec(idx(:,2));
            keep = eventStarts >= epochStart & eventEnds <= epochEnd;
        end

        SWR_results_out(ch) = trim_event_fields_epochsplit(SWR_results_out(ch), keep);
    end
end

function S = trim_event_fields_epochsplit(S, keep)
    eventFields = {'Indices','SWR_Ripple_Indices','SWR_SW_Indices','Ripplecenters','Category','MoveCategory'};
    nEvents = numel(keep);

    for k = 1:numel(eventFields)
        f = eventFields{k};
        if isfield(S,f) && ~isempty(S.(f))
            val = S.(f);
            if isvector(val) && numel(val) == nEvents
                S.(f) = val(keep);
            elseif size(val,1) == nEvents
                S.(f) = val(keep,:);
            elseif size(val,2) == nEvents
                S.(f) = val(:,keep);
            end
        end
    end

    if isfield(S,'Features') && isstruct(S.Features)
        fn = fieldnames(S.Features);
        for i = 1:numel(fn)
            val = S.Features.(fn{i});
            if isempty(val), continue; end

            if isvector(val) && numel(val) == nEvents
                S.Features.(fn{i}) = val(keep);
            elseif size(val,1) == nEvents
                S.Features.(fn{i}) = val(keep,:);
            elseif size(val,2) == nEvents
                S.Features.(fn{i}) = val(:,keep);
            end
        end
    end
end

function sequenceRewardFaceMap = get_sequence_reward_face_map_epochsplit()
    sequenceRewardFaceMap = containers.Map('KeyType','char','ValueType','any');

    % Original mapping
    sequenceRewardFaceMap('20190429') = [6,10];
    sequenceRewardFaceMap('20190521') = [5,6];
    sequenceRewardFaceMap('20190527') = [9,5];
    sequenceRewardFaceMap('20190530') = [5,10];
    sequenceRewardFaceMap('20190603') = [5,9];
    sequenceRewardFaceMap('20190604') = [9,10];

    % Broader fallbacks
    sequenceRewardFaceMap('201904') = [6,10];
    sequenceRewardFaceMap('201905') = [5,6];
    sequenceRewardFaceMap('201906') = [5,9];
end

function reward_faces = lookup_sequence_reward_faces_epochsplit(currentUnit, sequenceRewardFaceMap)
    reward_faces = [5, 6, 9, 10]; % default pooled fallback

    candidateStrings = {currentUnit.swrFile, currentUnit.trackingFile, currentUnit.trackingPath, currentUnit.sessionID};
    candidateKeys = {};

    for ii = 1:numel(candidateStrings)
        s = char(string(candidateStrings{ii}));
        if isempty(s)
            continue;
        end

        tok8 = regexp(s, '(\d{8})', 'tokens');
        if ~isempty(tok8)
            for jj = 1:numel(tok8)
                candidateKeys{end+1} = tok8{jj}{1}; %#ok<AGROW>
            end
        end

        tok6 = regexp(s, '(\d{6})', 'tokens');
        if ~isempty(tok6)
            for jj = 1:numel(tok6)
                candidateKeys{end+1} = tok6{jj}{1}; %#ok<AGROW>
            end
        end
    end

    if ~isempty(candidateKeys)
        candidateKeys = unique(candidateKeys, 'stable');
        for ii = 1:numel(candidateKeys)
            if isKey(sequenceRewardFaceMap, candidateKeys{ii})
                reward_faces = sequenceRewardFaceMap(candidateKeys{ii});
                return;
            end
        end
    end
end

function plot_sequence_location_violin_epochsplit(session_reward_rates_body, session_intermediate_rates_body, session_other_rates_body)
    session_reward_rates_body_no_outliers       = rmoutliers(session_reward_rates_body, "percentiles", [1, 100]);
    session_intermediate_rates_body_no_outliers = rmoutliers(session_intermediate_rates_body, "percentiles", [1, 100]);
    session_other_rates_body_no_outliers        = rmoutliers(session_other_rates_body, "percentiles", [1, 100]);

    colors_SWR = [0.5, 0, 0; ...
                  0.7, 0.5, 0; ...
                  0.5, 0.5, 0.5];

    figure; hold on;

    boxplot(session_reward_rates_body_no_outliers,       'Positions', 1, 'Colors', 'k', 'Widths', 0.1, 'Symbol', '');
    boxplot(session_intermediate_rates_body_no_outliers, 'Positions', 2, 'Colors', 'k', 'Widths', 0.1, 'Symbol', '');
    boxplot(session_other_rates_body_no_outliers,        'Positions', 3, 'Colors', 'k', 'Widths', 0.1, 'Symbol', '');

    set(findobj(gca, 'Tag', 'Box'),     'LineWidth', 1.5)
    set(findobj(gca, 'Tag', 'Whisker'), 'LineWidth', 1.5)
    set(findobj(gca, 'Tag', 'Cap'),     'LineWidth', 1.5)
    color_boxplot_medians_epochsplit(gca, [1 2 3], colors_SWR);

    % Add jittered dots
    plotJitteredDots_epochsplit(gca, 1, session_reward_rates_body_no_outliers,       colors_SWR(1,:), 0.08, 12, 0.35);
    plotJitteredDots_epochsplit(gca, 2, session_intermediate_rates_body_no_outliers, colors_SWR(2,:), 0.08, 12, 0.35);
    plotJitteredDots_epochsplit(gca, 3, session_other_rates_body_no_outliers,        colors_SWR(3,:), 0.08, 12, 0.35);

    title('Sequence Epochs: SWR Rates (Body Condition - Session Based): Reward vs Intermediate vs Other Faces');
    ylabel('SWR Rate (events/sec)');
    xticks([1 2 3]);
    xticklabels({'Reward', 'Intermediate', 'Other'});
    ylim([0, .7]);
    set(gca, 'FontSize', 14);
    grid on;
    hold off;
end

function plotJitteredDots_epochsplit(ax, xCenter, data, dotColor, jitterWidth, markerSize, alphaVal)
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

function color_boxplot_medians_epochsplit(ax, positions, colorMap)
    hMed = findobj(ax, 'Tag', 'Median');
    for k = 1:numel(hMed)
        xmid = mean(hMed(k).XData);
        [~, idx] = min(abs(positions - xmid));
        hMed(k).Color = colorMap(idx, :);
        hMed(k).LineWidth = 3;
    end
end