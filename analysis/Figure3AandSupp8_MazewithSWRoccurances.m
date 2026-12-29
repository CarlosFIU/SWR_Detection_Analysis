%% MAPS ONLY: Foraging + C-sequence SWR location figures
% This script generates:
% 1) View SWRs: reward red, other blue
% 2) Body SWRs: reward red, other blue
% 3) C sequence sessions only: reward red, intermediate dark yellow, other grey
% 4) Body SWR event centroids colored by movement state
%
% FIGURE 4 IS NOW FIXED TO MATCH THE RATE CODE:
%   State 1 = Rest + Fix
%   State 2 = Rest + Saccade
%   State 3 = Body Moving (ANY moving-body overlap)
%
% IMPORTANT:
% - Figures 1 and 2 still use foraging epochs
% - Figure 3 still uses C-sequence epochs
% - Figure 4 now uses the FULL unsplit session list and skips session 35,
%   matching the corrected rate code logic

%% Load static files
facecenterspath = swr_path('maze','wallfaceceters.mat');
quadrantspath   = swr_path('maze','3Dpartionswithfloor.mat');
epochInfoPath   = swr_path('recording_notes.xlsx');

load(facecenterspath);   % face_centers
load(quadrantspath);     % all_quads

outputDir_maps = fullfile(pwd, 'map_exports_transparent');
if ~exist(outputDir_maps, 'dir')
    mkdir(outputDir_maps);
end

%% =========================================================
% FIGURES 1 AND 2: FORAGING-EPOCH SWR EVENTS
% =========================================================
analysisUnits_foraging = build_analysis_units_with_epoch_split( ...
    swrFiles, swrPath, trackingPaths, trackingFiles, epochInfoPath, 'foraging');

all_swe_heatm_body = [];
all_swe_heatm_view = [];
all_SWR_labels_body = [];
all_SWR_labels_view = [];

centers_body_last = [];
centers_view_last = [];

for session = 1:length(analysisUnits_foraging)
    currentUnit = analysisUnits_foraging(session);

    load(currentUnit.swrFullPath, 'SWR_results');
    load(currentUnit.trackingFullPath, 'TrackingData');

    epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, TrackingData.neural_time);
    epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd, TrackingData.neural_time);
    epochMask  = TrackingData.neural_time >= epochStart & TrackingData.neural_time <= epochEnd;

    SWR_results = filter_swr_results_to_epoch_epochsplit(SWR_results, epochStart, epochEnd);
    if isempty(SWR_results) || isempty(SWR_results(1).time)
        continue;
    end

    % Positions
    heatm_view_full = Head_Orientation_No_floors(TrackingData);
    heatm_body_full = [TrackingData.XPosition, TrackingData.YPosition, TrackingData.ZPosition];

    heatm_view = heatm_view_full(epochMask, :);
    heatm_body = heatm_body_full(epochMask, :);

    if isempty(heatm_body) || isempty(heatm_view)
        continue;
    end

    time = SWR_results(1).time / 1000;
    fs   = SWR_results(1).Samplingrate;

    % Distances
    distances_view = zeros(size(face_centers, 1), size(heatm_view, 1));
    distances_body = zeros(size(face_centers, 1), size(heatm_body, 1));
    for i = 1:size(face_centers, 1)
        for j = 1:size(heatm_view, 1)
            delta = face_centers(i, :) - heatm_view(j, :);
            distances_view(i, j) = sqrt(sum(delta.^2));
        end
        for j = 1:size(heatm_body, 1)
            delta = face_centers(i, :) - heatm_body(j, :);
            distances_body(i, j) = sqrt(sum(delta.^2));
        end
    end

    [ang_vel_full] = HeadSpeed(TrackingData, 1/fs, []);
    [h_vel_full, v_vel_full, r_vel_full] = HeadVelocity(TrackingData, 1/fs, []);
    TrackingTime = TrackingData.neural_time(epochMask);

    ang_vel = ang_vel_full(epochMask, :);
    h_vel   = h_vel_full(epochMask, :);
    v_vel   = v_vel_full(epochMask, :);
    r_vel   = r_vel_full(epochMask, :);

    [labels_body, centers_body] = assign_quadrant_labels(heatm_body, all_quads);
    [labels_view, centers_view] = assign_quadrant_labels(heatm_view, all_quads);
    centers_body_last = centers_body;
    centers_view_last = centers_view;

    [~, matching_indices] = find_SWR_indices(SWR_results, TrackingTime, time);

    if ~isempty(matching_indices)
        [SWR_heatm_body, ~, ~, ~, ~, ~] = extract_behavioral_params(heatm_body, distances_body, h_vel, v_vel, r_vel, ang_vel, matching_indices);
        [SWR_heatm_view, ~, ~, ~, ~, ~] = extract_behavioral_params(heatm_view, distances_view, h_vel, v_vel, r_vel, ang_vel, matching_indices);

        for x = 1:size(matching_indices,1)
            idx1 = matching_indices(x,1);
            idx2 = matching_indices(x,2);

            bodyPts = SWR_heatm_body{x};
            viewPts = SWR_heatm_view{x};

            if ~isempty(bodyPts)
                bodyLabs = labels_body(idx1:idx2);
                all_swe_heatm_body = [all_swe_heatm_body; bodyPts];
                all_SWR_labels_body = [all_SWR_labels_body; bodyLabs];
            end

            if ~isempty(viewPts)
                viewLabs = labels_view(idx1:idx2);
                all_swe_heatm_view = [all_swe_heatm_view; viewPts];
                all_SWR_labels_view = [all_SWR_labels_view; viewLabs];
            end
        end
    end
end

%% =========================================================
% FIGURE 4: FULL-SESSION SWR EVENT CENTROIDS
% MATCHED TO THE CORRECTED RATE CODE
% =========================================================
sessionsToSkip = 35;
keepIdx = true(numel(swrFiles),1);
keepIdx(sessionsToSkip) = false;

colors_SWR = [0.1 0.5 0.8;   % Blue   - State 1 (Rest + Fix)
              0.8 0.2 0.2;   % Red    - State 2 (Rest + Saccade)
              0.8 0.5 0.1];  % Orange - State 3 (Body Moving)

all_SWR_state_centroids_body = cell(3,1);
all_SWR_state_ids_all_events = [];
all_SWR_body_centroids_all_events = [];

centers_body_fig4 = [];

for sessionIdx = 1:numel(swrFiles)
    if ~keepIdx(sessionIdx)
        fprintf('Skipping Figure 4 outlier session %d: %s\n', sessionIdx, swrFiles{sessionIdx});
        continue;
    end

    fprintf('Figure 4 processing full session %d/%d: %s\n', sessionIdx, numel(swrFiles), swrFiles{sessionIdx});

    swrFilePath = fullfile(swrPath, swrFiles{sessionIdx});
    trackingFilePath = fullfile(trackingPaths{sessionIdx}, trackingFiles{sessionIdx});

    load(swrFilePath, 'SWR_results');
    load(trackingFilePath, 'TrackingData');

    if isempty(SWR_results)
        continue;
    end
    if ~isfield(TrackingData, 'neural_time') || isempty(TrackingData.neural_time)
        continue;
    end

    heatm_body = [TrackingData.XPosition, TrackingData.YPosition, TrackingData.ZPosition];
    TrackingTime = TrackingData.neural_time(:);

    if isempty(heatm_body) || isempty(TrackingTime)
        continue;
    end

    [~, centers_body_tmp] = assign_quadrant_labels(heatm_body, all_quads);
    centers_body_fig4 = centers_body_tmp;

    [~, ~, start_end_mov,  ~, start_end_rest, ~, ~, ~] = movrestepoch(TrackingData);
    [~, start_end_sac, ~, start_end_fix,  ~, ~, ~]     = fixsacepoch(TrackingData);

    [start_end_mov,  ~] = epochsToTime(start_end_mov,  TrackingData.neural_time);
    [start_end_rest, ~] = epochsToTime(start_end_rest, TrackingData.neural_time);
    [start_end_fix,  ~] = epochsToTime(start_end_fix,  TrackingData.neural_time);
    [start_end_sac,  ~] = epochsToTime(start_end_sac,  TrackingData.neural_time);

    % Clip to tracking bounds
    start_end_mov  = clip_intervals_to_epoch_epochsplit(start_end_mov,  TrackingTime(1), TrackingTime(end));
    start_end_rest = clip_intervals_to_epoch_epochsplit(start_end_rest, TrackingTime(1), TrackingTime(end));
    start_end_fix  = clip_intervals_to_epoch_epochsplit(start_end_fix,  TrackingTime(1), TrackingTime(end));
    start_end_sac  = clip_intervals_to_epoch_epochsplit(start_end_sac,  TrackingTime(1), TrackingTime(end));

    for ch = 1:length(SWR_results)
        if isempty(SWR_results(ch)) || ~isfield(SWR_results(ch), 'Indices') || isempty(SWR_results(ch).Indices)
            continue;
        end
        if ~isfield(SWR_results(ch), 'time') || isempty(SWR_results(ch).time)
            continue;
        end

        % Same event timing logic as corrected rate code
        tSec_ch = double(SWR_results(ch).time(:)) / 1000;
        idxMat  = double(SWR_results(ch).Indices);

        idxMat(:,1) = max(idxMat(:,1), 1);
        idxMat(:,2) = min(idxMat(:,2), numel(tSec_ch));

        swrTimes = [tSec_ch(idxMat(:,1)), tSec_ch(idxMat(:,2))];

        % Keep only events within tracking bounds, same as rate code
        validSWRMask = (swrTimes(:,1) >= TrackingTime(1)) & (swrTimes(:,2) <= TrackingTime(end));
        swrTimes = swrTimes(validSWRMask, :);

        for swrIdx = 1:size(swrTimes, 1)
            swrStart = swrTimes(swrIdx, 1);
            swrEnd   = swrTimes(swrIdx, 2);

            % More inclusive mapping so events that passed the rate-code bounds
            % are not dropped here just because they sit on a boundary
            [idx1, idx2] = event_time_to_tracking_indices_clamped_epochsplit(swrStart, swrEnd, TrackingTime);
            if isempty(idx1) || isempty(idx2)
                continue;
            end

            bodyPts_event = heatm_body(idx1:idx2, :);
            if isempty(bodyPts_event)
                continue;
            end

            swrState = classify_swr_state_true_bodymoving_epochsplit( ...
                swrStart, swrEnd, start_end_rest, start_end_sac, start_end_mov, start_end_fix);

            bodyCentroid = mean(bodyPts_event, 1, 'omitnan');
            if any(isnan(bodyCentroid))
                continue;
            end

            all_SWR_state_centroids_body{swrState} = ...
                [all_SWR_state_centroids_body{swrState}; bodyCentroid];
            all_SWR_state_ids_all_events = ...
                [all_SWR_state_ids_all_events; swrState];
            all_SWR_body_centroids_all_events = ...
                [all_SWR_body_centroids_all_events; bodyCentroid];
        end
    end
end

%% =========================================================
% C-SEQUENCE ONLY SWR EVENTS FOR FIGURE 3
% =========================================================
sequenceUnits = build_analysis_units_with_epoch_split( ...
    swrFiles, swrPath, trackingPaths, trackingFiles, epochInfoPath, 'sequence');

sequenceUnits = sequenceUnits(strcmp({sequenceUnits.subject}, 'C'));

sequenceRewardFaceMap = get_sequence_reward_face_map_fig3_epochsplit();
[seqRewardPts_body_C, seqIntermediatePts_body_C, seqOtherPts_body_C, centers_seq_C] = ...
    collect_sequence_c_swr_points_epochsplit(sequenceUnits, face_centers, all_quads, sequenceRewardFaceMap);

%% =========================================================
% FIGURE 1: VIEW SWRs, REWARD RED / OTHER BLUE
% =========================================================
reward_faces_foraging = [5, 6, 9, 10, 13, 14, 21, 22, 25, 26, 29, 30];
other_faces_foraging = setdiff(1:72, reward_faces_foraging);

plot_swr_reward_other_map_epochsplit( ...
    all_swe_heatm_view, all_SWR_labels_view, ...
    reward_faces_foraging, other_faces_foraging, ...
    centers_view_last, ...
    'Figure 1. View SWRs: Reward Sites (Red) vs Other Regions (Blue)', ...
    outputDir_maps, 'figure1_view_reward_vs_other.png');

%% =========================================================
% FIGURE 2: BODY SWRs, REWARD RED / OTHER BLUE
% =========================================================
plot_swr_reward_other_map_epochsplit( ...
    all_swe_heatm_body, all_SWR_labels_body, ...
    reward_faces_foraging, other_faces_foraging, ...
    centers_body_last, ...
    'Figure 2. Body SWRs: Reward Sites (Red) vs Other Regions (Blue)', ...
    outputDir_maps, 'figure2_body_reward_vs_other.png');

%% =========================================================
% FIGURE 3: 6 C SEQUENCE SESSIONS, REWARD / INTERMEDIATE / OTHER
% =========================================================
plot_sequence_c_reward_intermediate_other_epochsplit( ...
    seqRewardPts_body_C, seqIntermediatePts_body_C, seqOtherPts_body_C, centers_seq_C, ...
    'Figure 3. C Sequence Sessions: Reward (Red), Intermediate (Dark Yellow), Other (Grey)', ...
    outputDir_maps, 'figure3_c_sequence_reward_intermediate_other.png');

%% =========================================================
% FIGURE 4: BODY SWR EVENT CENTROIDS COLORED BY MOVEMENT STATE
% =========================================================
fprintf('Figure 4 total classified SWR body events: %d\n', numel(all_SWR_state_ids_all_events));
for s = 1:3
    fprintf('  State %d events: %d\n', s, sum(all_SWR_state_ids_all_events == s));
end
fprintf('Total centroids stored for Figure 4: %d\n', ...
    sum(cellfun(@(x) size(x,1), all_SWR_state_centroids_body)));

plot_swr_states_filled_body_epochsplit( ...
    all_SWR_state_centroids_body, centers_body_fig4, colors_SWR, ...
    'Figure 4. Body SWR Events Colored by Movement State', ...
    outputDir_maps, 'figure4_body_swr_movement_states.png');

%% =========================================================
% Helper functions
% =========================================================
function plot_swr_reward_other_map_epochsplit(all_heatm, all_labels, reward_faces, other_faces, centers, plotTitleText, outputDir_maps, outputFileName)
    fig = figure('Units','normalized','OuterPosition',[0 0 1 1], 'Color','none');
    gym();
    ax = gca;
    set(ax, 'Color', 'none');
    hold on;

    reward_mask = ismember(all_labels, reward_faces);
    other_mask  = ismember(all_labels, other_faces);

    if any(reward_mask)
        plot3(all_heatm(reward_mask,1), all_heatm(reward_mask,2), all_heatm(reward_mask,3), ...
            '.', 'Color', [1 0 0], 'MarkerSize', 8);
    end
    if any(other_mask)
        plot3(all_heatm(other_mask,1), all_heatm(other_mask,2), all_heatm(other_mask,3), ...
            '.', 'Color', [0 0 1], 'MarkerSize', 8);
    end

    title(plotTitleText);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    hold off;
    drawnow;
    exportgraphics(fig, fullfile(outputDir_maps, outputFileName), 'BackgroundColor', 'none', 'Resolution', 300);
end

function plot_swr_states_filled_body_epochsplit(stateCentroids, centers, stateColors, plotTitleText, outputDir_maps, outputFileName)
    fig = figure('Units','normalized','OuterPosition',[0 0 1 1], 'Color','none');
    gym();
    ax = gca;
    set(ax, 'Color', 'none');
    hold on;

    for stateIdx = 1:numel(stateCentroids)
        pts = stateCentroids{stateIdx};
        if ~isempty(pts)
            plot3(pts(:,1), pts(:,2), pts(:,3), 'o', ...
                'MarkerFaceColor', stateColors(stateIdx,:), ...
                'MarkerEdgeColor', stateColors(stateIdx,:), ...
                'MarkerSize', 4, 'LineStyle', 'none');
        end
    end

    title(plotTitleText);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    hold off;
    drawnow;
    exportgraphics(fig, fullfile(outputDir_maps, outputFileName), 'BackgroundColor', 'none', 'Resolution', 300);
end

function sequenceRewardFaceMap = get_sequence_reward_face_map_fig3_epochsplit()
    sequenceRewardFaceMap = containers.Map('KeyType','char','ValueType','any');
    sequenceRewardFaceMap('20190429') = [6,10];
    sequenceRewardFaceMap('20190521') = [5,6];
    sequenceRewardFaceMap('20190527') = [9,5];
    sequenceRewardFaceMap('20190530') = [5,10];
    sequenceRewardFaceMap('20190603') = [5,9];
    sequenceRewardFaceMap('20190604') = [9,10];

    sequenceRewardFaceMap('201904') = [6,10];
    sequenceRewardFaceMap('201905') = [5,6];
    sequenceRewardFaceMap('201906') = [5,9];
end

function isTarget = is_target_c_sequence_session_epochsplit(currentUnit, sequenceRewardFaceMap)
    isTarget = false;
    candidateStrings = {currentUnit.swrFile, currentUnit.trackingFile, currentUnit.trackingPath, currentUnit.sessionID};

    for ii = 1:numel(candidateStrings)
        s = char(string(candidateStrings{ii}));
        tok8 = regexp(s, '(\d{8})', 'tokens');
        if ~isempty(tok8)
            for jj = 1:numel(tok8)
                if isKey(sequenceRewardFaceMap, tok8{jj}{1})
                    isTarget = true;
                    return;
                end
            end
        end
    end
end

function reward_faces = lookup_sequence_reward_faces_fig3_epochsplit(currentUnit, sequenceRewardFaceMap)
    reward_faces = [5, 6, 9, 10];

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

function [rewardPts, intermediatePts, otherPts, centers_body_seq] = ...
    collect_sequence_c_swr_points_epochsplit(sequenceUnits, face_centers, all_quads, sequenceRewardFaceMap)

    rewardPts = [];
    intermediatePts = [];
    otherPts = [];
    centers_body_seq = [];

    intermediate_faces = [37,39,41,53,55,57];

    for session = 1:length(sequenceUnits)
        currentUnit = sequenceUnits(session);

        if ~is_target_c_sequence_session_epochsplit(currentUnit, sequenceRewardFaceMap)
            continue;
        end

        load(currentUnit.swrFullPath, 'SWR_results');
        load(currentUnit.trackingFullPath, 'TrackingData');

        epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, TrackingData.neural_time);
        epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd, TrackingData.neural_time);
        epochMask  = TrackingData.neural_time >= epochStart & TrackingData.neural_time <= epochEnd;

        SWR_results = filter_swr_results_to_epoch_epochsplit(SWR_results, epochStart, epochEnd);
        if isempty(SWR_results) || isempty(SWR_results(1).time)
            continue;
        end

        heatm_body_full = [TrackingData.XPosition, TrackingData.YPosition, TrackingData.ZPosition];
        heatm_body = heatm_body_full(epochMask, :);

        time = SWR_results(1).time / 1000;
        fs   = SWR_results(1).Samplingrate;

        distances_body = zeros(size(face_centers, 1), size(heatm_body, 1));
        for i = 1:size(face_centers, 1)
            for j = 1:size(heatm_body, 1)
                delta = face_centers(i, :) - heatm_body(j, :);
                distances_body(i, j) = sqrt(sum(delta.^2));
            end
        end

        [ang_vel_full] = HeadSpeed(TrackingData, 1/fs, []);
        [h_vel_full, v_vel_full, r_vel_full] = HeadVelocity(TrackingData, 1/fs, []);
        TrackingTime = TrackingData.neural_time(epochMask);

        ang_vel = ang_vel_full(epochMask, :);
        h_vel   = h_vel_full(epochMask, :);
        v_vel   = v_vel_full(epochMask, :);
        r_vel   = r_vel_full(epochMask, :);

        [~, matching_indices] = find_SWR_indices(SWR_results, TrackingTime, time);
        if isempty(matching_indices)
            continue;
        end

        [SWR_heatm_body, ~, ~, ~, ~, ~] = extract_behavioral_params(heatm_body, distances_body, h_vel, v_vel, r_vel, ang_vel, matching_indices);
        [labels_body, centers_body_seq]  = assign_quadrant_labels(heatm_body, all_quads);

        reward_faces = lookup_sequence_reward_faces_fig3_epochsplit(currentUnit, sequenceRewardFaceMap);

        for x = 1:size(matching_indices,1)
            idx1 = matching_indices(x,1);
            idx2 = matching_indices(x,2);

            bodyPts = SWR_heatm_body{x};
            if isempty(bodyPts)
                continue;
            end

            bodyLabs = labels_body(idx1:idx2);

            reward_mask       = ismember(bodyLabs, reward_faces);
            intermediate_mask = ismember(bodyLabs, intermediate_faces);
            other_mask        = ~(reward_mask | intermediate_mask);

            if any(reward_mask)
                rewardPts = [rewardPts; bodyPts(reward_mask,:)]; %#ok<AGROW>
            end
            if any(intermediate_mask)
                intermediatePts = [intermediatePts; bodyPts(intermediate_mask,:)]; %#ok<AGROW>
            end
            if any(other_mask)
                otherPts = [otherPts; bodyPts(other_mask,:)]; %#ok<AGROW>
            end
        end
    end
end

function plot_sequence_c_reward_intermediate_other_epochsplit(rewardPts, intermediatePts, otherPts, centers, plotTitleText, outputDir_maps, outputFileName)
    fig = figure('Units','normalized','OuterPosition',[0 0 1 1], 'Color','none');
    gym();
    ax = gca;
    set(ax, 'Color', 'none');
    hold on;

    if ~isempty(rewardPts)
        plot3(rewardPts(:,1), rewardPts(:,2), rewardPts(:,3), '.', ...
            'Color', [1 0 0], 'MarkerSize', 8);
    end
    if ~isempty(intermediatePts)
        plot3(intermediatePts(:,1), intermediatePts(:,2), intermediatePts(:,3), '.', ...
            'Color', [0.7 0.5 0], 'MarkerSize', 8);
    end
    if ~isempty(otherPts)
        plot3(otherPts(:,1), otherPts(:,2), otherPts(:,3), '.', ...
            'Color', [0.5 0.5 0.5], 'MarkerSize', 8);
    end

    title(plotTitleText);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    hold off;
    drawnow;
    exportgraphics(fig, fullfile(outputDir_maps, outputFileName), 'BackgroundColor', 'none', 'Resolution', 300);
end

function [included_ripples, matching_indices] = find_SWR_indices(SWR_results, TrackingTime, time)
    included_ripples = [];
    matching_indices = [];
    for x = 1:numel(SWR_results)
        if ~isfield(SWR_results(x),'Indices') || isempty(SWR_results(x).Indices)
            continue;
        end
        indices = SWR_results(x).Indices;
        for event = 1:size(indices,1)
            ripple_start_seconds = time(indices(event,1));
            ripple_end_seconds   = time(indices(event,2));
            for j = 1:numel(TrackingTime)
                if j < numel(TrackingTime) && ripple_start_seconds >= TrackingTime(j) && ripple_start_seconds < TrackingTime(j+1)
                    for k = j:numel(TrackingTime)
                        if ripple_end_seconds <= TrackingTime(k)
                            included_ripples = [included_ripples; ripple_start_seconds, ripple_end_seconds]; %#ok<AGROW>
                            matching_indices = [matching_indices; j, k]; %#ok<AGROW>
                            break;
                        end
                    end
                    break;
                end
            end
        end
    end
end

function [SWR_heatm_cell, SWR_distances_cell, SWR_h_vel, SWR_v_vel, SWR_r_vel, SWR_ang_vel] = ...
    extract_behavioral_params(heatm, distances, h_vel, v_vel, r_vel, ang_vel, matching_indices)

    n = size(matching_indices, 1);
    SWR_heatm_cell       = cell(n,1);
    SWR_distances_cell   = cell(n,1);
    SWR_h_vel            = cell(n,1);
    SWR_v_vel            = cell(n,1);
    SWR_r_vel            = cell(n,1);
    SWR_ang_vel          = cell(n,1);

    for x = 1:n
        SWR_heatm_cell{x}     = heatm(matching_indices(x,1):matching_indices(x,2), :);
        SWR_distances_cell{x} = distances(:, matching_indices(x,1):matching_indices(x,2));
        SWR_h_vel{x}          = h_vel(matching_indices(x,1):matching_indices(x,2), :);
        SWR_v_vel{x}          = v_vel(matching_indices(x,1):matching_indices(x,2), :);
        SWR_r_vel{x}          = r_vel(matching_indices(x,1):matching_indices(x,2), :);
        SWR_ang_vel{x}        = ang_vel(matching_indices(x,1):matching_indices(x,2), :);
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

function swrState = classify_swr_state_true_bodymoving_epochsplit(swrStart, swrEnd, start_end_rest, start_end_sac, start_end_mov, start_end_fix)
% Matches the corrected rate code:
%   State 1 = Rest + Fix
%   State 2 = Rest + Saccade
%   State 3 = ANY Body Moving

    timeInRestFix    = 0;
    timeInRestSacc   = 0;
    timeInBodyMoving = 0;

    % ---- Rest + Fixation ----
    for i = 1:size(start_end_rest, 1)
        for j = 1:size(start_end_fix, 1)
            overlap    = max(0, min(start_end_rest(i,2), start_end_fix(j,2)) - max(start_end_rest(i,1), start_end_fix(j,1)));
            overlapSWR = max(0, min(swrEnd, start_end_rest(i,2)) - max(swrStart, start_end_rest(i,1)));
            if overlap > 0 && overlapSWR > 0
                timeInRestFix = timeInRestFix + min(overlap, overlapSWR);
            end
        end
    end

    % ---- Rest + Saccade ----
    for i = 1:size(start_end_rest, 1)
        for j = 1:size(start_end_sac, 1)
            overlap    = max(0, min(start_end_rest(i,2), start_end_sac(j,2)) - max(start_end_rest(i,1), start_end_sac(j,1)));
            overlapSWR = max(0, min(swrEnd, start_end_rest(i,2)) - max(swrStart, start_end_rest(i,1)));
            if overlap > 0 && overlapSWR > 0
                timeInRestSacc = timeInRestSacc + min(overlap, overlapSWR);
            end
        end
    end

    % ---- Any Body Moving ----
    for i = 1:size(start_end_mov, 1)
        overlapSWR = max(0, min(swrEnd, start_end_mov(i,2)) - max(swrStart, start_end_mov(i,1)));
        if overlapSWR > 0
            timeInBodyMoving = timeInBodyMoving + overlapSWR;
        end
    end

    [~, swrState] = max([timeInRestFix, timeInRestSacc, timeInBodyMoving]);
end

function [idx1, idx2] = event_time_to_tracking_indices_clamped_epochsplit(swrStart, swrEnd, TrackingTime)
% Inclusive/clamped version so events that already passed the
% rate-code bounds do not get dropped at the mapping step.

    idx1 = find(TrackingTime <= swrStart, 1, 'last');
    idx2 = find(TrackingTime >= swrEnd,   1, 'first');

    if isempty(idx1), idx1 = 1; end
    if isempty(idx2), idx2 = numel(TrackingTime); end

    idx1 = max(1, min(numel(TrackingTime), idx1));
    idx2 = max(1, min(numel(TrackingTime), idx2));

    if idx2 < idx1
        idx2 = idx1;
    end
end

function analysisUnits = build_analysis_units_with_epoch_split(swrFiles, swrPath, trackingPaths, trackingFiles, epochInfoPath, splitMode)
    if ischar(swrFiles), swrFiles = {swrFiles}; end
    analysisUnits = struct('swrFile', {}, 'swrFullPath', {}, 'trackingFile', {}, 'trackingFullPath', {}, ...
                           'trackingPath', {}, 'subject', {}, 'sessionID', {}, 'epochLabel', {}, ...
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

    for i = 1:numel(swrFiles)
        swrName  = swrFiles{i};
        trackName = trackingFiles{i};
        combo = [swrName ' ' trackName ' ' trackingPaths{i}];
        sessionID = extract_session_id_epochsplit(combo);
        subject   = infer_subject_epochsplit(combo);
        [forageStart, memoryStart] = lookup_epoch_starts_epochsplit(epochMeta, sessionID);
        isSplitCandidate = contains(lower(combo), 'l_seq2') || contains(lower(combo), 'seq2');

        switch lower(splitMode)
            case 'foraging'
                if isSplitCandidate
                    if isfinite(forageStart)
                        analysisUnits(end+1) = make_unit_epochsplit(swrName, swrPath, trackName, trackingPaths{i}, subject, sessionID, 'Foraging', forageStart, memoryStart, i); %#ok<AGROW>
                    end
                else
                    analysisUnits(end+1) = make_unit_epochsplit(swrName, swrPath, trackName, trackingPaths{i}, subject, sessionID, 'Foraging', -inf, inf, i); %#ok<AGROW>
                end

            case {'sequence','memory'}
                if isSplitCandidate
                    if isfinite(memoryStart)
                        analysisUnits(end+1) = make_unit_epochsplit(swrName, swrPath, trackName, trackingPaths{i}, subject, sessionID, 'Memory', memoryStart, inf, i); %#ok<AGROW>
                    end
                else
                    analysisUnits(end+1) = make_unit_epochsplit(swrName, swrPath, trackName, trackingPaths{i}, subject, sessionID, 'Memory', -inf, inf, i); %#ok<AGROW>
                end

            otherwise
                if isSplitCandidate
                    addedAny = false;
                    if isfinite(forageStart)
                        analysisUnits(end+1) = make_unit_epochsplit(swrName, swrPath, trackName, trackingPaths{i}, subject, sessionID, 'Foraging', forageStart, memoryStart, i); %#ok<AGROW>
                        addedAny = true;
                    end
                    if isfinite(memoryStart)
                        analysisUnits(end+1) = make_unit_epochsplit(swrName, swrPath, trackName, trackingPaths{i}, subject, sessionID, 'Memory', memoryStart, inf, i); %#ok<AGROW>
                        addedAny = true;
                    end
                    if ~addedAny
                        analysisUnits(end+1) = make_unit_epochsplit(swrName, swrPath, trackName, trackingPaths{i}, subject, sessionID, 'Full', -inf, inf, i); %#ok<AGROW>
                    end
                else
                    analysisUnits(end+1) = make_unit_epochsplit(swrName, swrPath, trackName, trackingPaths{i}, subject, sessionID, 'Full', -inf, inf, i); %#ok<AGROW>
                end
        end
    end
end

function unit = make_unit_epochsplit(swrName, swrPath, trackName, trackPath, subject, sessionID, epochLabel, epochStart, epochEnd, originalIndex)
    unit.swrFile = swrName;
    unit.swrFullPath = fullfile(swrPath, swrName);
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

function intervals = clip_intervals_to_epoch_epochsplit(intervals, epochStart, epochEnd)
    if isempty(intervals)
        return;
    end
    intervals(:,1) = max(intervals(:,1), epochStart);
    intervals(:,2) = min(intervals(:,2), epochEnd);
    keep = intervals(:,2) > intervals(:,1);
    intervals = intervals(keep,:);
end

function SWR_results_out = filter_swr_results_to_epoch_epochsplit(SWR_results_in, epochStart, epochEnd)
    SWR_results_out = SWR_results_in;
    for ch = 1:numel(SWR_results_out)
        if isempty(SWR_results_out(ch)) || ~isfield(SWR_results_out(ch), 'Indices') || isempty(SWR_results_out(ch).Indices)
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