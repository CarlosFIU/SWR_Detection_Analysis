%% Load static files (face centers and quadrants)
facecenterspath = swr_path('maze','wallfaceceters.mat');
quadrantspath = swr_path('maze','3Dpartionswithfloor.mat');
load(facecenterspath);
load(quadrantspath);

%% Epoch split + subject evaluation setup
epochInfoPath = swr_path('recording_notes.xlsx');

% Quick user selection:
%   'foraging' = only foraging
%   'memory'   = only memory / sequence
%   'both'     = include both epochs
analysisMode = 'both';   % <-- change here only

% Map user-friendly option to helper input
switch lower(strtrim(analysisMode))
    case 'foraging'
        splitMode = 'foraging';
    case {'memory','sequence'}
        splitMode = 'memory';
    case {'both','all'}
        splitMode = 'all';
    otherwise
        error('analysisMode must be ''foraging'', ''memory'', or ''both''.');
end

fprintf('Analysis mode selected: %s\n', analysisMode);
analysisUnits = build_analysis_units_with_epoch_split( ...
    swrFiles, swrPath, trackingPaths, trackingFiles, epochInfoPath, splitMode);

% Initialize accumulators for body, view, both, and independent counts
all_rippleCounts_body = zeros(1, 72);
all_durationInSeconds_body = zeros(1, 72);
all_SWR_duration_body = zeros(1, 72);

all_rippleCounts_view = zeros(1, 72);
all_durationInSeconds_view = zeros(1, 72);
all_SWR_duration_view = zeros(1, 72);

all_rippleCounts_both = zeros(1, 72);
all_durationInSeconds_both = zeros(1, 72);
all_SWR_duration_both = zeros(1, 72);

all_rippleCounts_viewOnly = zeros(1, 72);
all_durationInSeconds_viewOnly = zeros(1, 72);
all_SWR_duration_viewOnly = zeros(1, 72);

all_rippleCounts_bodyOnly = zeros(1, 72);
all_durationInSeconds_bodyOnly = zeros(1, 72);
all_SWR_duration_bodyOnly = zeros(1, 72);

all_rippleCounts_viewIndependent = zeros(1, 72);
all_durationInSeconds_viewIndependent = zeros(1, 72);
all_SWR_duration_viewIndependent = zeros(1, 72);

all_rippleCounts_bodyIndependent = zeros(1, 72);
all_durationInSeconds_bodyIndependent = zeros(1, 72);
all_SWR_duration_bodyIndependent = zeros(1, 72);

% Initialize accumulators for behavioral data
all_swe_heatm_body = [];
all_swe_heatm_view = [];
all_distances_body = [];
all_distances_view = [];
all_h_vel = [];
all_v_vel = [];
all_r_vel = [];
all_ang_vel = [];
all_labels_body = [];
all_labels_view = [];
all_centers_body = [];
all_centers_view = [];
all_heatm_body = [];
all_heatm_view = [];
all_SWR_labels_body = [];
all_SWR_labels_view = [];

% Matrices to store session-wise ripple counts and durations
session_rippleCounts_body = [];
session_durationInSeconds_body = [];
session_SWR_duration_body = [];

session_rippleCounts_view = [];
session_durationInSeconds_view = [];
session_SWR_duration_view = [];

session_rippleCounts_both = [];
session_durationInSeconds_both = [];
session_SWR_duration_both = [];

session_rippleCounts_viewOnly = [];
session_durationInSeconds_viewOnly = [];
session_SWR_duration_viewOnly = [];

session_rippleCounts_bodyOnly = [];
session_durationInSeconds_bodyOnly = [];
session_SWR_duration_bodyOnly = [];

% Structured SWR labels for tracking
all_SWR_quadlabels_body = {};
all_SWR_quadlabels_view = {};

% SWR movement-state tracking (1-4) for 3D maze plot
% State 1 = Stationary Body / Stationary Head
% State 2 = Stationary Body / Moving Head
% State 3 = Moving Body / Stationary Head
% State 4 = Moving Body / Moving Head
stateColors_epochsplit = [0.1 0.5 0.8;   % State 1
                          0.8 0.2 0.2;   % State 2
                          0.8 0.5 0.1;   % State 3
                          0.2 0.7 0.3];  % State 4
all_SWR_state_ids = [];
all_SWR_state_points_body = cell(4,1);
all_SWR_state_points_view = cell(4,1);
all_SWR_state_centroids_body = cell(4,1);
all_SWR_state_centroids_view = cell(4,1);

% Loop through each analysis unit
for session = 1:length(analysisUnits)
    currentUnit = analysisUnits(session);
    SWRresultpath = currentUnit.swrFullPath;
    trackingdatapath = currentUnit.trackingFullPath;
    load(SWRresultpath);
    load(trackingdatapath);

    epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, TrackingData.neural_time);
    epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd, TrackingData.neural_time);
    epochMask = TrackingData.neural_time >= epochStart & TrackingData.neural_time <= epochEnd;

    SWR_results = filter_swr_results_to_epoch_epochsplit(SWR_results, epochStart, epochEnd);

    % Extract head orientation (view position)
    heatm_view_full = Head_Orientation_No_floors(TrackingData);
    % Extract body position
    XPosition = TrackingData.XPosition;
    YPosition = TrackingData.YPosition;
    ZPosition = TrackingData.ZPosition;
    heatm_body_full = [XPosition, YPosition, ZPosition];

    heatm_view = heatm_view_full(epochMask, :);
    heatm_body = heatm_body_full(epochMask, :);

    time = SWR_results(1).time / 1000;
    fs = SWR_results(1).Samplingrate;

    % Compute distances for view and body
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
    h_vel = h_vel_full(epochMask, :);
    v_vel = v_vel_full(epochMask, :);
    r_vel = r_vel_full(epochMask, :);

    % Movement-state epochs within this epoch-restricted segment
    [mov, rest, start_end_mov, ~, start_end_rest, ~, ~, ~] = movrestepoch(TrackingData);
    [fix, start_end_sac, ~, start_end_fix, ~, ~, ~] = fixsacepoch(TrackingData);

    % Force all epoch arrays to be Nx2, even when empty
    start_end_mov  = force_Nx2_empty_ok(start_end_mov);
    start_end_rest = force_Nx2_empty_ok(start_end_rest);
    start_end_fix  = force_Nx2_empty_ok(start_end_fix);
    start_end_sac  = force_Nx2_empty_ok(start_end_sac);
    
    % Validate indices only if non-empty
    if ~isempty(start_end_mov)
        valid_mov = (start_end_mov(:,1) > 0) & ...
                    (start_end_mov(:,2) <= length(TrackingData.neural_time)) & ...
                    (start_end_mov(:,2) >= start_end_mov(:,1));
        start_end_mov = start_end_mov(valid_mov, :);
    else
        start_end_mov = zeros(0,2);
    end
    
    if ~isempty(start_end_rest)
        valid_rest = (start_end_rest(:,1) > 0) & ...
                     (start_end_rest(:,2) <= length(TrackingData.neural_time)) & ...
                     (start_end_rest(:,2) >= start_end_rest(:,1));
        start_end_rest = start_end_rest(valid_rest, :);
    else
        start_end_rest = zeros(0,2);
    end
    
    if ~isempty(start_end_fix)
        valid_fix = (start_end_fix(:,1) > 0) & ...
                    (start_end_fix(:,2) <= length(TrackingData.neural_time)) & ...
                    (start_end_fix(:,2) >= start_end_fix(:,1));
        start_end_fix = start_end_fix(valid_fix, :);
    else
        start_end_fix = zeros(0,2);
    end
    
    if ~isempty(start_end_sac)
        valid_sacc = (start_end_sac(:,1) > 0) & ...
                     (start_end_sac(:,2) <= length(TrackingData.neural_time)) & ...
                     (start_end_sac(:,2) >= start_end_sac(:,1));
        start_end_sac = start_end_sac(valid_sacc, :);
    else
        start_end_sac = zeros(0,2);
    end
    
    % Convert sample indices to neural_time only if non-empty
    if ~isempty(start_end_mov)
        start_end_mov = [TrackingData.neural_time(start_end_mov(:,1)), ...
                         TrackingData.neural_time(start_end_mov(:,2))];
    end
    
    if ~isempty(start_end_rest)
        start_end_rest = [TrackingData.neural_time(start_end_rest(:,1)), ...
                          TrackingData.neural_time(start_end_rest(:,2))];
    end
    
    if ~isempty(start_end_fix)
        start_end_fix = [TrackingData.neural_time(start_end_fix(:,1)), ...
                         TrackingData.neural_time(start_end_fix(:,2))];
    end
    
    if ~isempty(start_end_sac)
        start_end_sac = [TrackingData.neural_time(start_end_sac(:,1)), ...
                         TrackingData.neural_time(start_end_sac(:,2))];
    end
    % Find matching indices for SWR events
    [included_ripples, matching_indices] = find_SWR_indices(SWR_results, TrackingTime, time);

    % Extract behavioral parameters for body and view
    [SWR_heatm_body, SWR_distances_body, SWR_h_vel, SWR_v_vel, SWR_r_vel, SWR_ang_vel] = extract_behavioral_params(heatm_body, distances_body, h_vel, v_vel, r_vel, ang_vel, matching_indices);
    [SWR_heatm_view, SWR_distances_view, ~, ~, ~, ~] = extract_behavioral_params(heatm_view, distances_view, h_vel, v_vel, r_vel, ang_vel, matching_indices);

    % Append session data for body
    all_heatm_body = [all_heatm_body; heatm_body];
    if ~isempty(SWR_heatm_body), all_swe_heatm_body = [all_swe_heatm_body; vertcat(SWR_heatm_body{:})]; end
    if ~isempty(SWR_h_vel), all_h_vel = [all_h_vel; vertcat(SWR_h_vel{:})]; end
    if ~isempty(SWR_v_vel), all_v_vel = [all_v_vel; vertcat(SWR_v_vel{:})]; end
    if ~isempty(SWR_r_vel), all_r_vel = [all_r_vel; vertcat(SWR_r_vel{:})]; end
    if ~isempty(SWR_ang_vel), all_ang_vel = [all_ang_vel; vertcat(SWR_ang_vel{:})]; end

    % Append session data for view
    all_heatm_view = [all_heatm_view; heatm_view];
    if ~isempty(SWR_heatm_view), all_swe_heatm_view = [all_swe_heatm_view; vertcat(SWR_heatm_view{:})]; end

    % Assign labels for body and view
    [labels_body, centers_body] = assign_quadrant_labels(heatm_body, all_quads);
    [labels_view, centers_view] = assign_quadrant_labels(heatm_view, all_quads);
    all_labels_body = [all_labels_body; labels_body];
    all_labels_view = [all_labels_view; labels_view];
    all_centers_body = [all_centers_body; centers_body];
    all_centers_view = [all_centers_view; centers_view];

    SWR_quadlabel_body = cell(size(matching_indices, 1), 1);
    SWR_quadlabel_view = cell(size(matching_indices, 1), 1);
    for x = 1:size(matching_indices, 1)
        SWR_quadlabel_body{x} = labels_body(matching_indices(x, 1):matching_indices(x, 2));
        SWR_quadlabel_view{x} = labels_view(matching_indices(x, 1):matching_indices(x, 2));
        all_SWR_quadlabels_body = [all_SWR_quadlabels_body; SWR_quadlabel_body{x}];
        all_SWR_quadlabels_view = [all_SWR_quadlabels_view; SWR_quadlabel_view{x}];
    end
    for i = 1:numel(SWR_quadlabel_body)
        all_SWR_labels_body = [all_SWR_labels_body; SWR_quadlabel_body{i}];
        all_SWR_labels_view = [all_SWR_labels_view; SWR_quadlabel_view{i}];
    end

    % Build per-sample state vector and assign one state per SWR event
    sampleState = build_sample_state_vector_epochsplit(TrackingTime, ...
        start_end_rest, start_end_sac, start_end_mov, start_end_fix);

    swrStatesThisSession = nan(size(matching_indices,1),1);
    for x = 1:size(matching_indices,1)
        idx1 = matching_indices(x,1);
        idx2 = matching_indices(x,2);

        swrState = classify_swr_state_from_samples_epochsplit(sampleState, idx1, idx2);
        swrStatesThisSession(x) = swrState;

        if ~isnan(swrState) && swrState >= 1 && swrState <= 4
            bodyPts = SWR_heatm_body{x};
            viewPts = SWR_heatm_view{x};

            if ~isempty(bodyPts)
                all_SWR_state_centroids_body{swrState} = [all_SWR_state_centroids_body{swrState}; ...
                    mean(bodyPts, 1, 'omitnan')];
            end

            if ~isempty(viewPts)
                all_SWR_state_centroids_view{swrState} = [all_SWR_state_centroids_view{swrState}; ...
                    mean(viewPts, 1, 'omitnan')];
            end

            all_SWR_state_ids = [all_SWR_state_ids; swrState];
        end
    end

    [tmp_rippleCounts_both, tmp_durationInSeconds_both, tmp_SWR_duration_both, ...
     tmp_rippleCounts_viewOnly, tmp_durationInSeconds_viewOnly, tmp_SWR_duration_viewOnly, ...
     tmp_rippleCounts_bodyOnly, tmp_durationInSeconds_bodyOnly, tmp_SWR_duration_bodyOnly, ...
     tmp_rippleCounts_viewIndependent, tmp_durationInSeconds_viewIndependent, tmp_SWR_duration_viewIndependent, ...
     tmp_rippleCounts_bodyIndependent, tmp_durationInSeconds_bodyIndependent, tmp_SWR_duration_bodyIndependent] = ...
     compute_ripple_metrics(SWR_quadlabel_body, SWR_quadlabel_view, labels_body, labels_view, TrackingTime);

    % Append session-wise ripple counts and durations
    session_rippleCounts_body = [session_rippleCounts_body; tmp_rippleCounts_bodyIndependent];
    session_durationInSeconds_body = [session_durationInSeconds_body; tmp_durationInSeconds_bodyIndependent];
    session_SWR_duration_body = [session_SWR_duration_body; tmp_SWR_duration_bodyIndependent];

    session_rippleCounts_view = [session_rippleCounts_view; tmp_rippleCounts_viewIndependent];
    session_durationInSeconds_view = [session_durationInSeconds_view; tmp_durationInSeconds_viewIndependent];
    session_SWR_duration_view = [session_SWR_duration_view; tmp_SWR_duration_viewIndependent];

    session_rippleCounts_both = [session_rippleCounts_both; tmp_rippleCounts_both];
    session_durationInSeconds_both = [session_durationInSeconds_both; tmp_durationInSeconds_both];
    session_SWR_duration_both = [session_SWR_duration_both; tmp_SWR_duration_both];

    session_rippleCounts_viewOnly = [session_rippleCounts_viewOnly; tmp_rippleCounts_viewOnly];
    session_durationInSeconds_viewOnly = [session_durationInSeconds_viewOnly; tmp_durationInSeconds_viewOnly];
    session_SWR_duration_viewOnly = [session_SWR_duration_viewOnly; tmp_SWR_duration_viewOnly];

    session_rippleCounts_bodyOnly = [session_rippleCounts_bodyOnly; tmp_rippleCounts_bodyOnly];
    session_durationInSeconds_bodyOnly = [session_durationInSeconds_bodyOnly; tmp_durationInSeconds_bodyOnly];
    session_SWR_duration_bodyOnly = [session_SWR_duration_bodyOnly; tmp_SWR_duration_bodyOnly];

    % Accumulate values across sessions
    all_rippleCounts_body = all_rippleCounts_body + tmp_rippleCounts_bodyIndependent;
    all_durationInSeconds_body = all_durationInSeconds_body + tmp_durationInSeconds_bodyIndependent;
    all_SWR_duration_body = all_SWR_duration_body + tmp_SWR_duration_bodyIndependent;

    all_rippleCounts_view = all_rippleCounts_view + tmp_rippleCounts_viewIndependent;
    all_durationInSeconds_view = all_durationInSeconds_view + tmp_durationInSeconds_viewIndependent;
    all_SWR_duration_view = all_SWR_duration_view + tmp_SWR_duration_viewIndependent;

    all_rippleCounts_both = all_rippleCounts_both + tmp_rippleCounts_both;
    all_durationInSeconds_both = all_durationInSeconds_both + tmp_durationInSeconds_both;
    all_SWR_duration_both = all_SWR_duration_both + tmp_SWR_duration_both;

    all_rippleCounts_viewOnly = all_rippleCounts_viewOnly + tmp_rippleCounts_viewOnly;
    all_durationInSeconds_viewOnly = all_durationInSeconds_viewOnly + tmp_durationInSeconds_viewOnly;
    all_SWR_duration_viewOnly = all_SWR_duration_viewOnly + tmp_SWR_duration_viewOnly;

    all_rippleCounts_bodyOnly = all_rippleCounts_bodyOnly + tmp_rippleCounts_bodyOnly;
    all_durationInSeconds_bodyOnly = all_durationInSeconds_bodyOnly + tmp_durationInSeconds_bodyOnly;
    all_SWR_duration_bodyOnly = all_SWR_duration_bodyOnly + tmp_SWR_duration_bodyOnly;
end

%% Counting ripple and durations for intersecting conditions
disp("Total Ripples:");
disp(sum(all_rippleCounts_body));
disp(sum(all_rippleCounts_view));

disp("Total Ripples Across Categories:");
disp(sum(all_rippleCounts_both) + sum(all_rippleCounts_bodyOnly));
disp(sum(all_rippleCounts_both) + sum(all_rippleCounts_viewOnly));

disp("Total durations ");
disp(sum(all_durationInSeconds_body));
disp(sum(all_durationInSeconds_view));

disp("Total durations Across Categories:");
disp(sum(all_durationInSeconds_both) + sum(all_durationInSeconds_bodyOnly));
disp(sum(all_durationInSeconds_both) + sum(all_durationInSeconds_viewOnly));

%% Plot grand figure of all sessions for body and view
plot_all_sessions(all_swe_heatm_body, centers_body);
plot_all_sessions(all_heatm_body, centers_body);
plot_all_sessions(all_swe_heatm_view, centers_view);
plot_all_sessions(all_heatm_view, centers_view);

selected_faces = [5, 6, 9, 10, 13, 14, 21, 22, 26, 25, 29, 30];
faces_to_exclude = [];
all_faces = 1:72;
valid_faces = setdiff(all_faces, faces_to_exclude);
selected_faces = intersect(selected_faces, valid_faces);
other_faces = setdiff(valid_faces, selected_faces);

plot_swr_heatmap_with_labels_foraging(all_heatm_body, all_labels_body, selected_faces, other_faces);
plot_swr_heatmap_with_labels_foraging(all_swe_heatm_body, all_SWR_labels_body, selected_faces, other_faces);

selected_faces = [5, 6, 9, 10, 13, 14, 21, 22, 26, 25, 29, 30];
selected_faces = intersect(selected_faces, valid_faces);
other_faces = setdiff(valid_faces, selected_faces);
plot_swr_heatmap_with_labels_foraging(all_heatm_view, all_labels_view, selected_faces, other_faces);
plot_swr_heatmap_with_labels_foraging(all_swe_heatm_view, all_SWR_labels_view, selected_faces, other_faces);

%% SWR movement-state summary + 3D maze plots
disp(' ');
disp('=== SWR movement-state counts ===');
for stateIdx = 1:4
    fprintf('State %d count: %d\n', stateIdx, sum(all_SWR_state_ids == stateIdx));
end

plot_swr_states_in_maze_epochsplit(all_SWR_state_centroids_body, centers_body, stateColors_epochsplit, ...
    'SWR Body Positions by Movement State');
plot_swr_states_in_maze_epochsplit(all_SWR_state_centroids_view, centers_view, stateColors_epochsplit, ...
    'SWR View Positions by Movement State');

%% Compare reward sites for Body and View independent
threshold_time = 1;
selected_faces_body = [5, 6, 9, 10, 13, 14, 21, 22, 25, 26, 29, 30];
faces_to_exclude = [];
all_faces = 1:72;
valid_faces = setdiff(all_faces, faces_to_exclude);
selected_faces_body = intersect(selected_faces_body, valid_faces);
other_faces_body = setdiff(valid_faces, selected_faces_body);

selected_faces_view = [5, 6, 9, 10, 13, 14, 21, 22, 25, 26, 29, 30];
selected_faces_view = intersect(selected_faces_view, valid_faces);
other_faces_view = setdiff(valid_faces, selected_faces_view);
valid_faces_view = find(all_durationInSeconds_view >= threshold_time);
selected_faces_view = intersect(selected_faces_view, valid_faces_view);
other_faces_view = intersect(other_faces_view, valid_faces_view);

selected_rates_view = all_rippleCounts_view(selected_faces_view) ./ all_durationInSeconds_view(selected_faces_view);
other_rates_view = all_rippleCounts_view(other_faces_view) ./ all_durationInSeconds_view(other_faces_view);

valid_faces = setdiff(all_faces, faces_to_exclude);
selected_faces_body = intersect(selected_faces_body, valid_faces);
other_faces_body = setdiff(valid_faces, selected_faces_body);

session_selected_rates_body = [];
session_other_rates_body = [];
session_selected_rates_view = [];
session_other_rates_view = [];

for i = 1:size(session_durationInSeconds_body, 1)
    valid_faces_body = find(session_durationInSeconds_body(i, :) >= threshold_time);
    valid_faces_view = find(session_durationInSeconds_view(i, :) >= threshold_time);

    session_selected_faces_body = intersect(selected_faces_body, valid_faces_body);
    session_other_faces_body = intersect(other_faces_body, valid_faces_body);

    session_selected_faces_view = intersect(selected_faces_view, valid_faces_view);
    session_other_faces_view = intersect(other_faces_view, valid_faces_view);

    session_selected_rates_body = [session_selected_rates_body, ...
        session_rippleCounts_body(i, session_selected_faces_body) ./ session_durationInSeconds_body(i, session_selected_faces_body)];

    session_other_rates_body = [session_other_rates_body, ...
        session_rippleCounts_body(i, session_other_faces_body) ./ session_durationInSeconds_body(i, session_other_faces_body)];

    session_selected_rates_view = [session_selected_rates_view, ...
        session_rippleCounts_view(i, session_selected_faces_view) ./ session_durationInSeconds_view(i, session_selected_faces_view)];

    session_other_rates_view = [session_other_rates_view, ...
        session_rippleCounts_view(i, session_other_faces_view) ./ session_durationInSeconds_view(i, session_other_faces_view)];
end
%% Plot independent reward rates
analyze_swr_rates_sessions(session_selected_rates_body, session_other_rates_body, 'SWR Rates: Body Position');
analyze_swr_rates_sessions(session_selected_rates_view, session_other_rates_view, 'SWR Rates: Head View');

%% Compare reward sites for intersecting conditions with 1s threshold
threshold_time = 1;
session_selected_rates_both = [];
session_other_rates_both = [];
session_selected_rates_viewOnly = [];
session_other_rates_viewOnly = [];
session_selected_rates_bodyOnly = [];
session_other_rates_bodyOnly = [];

for i = 1:size(session_durationInSeconds_both, 1)
    valid_faces_both = find(session_durationInSeconds_both(i, :) >= threshold_time);
    valid_faces_viewOnly = find(session_durationInSeconds_viewOnly(i, :) >= threshold_time);
    valid_faces_bodyOnly = find(session_durationInSeconds_bodyOnly(i, :) >= threshold_time);

    session_selected_faces_both = intersect(selected_faces_body, valid_faces_both);
    session_other_faces_both = intersect(other_faces_body, valid_faces_both);

    session_selected_faces_viewOnly = intersect(selected_faces_view, valid_faces_viewOnly);
    session_other_faces_viewOnly = intersect(other_faces_view, valid_faces_viewOnly);

    session_selected_faces_bodyOnly = intersect(selected_faces_body, valid_faces_bodyOnly);
    session_other_faces_bodyOnly = intersect(other_faces_body, valid_faces_bodyOnly);

    session_selected_rates_both = [session_selected_rates_both, ...
        session_rippleCounts_both(i, session_selected_faces_both) ./ session_durationInSeconds_both(i, session_selected_faces_both)];

    session_other_rates_both = [session_other_rates_both, ...
        session_rippleCounts_both(i, session_other_faces_both) ./ session_durationInSeconds_both(i, session_other_faces_both)];

    session_selected_rates_viewOnly = [session_selected_rates_viewOnly, ...
        session_rippleCounts_viewOnly(i, session_selected_faces_viewOnly) ./ session_durationInSeconds_viewOnly(i, session_selected_faces_viewOnly)];

    session_other_rates_viewOnly = [session_other_rates_viewOnly, ...
        session_rippleCounts_viewOnly(i, session_other_faces_viewOnly) ./ session_durationInSeconds_viewOnly(i, session_other_faces_viewOnly)];

    session_selected_rates_bodyOnly = [session_selected_rates_bodyOnly, ...
        session_rippleCounts_bodyOnly(i, session_selected_faces_bodyOnly) ./ session_durationInSeconds_bodyOnly(i, session_selected_faces_bodyOnly)];

    session_other_rates_bodyOnly = [session_other_rates_bodyOnly, ...
        session_rippleCounts_bodyOnly(i, session_other_faces_bodyOnly) ./ session_durationInSeconds_bodyOnly(i, session_other_faces_bodyOnly)];
end

conditions = {session_selected_rates_both, session_other_rates_both, ...
              session_selected_rates_viewOnly, session_other_rates_viewOnly, ...
              session_selected_rates_bodyOnly, session_other_rates_bodyOnly};
for i = 1:length(conditions)
    conditions{i}(isnan(conditions{i})) = 0;
end
[session_selected_rates_both, session_other_rates_both, ...
 session_selected_rates_viewOnly, session_other_rates_viewOnly, ...
 session_selected_rates_bodyOnly, session_other_rates_bodyOnly] = deal(conditions{:});

stat_test_choice = 2;
all_rates = [session_selected_rates_both'; session_other_rates_both'; ...
             session_selected_rates_viewOnly'; session_other_rates_viewOnly'; ...
             session_selected_rates_bodyOnly'; session_other_rates_bodyOnly'];

group_labels = [repmat("Both - Reward", length(session_selected_rates_both), 1);
                repmat("Both - Other", length(session_other_rates_both), 1);
                repmat("View Only - Reward", length(session_selected_rates_viewOnly), 1);
                repmat("View Only - Other", length(session_other_rates_viewOnly), 1);
                repmat("Body Only - Reward", length(session_selected_rates_bodyOnly), 1);
                repmat("Body Only - Other", length(session_other_rates_bodyOnly), 1)];

significant_pairwise = table(strings(0,1), strings(0,1), zeros(0,1), strings(0,1), 'VariableNames', {'Group1','Group2','pValue','TestDirection'});
if stat_test_choice == 1
    [p_stat, tbl, stats] = anova1(all_rates, group_labels, 'off');
    disp(['ANOVA p-value: ', num2str(p_stat)]);
    if p_stat < 0.05
        disp("Post-hoc Analysis (Bonferroni):");
        results = multcompare(stats, 'CType', 'bonferroni', 'Display', 'on');
        disp(array2table(results, 'VariableNames', {'Group1', 'Group2', 'MeanDiff', 'LowerCI', 'UpperCI', 'pValue'}));
    end
else
    [p_stat, tbl, stats] = kruskalwallis(all_rates, group_labels, 'off');
    disp(['Kruskal-Wallis p-value: ', num2str(p_stat)]);
    significant_pairwise = table(strings(0,1), strings(0,1), zeros(0,1), strings(0,1), ...
        'VariableNames', {'Group1','Group2','pValue','TestDirection'});
    if p_stat < 0.05
        disp("Post-hoc Analysis (Wilcoxon Rank-Sum, One-Tailed for Reward Comparisons):");
        unique_groups = unique(group_labels);
        num_groups = length(unique_groups);
        pairwise_results = [];
        for i = 1:num_groups
            for j = i+1:num_groups
                group1_idx = group_labels == unique_groups(i);
                group2_idx = group_labels == unique_groups(j);
                group1 = all_rates(group1_idx);
                group2 = all_rates(group2_idx);
                if contains(unique_groups{i}, 'Reward') && contains(unique_groups{j}, 'Other')
                    tail_option = 'right';
                elseif contains(unique_groups{j}, 'Reward') && contains(unique_groups{i}, 'Other')
                    tail_option = 'left';
                else
                    tail_option = 'both';
                end
                [p, ~, stats] = ranksum(group1, group2, 'tail', tail_option);
                pairwise_results = [pairwise_results; unique_groups(i), unique_groups(j), p, string(tail_option)];
            end
        end
        pairwise_table = array2table(pairwise_results, ...
            'VariableNames', {'Group1', 'Group2', 'pValue', 'TestDirection'});
        pairwise_table.Group1 = string(pairwise_table.Group1);
        pairwise_table.Group2 = string(pairwise_table.Group2);
        pairwise_table.pValue = str2double(string(pairwise_table.pValue));
        pairwise_table.TestDirection = string(pairwise_table.TestDirection);
        disp(pairwise_table);

        significant_pairwise = pairwise_table(pairwise_table.pValue < 0.05, :);
        if ~isempty(significant_pairwise)
            disp('Significant post-hoc comparisons (p < 0.05):');
            disp(significant_pairwise);
        end
    end
end

group_names = ["Both - Reward", "Both - Other", "View Only - Reward", "View Only - Other", "Body Only - Reward", "Body Only - Other"];
means = [mean(session_selected_rates_both), mean(session_other_rates_both), ...
         mean(session_selected_rates_viewOnly), mean(session_other_rates_viewOnly), ...
         mean(session_selected_rates_bodyOnly), mean(session_other_rates_bodyOnly)];
medians = [median(session_selected_rates_both), median(session_other_rates_both), ...
           median(session_selected_rates_viewOnly), median(session_other_rates_viewOnly), ...
           median(session_selected_rates_bodyOnly), median(session_other_rates_bodyOnly)];
std_devs = [std(session_selected_rates_both), std(session_other_rates_both), ...
            std(session_selected_rates_viewOnly), std(session_other_rates_viewOnly), ...
            std(session_selected_rates_bodyOnly), std(session_other_rates_bodyOnly)];
summary_table = table(group_names', means', medians', std_devs', ...
                      'VariableNames', {'Group', 'Mean', 'Median', 'StdDev'});
disp("Summary Statistics for SWR Rates:");
disp(summary_table);

analyze_swr_rates_combined(session_selected_rates_both, session_other_rates_both, ...
                           session_selected_rates_viewOnly, session_other_rates_viewOnly, ...
                           session_selected_rates_bodyOnly, session_other_rates_bodyOnly, ...
                           session_selected_rates_viewOnly, session_other_rates_viewOnly, ...
                           session_selected_rates_bodyOnly, session_other_rates_bodyOnly, false, significant_pairwise);

%% Subject / epoch summary
disp(' ');
disp(['=== Subject / Epoch Summary (' upper(analysisMode) ' Script) ===']);
for ii = 1:numel(analysisUnits)
    fprintf('%2d | Subject: %-2s | Epoch: %-9s | SessionID: %s\n', ii, analysisUnits(ii).subject, analysisUnits(ii).epochLabel, analysisUnits(ii).sessionID);
end
print_subject_epoch_summary_faces_epochsplit(analysisUnits, session_rippleCounts_body, session_durationInSeconds_body, session_rippleCounts_view, session_durationInSeconds_view);

function plot_swr_heatmap_with_labels_foraging(all_heatm, all_labels, selected_faces, other_faces)
    figure();
    gym();
    hold on;
    selected_mask = ismember(all_labels, selected_faces);
    plot3(all_heatm(selected_mask, 1), all_heatm(selected_mask, 2), all_heatm(selected_mask, 3), 'r.', 'MarkerSize', 1);
    other_mask = ismember(all_labels, other_faces);
    plot3(all_heatm(other_mask, 1), all_heatm(other_mask, 2), all_heatm(other_mask, 3), 'b.', 'MarkerSize', 1);
    title('SWR Heatmap Points: Selected Faces (Red) vs Other Faces (Blue)');
    xlabel('X'); ylabel('Y'); zlabel('Z');
    hold off;
end

% Helper functions (find_SWR_indices, extract_behavioral_params, assign_quadrant_labels, compute_ripple_metrics, plot_all_sessions) are fully implemented below.
% Helper function: find_SWR_indices
function [included_ripples, matching_indices] = find_SWR_indices(SWR_results, TrackingTime, time)
    included_ripples = [];
    matching_indices = [];
    for x = 1:numel(SWR_results)
        indices = SWR_results(x).Indices;
        for event = 1:size(indices, 1)
            ripple_start_seconds = time(indices(event, 1));
            ripple_end_seconds = time(indices(event, 2));
            for j = 1:numel(TrackingTime)
                if j < numel(TrackingTime) && ripple_start_seconds >= TrackingTime(j) && ripple_start_seconds < TrackingTime(j + 1)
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

% Helper function: extract_behavioral_params
function [SWR_heatm_cell, SWR_distances_cell, SWR_h_vel, SWR_v_vel, SWR_r_vel, SWR_ang_vel] = extract_behavioral_params(heatm, distances, h_vel, v_vel, r_vel, ang_vel, matching_indices)
    n = size(matching_indices, 1);
    SWR_heatm_cell = cell(n, 1);
    SWR_distances_cell = cell(n, 1);
    SWR_h_vel = cell(n, 1);
    SWR_v_vel = cell(n, 1);
    SWR_r_vel = cell(n, 1);
    SWR_ang_vel = cell(n, 1);
    for x = 1:n
        SWR_heatm_cell{x} = heatm(matching_indices(x, 1):matching_indices(x, 2), :);
        SWR_distances_cell{x} = distances(:, matching_indices(x, 1):matching_indices(x, 2));
        SWR_h_vel{x} = h_vel(matching_indices(x, 1):matching_indices(x, 2), :);
        SWR_v_vel{x} = v_vel(matching_indices(x, 1):matching_indices(x, 2), :);
        SWR_r_vel{x} = r_vel(matching_indices(x, 1):matching_indices(x, 2), :);
        SWR_ang_vel{x} = ang_vel(matching_indices(x, 1):matching_indices(x, 2), :);
    end
end

% Helper function: assign_quadrant_labels
function [labels,centers] = assign_quadrant_labels(heatm, all_quads)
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

function [rippleCounts_both, durationInSeconds_both, SWR_duration_both, ...
          rippleCounts_viewOnly, durationInSeconds_viewOnly, SWR_duration_viewOnly, ...
          rippleCounts_bodyOnly, durationInSeconds_bodyOnly, SWR_duration_bodyOnly, ...
          rippleCounts_viewIndependent, durationInSeconds_viewIndependent, SWR_duration_viewIndependent, ...
          rippleCounts_bodyIndependent, durationInSeconds_bodyIndependent, SWR_duration_bodyIndependent] = ...
          compute_ripple_metrics(SWR_quadlabel_body, SWR_quadlabel_view, labels_body, labels_view, neural_time)

    % Initialize variables
    rippleCounts_both = zeros(1, 72);
    durationInSeconds_both = zeros(1, 72);
    SWR_duration_both = zeros(1, 72);
    
    rippleCounts_viewOnly = zeros(1, 72);
    durationInSeconds_viewOnly = zeros(1, 72);
    SWR_duration_viewOnly = zeros(1, 72);
    
    rippleCounts_bodyOnly = zeros(1, 72);
    durationInSeconds_bodyOnly = zeros(1, 72);
    SWR_duration_bodyOnly = zeros(1, 72);

    rippleCounts_viewIndependent = zeros(1, 72);
    durationInSeconds_viewIndependent = zeros(1, 72);
    SWR_duration_viewIndependent = zeros(1, 72);

    rippleCounts_bodyIndependent = zeros(1, 72);
    durationInSeconds_bodyIndependent = zeros(1, 72);
    SWR_duration_bodyIndependent = zeros(1, 72);

    % Ensure matching lengths
    min_length = min([length(labels_body), length(labels_view), length(neural_time)]);
    labels_body = labels_body(1:min_length);
    labels_view = labels_view(1:min_length);
    neural_time = neural_time(1:min_length);

    % Compute total duration spent at each face using contiguous epochs
    for label = 1:72
        valid_indices_both = find((labels_body == label) & (labels_view == label));
        valid_indices_viewOnly = find((labels_view == label) & (labels_body ~= label));
        valid_indices_bodyOnly = find((labels_body == label) & (labels_view ~= label));
        valid_indices_viewIndependent = find(labels_view == label);
        valid_indices_bodyIndependent = find(labels_body == label);

        % Compute durations using contiguous segments
        durationInSeconds_both(label) = compute_duration(valid_indices_both, neural_time);
        durationInSeconds_viewOnly(label) = compute_duration(valid_indices_viewOnly, neural_time);
        durationInSeconds_bodyOnly(label) = compute_duration(valid_indices_bodyOnly, neural_time);
        durationInSeconds_viewIndependent(label) = compute_duration(valid_indices_viewIndependent, neural_time);
        durationInSeconds_bodyIndependent(label) = compute_duration(valid_indices_bodyIndependent, neural_time);
    end

    % Process SWR labels: Assign each ripple only to the face it spends the most time in
    for x = 1:numel(SWR_quadlabel_body)
        body_labels = SWR_quadlabel_body{x};
        view_labels = SWR_quadlabel_view{x};

        % Compute duration per face
        [dominantLabel_both, maxDuration_both] = find_dominant_label(body_labels, view_labels, labels_body, labels_view, neural_time, true, 'both');
        [dominantLabel_viewOnly, maxDuration_viewOnly] = find_dominant_label(body_labels, view_labels, labels_body, labels_view, neural_time, false, 'view');
        [dominantLabel_bodyOnly, maxDuration_bodyOnly] = find_dominant_label(body_labels, view_labels, labels_body, labels_view, neural_time, false, 'body');

        % Assign ripple counts & SWR durations
        if ~isempty(dominantLabel_both)
            rippleCounts_both(dominantLabel_both) = rippleCounts_both(dominantLabel_both) + 1;
            SWR_duration_both(dominantLabel_both) = SWR_duration_both(dominantLabel_both) + maxDuration_both;
        end
        if ~isempty(dominantLabel_viewOnly)
            rippleCounts_viewOnly(dominantLabel_viewOnly) = rippleCounts_viewOnly(dominantLabel_viewOnly) + 1;
            SWR_duration_viewOnly(dominantLabel_viewOnly) = SWR_duration_viewOnly(dominantLabel_viewOnly) + maxDuration_viewOnly;
        end
        if ~isempty(dominantLabel_bodyOnly)
            rippleCounts_bodyOnly(dominantLabel_bodyOnly) = rippleCounts_bodyOnly(dominantLabel_bodyOnly) + 1;
            SWR_duration_bodyOnly(dominantLabel_bodyOnly) = SWR_duration_bodyOnly(dominantLabel_bodyOnly) + maxDuration_bodyOnly;
        end
        
        % New: Count ripple for View-Independent and Body-Independent
        if ~isempty(dominantLabel_viewOnly)
            rippleCounts_viewIndependent(dominantLabel_viewOnly) = rippleCounts_viewIndependent(dominantLabel_viewOnly) + 1;
        end
        if ~isempty(dominantLabel_bodyOnly)
            rippleCounts_bodyIndependent(dominantLabel_bodyOnly) = rippleCounts_bodyIndependent(dominantLabel_bodyOnly) + 1;
        end
        if ~isempty(dominantLabel_both)
            rippleCounts_viewIndependent(dominantLabel_both) = rippleCounts_viewIndependent(dominantLabel_both) + 1;
            rippleCounts_bodyIndependent(dominantLabel_both) = rippleCounts_bodyIndependent(dominantLabel_both) + 1;
        end
    end
end

% Helper function: plot_all_sessions
function plot_all_sessions(all_heatm,centers)
    figure();
    gym();
    hold on;
    plot3(all_heatm(:, 1), all_heatm(:, 2), all_heatm(:, 3), 'r.', 'MarkerSize', .1);
    % for i = 1:size(centers,1)
    %     text(centers(i, 1), centers(i, 2), centers(i, 3), num2str(i), 'FontSize', 10, 'HorizontalAlignment', 'center');
    % end
    hold off;
end

function plot_swr_heatmap_with_labels(all_heatm, all_labels, selected_faces, intermediate_faces, other_faces)
    figure();
    gym();
    hold on;
    
    % Define colors
    color_selected = [0.5, 0, 0]; % Burgundy
    color_intermediate = [0.7, 0.5, 0]; % Mustard
    color_other = [0.5, 0.5, 0.5]; % Grey
    
    % Plot Reward Sites in Burgundy
    selected_mask = ismember(all_labels, selected_faces);
    plot3(all_heatm(selected_mask, 1), all_heatm(selected_mask, 2), all_heatm(selected_mask, 3), '.', 'Color', color_selected, 'MarkerSize', 1);
    
    % Plot Intermediate Faces in Mustard
    intermediate_mask = ismember(all_labels, intermediate_faces);
    plot3(all_heatm(intermediate_mask, 1), all_heatm(intermediate_mask, 2), all_heatm(intermediate_mask, 3), '.', 'Color', color_intermediate, 'MarkerSize', 1);
    
    % Plot Other Faces in Grey
    other_mask = ismember(all_labels, other_faces);
    plot3(all_heatm(other_mask, 1), all_heatm(other_mask, 2), all_heatm(other_mask, 3), '.', 'Color', color_other, 'MarkerSize', 1);
    
    title('SWR Heatmap Points: Reward (Burgundy), Intermediate (Mustard), Other (Grey)');
    xlabel('X'); ylabel('Y'); zlabel('Z');
    hold off;
end

function analyze_swr_rates_combined(selected_rates_both, other_rates_both, ...
                                    selected_rates_viewOnly, other_rates_viewOnly, ...
                                    selected_rates_bodyOnly, other_rates_bodyOnly, ...
                                    selected_rates_view, other_rates_view, ...
                                    selected_rates_body, other_rates_body, ...
                                    showIndependent, significant_pairwise)

    if nargin < 11
        showIndependent = true; % Default to showing independent conditions
    end
    if nargin < 12
        significant_pairwise = table(strings(0,1), strings(0,1), zeros(0,1), strings(0,1), ...
            'VariableNames', {'Group1','Group2','pValue','TestDirection'});
    end

    figure; hold on;
    
    % Define colors for different conditions
    colors_SWR = [0.55, 0.11, 0.11; 0.85, 0.55, 0.55;  % Both - Dark Red, Light Red
                  0.55, 0.55, 0.11; 0.85, 0.85, 0.55;  % View-Only - Dark Yellow, Light Yellow
                  0.11, 0.55, 0.11; 0.55, 0.85, 0.55]; % Body-Only - Dark Green, Light Green

    colors_Independent = [0.11, 0.11, 0.55; 0.5, 0.5, 0.5]; % View & Body Independent (Default Blue, Gray)

    % Remove outliers exactly as before
    removeOutliers = @(data) rmoutliers(data, "percentiles", [1, 99]);

    selected_rates_both_no_outliers = removeOutliers(selected_rates_both);
    other_rates_both_no_outliers = removeOutliers(other_rates_both);

    selected_rates_viewOnly_no_outliers = removeOutliers(selected_rates_viewOnly);
    other_rates_viewOnly_no_outliers = removeOutliers(other_rates_viewOnly);

    selected_rates_bodyOnly_no_outliers = removeOutliers(selected_rates_bodyOnly);
    other_rates_bodyOnly_no_outliers = removeOutliers(other_rates_bodyOnly);

    selected_rates_view_no_outliers = removeOutliers(selected_rates_view);
    other_rates_view_no_outliers = removeOutliers(other_rates_view);

    selected_rates_body_no_outliers = removeOutliers(selected_rates_body);
    other_rates_body_no_outliers = removeOutliers(other_rates_body);

    % Keep same positions / labels logic
    group_positions = 1:10;
    if ~showIndependent
        group_positions = 1:6;
    end

    % ---------- PLOTTING ONLY CHANGED HERE ----------
    % Horizontal boxplots using the ORIGINAL data vectors (same as your old boxplots)
    boxplot(selected_rates_both,      'Positions', 1,  'Colors', 'k', 'Widths', 0.5, 'Symbol', '', 'Orientation', 'horizontal');
    boxplot(other_rates_both,         'Positions', 2,  'Colors', 'k', 'Widths', 0.5, 'Symbol', '', 'Orientation', 'horizontal');
    boxplot(selected_rates_viewOnly,  'Positions', 3,  'Colors', 'k', 'Widths', 0.5, 'Symbol', '', 'Orientation', 'horizontal');
    boxplot(other_rates_viewOnly,     'Positions', 4,  'Colors', 'k', 'Widths', 0.5, 'Symbol', '', 'Orientation', 'horizontal');
    boxplot(selected_rates_bodyOnly,  'Positions', 5,  'Colors', 'k', 'Widths', 0.5, 'Symbol', '', 'Orientation', 'horizontal');
    boxplot(other_rates_bodyOnly,     'Positions', 6,  'Colors', 'k', 'Widths', 0.5, 'Symbol', '', 'Orientation', 'horizontal');
    
    if showIndependent
        boxplot(selected_rates_view,  'Positions', 7,  'Colors', 'k', 'Widths', 0.5, 'Symbol', '', 'Orientation', 'horizontal');
        boxplot(other_rates_view,     'Positions', 8,  'Colors', 'k', 'Widths', 0.5, 'Symbol', '', 'Orientation', 'horizontal');
        boxplot(selected_rates_body,  'Positions', 9,  'Colors', 'k', 'Widths', 0.5, 'Symbol', '', 'Orientation', 'horizontal');
        boxplot(other_rates_body,     'Positions', 10, 'Colors', 'k', 'Widths', 0.5, 'Symbol', '', 'Orientation', 'horizontal');
    end

    % Keep box/whisker lines modest
    set(findobj(gca, 'Tag', 'Box'),     'LineWidth', 1.5)
    set(findobj(gca, 'Tag', 'Whisker'), 'LineWidth', 1.5)
    set(findobj(gca, 'Tag', 'Cap'),     'LineWidth', 1.5)

    % Median colors matched to original condition colors
    medianColors = [ ...
        colors_SWR(1,:); ...
        colors_SWR(2,:); ...
        colors_SWR(3,:); ...
        colors_SWR(4,:); ...
        colors_SWR(5,:); ...
        colors_SWR(6,:); ...
        colors_Independent(1,:); ...
        colors_Independent(2,:); ...
        colors_Independent(1,:); ...
        colors_Independent(2,:)  ...
    ];

    if showIndependent
        color_boxplot_medians_horizontal_epochsplit(gca, 1:10, medianColors);
    else
        color_boxplot_medians_horizontal_epochsplit(gca, 1:6, medianColors(1:6,:));
    end

    % Jittered dots using the same outlier-trimmed vectors you were using for violin shapes
    plotJitteredDots_horizontal_epochsplit(gca, 1, selected_rates_both_no_outliers,     colors_SWR(1,:), 0.12, 20, 0.35);
    plotJitteredDots_horizontal_epochsplit(gca, 2, other_rates_both_no_outliers,        colors_SWR(2,:), 0.12, 20, 0.35);
    plotJitteredDots_horizontal_epochsplit(gca, 3, selected_rates_viewOnly_no_outliers, colors_SWR(3,:), 0.12, 20, 0.35);
    plotJitteredDots_horizontal_epochsplit(gca, 4, other_rates_viewOnly_no_outliers,    colors_SWR(4,:), 0.12, 20, 0.35);
    plotJitteredDots_horizontal_epochsplit(gca, 5, selected_rates_bodyOnly_no_outliers, colors_SWR(5,:), 0.12, 20, 0.35);
    plotJitteredDots_horizontal_epochsplit(gca, 6, other_rates_bodyOnly_no_outliers,    colors_SWR(6,:), 0.12, 20, 0.35);

    if showIndependent
        plotJitteredDots_horizontal_epochsplit(gca, 7,  selected_rates_view_no_outliers, colors_Independent(1,:), 0.12, 20, 0.35);
        plotJitteredDots_horizontal_epochsplit(gca, 8,  other_rates_view_no_outliers,    colors_Independent(2,:), 0.12, 20, 0.35);
        plotJitteredDots_horizontal_epochsplit(gca, 9,  selected_rates_body_no_outliers, colors_Independent(1,:), 0.12, 20, 0.35);
        plotJitteredDots_horizontal_epochsplit(gca, 10, other_rates_body_no_outliers,    colors_Independent(2,:), 0.12, 20, 0.35);
    end
    % ---------- END OF PLOTTING CHANGE ----------

    % Set labels and title
    title('SWR Rates Across Conditions: Reward vs Other Faces');
    xlabel('SWR Rate (events/sec)');
    yticks(group_positions);
    yticklabels({'Both-Reward', 'Both-Other', 'ViewOnly-Reward', 'ViewOnly-Other', ...
                 'BodyOnly-Reward', 'BodyOnly-Other', 'View-Reward', 'View-Other', ...
                 'Body-Reward', 'Body-Other'});
    ylim([min(group_positions)-0.75, max(group_positions)+0.75]);
    xlim([0, 0.7]);

    % Flip axis so order reads top-to-bottom like the old left-to-right layout
    set(gca, 'YDir', 'reverse');

    % Annotate significant post-hoc tests on the Kruskal-Wallis figure
    if ~isempty(significant_pairwise)
        annotate_significant_pairs_horizontal_epochsplit(gca, significant_pairwise, showIndependent);
    end

    hold off;
end

function plotJitteredDots_horizontal_epochsplit(ax, yCenter, data, dotColor, jitterWidth, markerSize, alphaVal)
    data = data(:);
    data = data(isfinite(data));
    if isempty(data)
        return;
    end

    y = yCenter + (rand(size(data)) - 0.5) * 2 * jitterWidth;

    scatter(ax, data, y, markerSize, ...
        'MarkerFaceColor', dotColor, ...
        'MarkerEdgeColor', 'none', ...
        'MarkerFaceAlpha', alphaVal);
end

function color_boxplot_medians_horizontal_epochsplit(ax, positions, ~)
    % Force every horizontal boxplot median line to black
    hMed = findobj(ax, 'Tag', 'Median');
    for k = 1:numel(hMed)
        hMed(k).Color = [0 0 0];
        hMed(k).LineWidth = 4;
    end
end

function annotate_significant_pairs_horizontal_epochsplit(ax, significant_pairwise, showIndependent)
    if isempty(significant_pairwise)
        return;
    end

    labelMap = containers.Map( ...
        {'Both - Reward','Both - Other','View Only - Reward','View Only - Other','Body Only - Reward','Body Only - Other', ...
         'View-Reward','View-Other','Body-Reward','Body-Other','View - Reward','View - Other','Body - Reward','Body - Other'}, ...
        [1,2,3,4,5,6,7,8,9,10,7,8,9,10]);

    xlim_curr = xlim(ax);
    xBase = xlim_curr(2) * 0.72;
    xStep = (xlim_curr(2) - xlim_curr(1)) * 0.06;
    lineCount = 0;

    for k = 1:height(significant_pairwise)
        g1 = char(significant_pairwise.Group1(k));
        g2 = char(significant_pairwise.Group2(k));
        p  = significant_pairwise.pValue(k);

        if ~(isKey(labelMap, g1) && isKey(labelMap, g2))
            continue;
        end

        y1 = labelMap(g1);
        y2 = labelMap(g2);

        if ~showIndependent && (y1 > 6 || y2 > 6)
            continue;
        end

        lineCount = lineCount + 1;
        x = xBase + (lineCount-1) * xStep;

        plot(ax, [x-0.01 x x x-0.01], [y1 y1 y2 y2], 'k-', 'LineWidth', 1.25);

        % Convert p-value to asterisks
        if p < 0.001
            pText = '***';
        elseif p < 0.01
            pText = '**';
        elseif p < 0.05
            pText = '*';
        else
            pText = 'n.s.';
        end

        text(ax, x + 0.01, mean([y1 y2]), pText, ...
            'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'middle', ...
            'FontSize', 14, ...
            'FontWeight', 'bold', ...
            'Color', 'k', ...
            'Rotation', 0);
    end

    if lineCount > 0
        xlim(ax, [xlim_curr(1), max(xlim_curr(2), xBase + lineCount*xStep + 0.08)]);
    end
end

function total_duration = compute_duration(valid_indices, neural_time)
    if isempty(valid_indices)
        total_duration = 0;
        return;
    end
    
    % Identify contiguous segments
    segment_breaks = find(diff(valid_indices) > 1);
    segment_starts = [1; segment_breaks + 1];
    segment_ends = [segment_breaks; length(valid_indices)];

    % Sum only the valid durations within contiguous epochs
    total_duration = 0;
    for seg = 1:length(segment_starts)
        idx_range = valid_indices(segment_starts(seg):segment_ends(seg));
        total_duration = total_duration + (neural_time(idx_range(end)) - neural_time(idx_range(1)));
    end
end

function [dominantLabel, maxDuration] = find_dominant_label(body_labels, view_labels, labels_body, labels_view, neural_time, isBoth, mode)
    dominantLabel = [];
    maxDuration = 0;

    if isBoth
        commonLabels = intersect(body_labels, view_labels);
    elseif strcmp(mode, 'view')
        commonLabels = setdiff(view_labels, body_labels);
    elseif strcmp(mode, 'body')
        commonLabels = setdiff(body_labels, view_labels);
    else
        return;
    end

    if isempty(commonLabels)
        return;
    end

    % Compute duration per face
    timePerFace = zeros(size(commonLabels));
    for i = 1:numel(commonLabels)
        label = commonLabels(i);
        valid_indices = find(labels_body == label & labels_view == label);
        if strcmp(mode, 'view')
            valid_indices = find(labels_view == label & labels_body ~= label);
        elseif strcmp(mode, 'body')
            valid_indices = find(labels_body == label & labels_view ~= label);
        end

        timePerFace(i) = compute_duration(valid_indices, neural_time);
    end

    % Find face with max duration
    [maxDuration, maxIdx] = max(timePerFace);
    if maxDuration > 0
        dominantLabel = commonLabels(maxIdx);
    end
end

function style_violin_outline_epochsplit(v, edgeColor)
    % Make violin outline-only
    if isempty(v) || ~isvalid(v)
        return;
    end

    if isprop(v, 'FaceColor')
        v.FaceColor = edgeColor;
    end
    if isprop(v, 'FaceAlpha')
        v.FaceAlpha = 0;
    end
    if isprop(v, 'EdgeColor')
        v.EdgeColor = edgeColor;
    end
    if isprop(v, 'LineWidth')
        v.LineWidth = 2;
    end
end

function color_boxplot_medians_epochsplit(ax, positions, colorMap)
    % Recolor each median line by nearest x-position
    hMed = findobj(ax, 'Tag', 'Median');
    for k = 1:numel(hMed)
        xmid = mean(hMed(k).XData);
        [~, idx] = min(abs(positions - xmid));
        hMed(k).Color = colorMap;
        hMed(k).LineWidth = 4;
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
        warning('Epoch split not found: %s. Proceeding without L_seq2 splitting.', epochInfoPath);
    end

    for i = 1:numel(swrFiles)
        swrName = swrFiles{i};
        trackName = trackingFiles{i};
        combo = [swrName ' ' trackName ' ' trackingPaths{i}];
        sessionID = extract_session_id_epochsplit(combo);
        subject = infer_subject_epochsplit(combo);
        [forageStart, memoryStart] = lookup_epoch_starts_epochsplit(epochMeta, sessionID);
        isSplitCandidate = contains(lower(combo), 'l_seq2') || contains(lower(combo), 'seq2');
        fprintf('Session %d/%d: %s | sessionID=%s | subject=%s | splitCandidate=%d | forageStart=%g | memoryStart=%g', ...
            i, numel(swrFiles), swrName, sessionID, subject, isSplitCandidate, forageStart, memoryStart);

        switch lower(splitMode)
            case 'foraging'
                if isSplitCandidate
                    if isfinite(forageStart)
                        analysisUnits(end+1) = make_unit_epochsplit(swrName, swrPath, trackName, trackingPaths{i}, subject, sessionID, 'Foraging', forageStart, memoryStart, i); %#ok<AGROW>
                    else
                        warning('Skipping foraging split for %s because no foraging start was found.', swrName);
                    end
                else
                    analysisUnits(end+1) = make_unit_epochsplit(swrName, swrPath, trackName, trackingPaths{i}, subject, sessionID, 'Foraging', -inf, inf, i); %#ok<AGROW>
                end

            case {'sequence','memory'}
                if isSplitCandidate
                    if isfinite(memoryStart)
                        analysisUnits(end+1) = make_unit_epochsplit(swrName, swrPath, trackName, trackingPaths{i}, subject, sessionID, 'Memory', memoryStart, inf, i); %#ok<AGROW>
                    else
                        warning('Skipping memory split for %s because no memory start was found.', swrName);
                    end
                else
                    analysisUnits(end+1) = make_unit_epochsplit(swrName, swrPath, trackName, trackingPaths{i}, subject, sessionID, 'Memory', -inf, inf, i); %#ok<AGROW>
                end

            otherwise % all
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
    candidates = strings(0,1);

    for r = 2:size(epochMeta,1)
        val = sessionCol{r};
        candidate = normalize_session_id_epochsplit(val);
        if ~isempty(candidate)
            candidates(end+1,1) = string(candidate); %#ok<AGROW>
        end
        if strcmp(candidate, sessionID)
            rowIdx = r;
            break;
        end
    end

    if isempty(rowIdx)
        warning('No matching session ID found in recording notes for %s.', sessionID);
        return;
    end

    if size(epochMeta,2) >= 6
        forageStart = parse_epoch_value_epochsplit(epochMeta{rowIdx,6});
    end
    if size(epochMeta,2) >= 7
        memoryStart = parse_epoch_value_epochsplit(epochMeta{rowIdx,7});
    end

    fprintf('Epoch split match: session %s -> row %d, forageStart=%g, memoryStart=%g', ...
        sessionID, rowIdx, forageStart, memoryStart);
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
            eventEnds = tSec(idx(:,2));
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

function print_subject_epoch_summary_states_epochsplit(subjectNames, epochNames,tSSF, tSMH, tMSH, tMMH, cSSF, cSMH, cMSH, cMMH)

    uSubs = unique(subjectNames);
    disp(' ');
    disp('=== Per-subject summary ===');
    for i = 1:numel(uSubs)
        idx = strcmp(subjectNames, uSubs{i});
        fprintf('Subject %s | Units: %d | Epochs: %s\n', uSubs{i}, sum(idx), strjoin(unique(epochNames(idx)), ', '));
        fprintf('  State 1 time %.2f s, ripples %d\n', sum(tSSF(idx)), sum(cSSF(idx)));
        fprintf('  State 2 time %.2f s, ripples %d\n', sum(tSMH(idx)), sum(cSMH(idx)));
        fprintf('  State 3 time %.2f s, ripples %d\n', sum(tMSH(idx)), sum(cMSH(idx)));
        fprintf('  State 4 time %.2f s, ripples %d\n', sum(tMMH(idx)), sum(cMMH(idx)));
    end
end

function print_subject_epoch_summary_faces_epochsplit(analysisUnits, session_rippleCounts_body, session_durationInSeconds_body, session_rippleCounts_view, session_durationInSeconds_view)
    disp(' ');
    disp('=== Per-subject summary ===');
    subjects = unique({analysisUnits.subject});
    for i = 1:numel(subjects)
        idx = strcmp({analysisUnits.subject}, subjects{i});
        fprintf('Subject %s | Units: %d | Epochs: %s\n', subjects{i}, sum(idx), strjoin(unique({analysisUnits(idx).epochLabel}), ', '));
        fprintf('  Body total ripples: %d | Body total duration: %.2f s\n', sum(sum(session_rippleCounts_body(idx,:),2)), sum(sum(session_durationInSeconds_body(idx,:),2)));
        fprintf('  View total ripples: %d | View total duration: %.2f s\n', sum(sum(session_rippleCounts_view(idx,:),2)), sum(sum(session_durationInSeconds_view(idx,:),2)));
    end
end

function analyze_swr_rates_sessions(selected_rates, other_rates, title_text)
    figure; hold on;

    % Define colors: Reward (Red) and Other (Blue)
    colors_SWR = [1, 0, 0;  % Reward - Red
                  0, 0, 1]; % Other - Blue

    % Remove outliers
    selected_rates_no_outliers = rmoutliers(selected_rates, "percentiles", [1, 99]);
    other_rates_no_outliers    = rmoutliers(other_rates, "percentiles", [1, 99]);

    % Box plots
    boxplot(selected_rates_no_outliers, 'Positions', 1, 'Colors', 'k', 'Widths', 0.1, 'Symbol', '');
    boxplot(other_rates_no_outliers,    'Positions', 2, 'Colors', 'k', 'Widths', 0.1, 'Symbol', '');

    % Keep box/whisker lines modest
    set(findobj(gca, 'Tag', 'Box'),     'LineWidth', 1.5)
    set(findobj(gca, 'Tag', 'Whisker'), 'LineWidth', 1.5)
    set(findobj(gca, 'Tag', 'Cap'),     'LineWidth', 1.5)

    % Match median color to group color and highlight it
    color_boxplot_medians_epochsplit(gca, [1 2], [0 0 0]);

    % Add jittered dots
    plotJitteredDots_epochsplit(gca, 1, selected_rates_no_outliers(selected_rates_no_outliers>=0), colors_SWR(1,:), 0.08, 20, 0.1);
    plotJitteredDots_epochsplit(gca, 2, other_rates_no_outliers(other_rates_no_outliers>=0),    colors_SWR(2,:), 0.08, 20, 0.1);
    boxplot(selected_rates_no_outliers, 'Positions', 1, 'Colors', 'k', 'Widths', 0.1, 'Symbol', '');
    boxplot(other_rates_no_outliers,    'Positions', 2, 'Colors', 'k', 'Widths', 0.1, 'Symbol', '');
    title(title_text);
    ylabel('SWR Rate (events/s)');
    xticks([1, 2]);
    xticklabels({'Reward', 'Other'});
    ylim([0, 0.7]);
    hold off;

    % Normality test
    [h_sel, ~] = kstest((selected_rates_no_outliers - mean(selected_rates_no_outliers)) / std(selected_rates_no_outliers));
    [h_oth, ~] = kstest((other_rates_no_outliers - mean(other_rates_no_outliers)) / std(other_rates_no_outliers));

    % Choose appropriate test
    if h_sel == 0 && h_oth == 0
        [~, p_test] = ttest2(selected_rates_no_outliers, other_rates_no_outliers, 'Tail', 'right');
        disp([title_text, ' - t-test p-value: ', num2str(p_test)]);
    else
        [p, ~, ~] = ranksum(selected_rates_no_outliers, other_rates_no_outliers, 'tail', 'right');
        disp([title_text, ' - Wilcoxon rank-sum rates p-value: ', num2str(p)]);
    end

    % Display statistics
    disp([title_text, ' - Selected Rates - Mean: ', num2str(mean(selected_rates_no_outliers)), ...
        ', Std: ', num2str(std(selected_rates_no_outliers)), ', Median: ', num2str(median(selected_rates_no_outliers))]);
    disp([title_text, ' - Other Rates - Mean: ', num2str(mean(other_rates_no_outliers)), ...
        ', Std: ', num2str(std(other_rates_no_outliers)), ', Median: ', num2str(median(other_rates_no_outliers))]);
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

function sampleState = build_sample_state_vector_epochsplit(TrackingTime, start_end_rest, start_end_sac, start_end_mov, start_end_fix)

    isRest = intervals_to_mask_epochsplit(TrackingTime, start_end_rest);
    isSacc = intervals_to_mask_epochsplit(TrackingTime, start_end_sac);
    isMov  = intervals_to_mask_epochsplit(TrackingTime, start_end_mov);
    isFix  = intervals_to_mask_epochsplit(TrackingTime, start_end_fix);

    sampleState = nan(size(TrackingTime));

    sampleState(isRest & isFix)  = 1; % Stationary Body / Stationary Head
    sampleState(isRest & isSacc) = 2; % Stationary Body / Moving Head
    sampleState(isMov  & isFix)  = 3; % Moving Body / Stationary Head
    sampleState(isMov  & isSacc) = 4; % Moving Body / Moving Head
end

function mask = intervals_to_mask_epochsplit(TrackingTime, intervals)
    mask = false(size(TrackingTime));
    if isempty(intervals)
        return;
    end

    for i = 1:size(intervals,1)
        mask = mask | (TrackingTime >= intervals(i,1) & TrackingTime <= intervals(i,2));
    end
end

function swrState = classify_swr_state_from_samples_epochsplit(sampleState, idx1, idx2)

    idx1 = max(1, idx1);
    idx2 = min(length(sampleState), idx2);

    seg = sampleState(idx1:idx2);
    seg = seg(~isnan(seg));

    if isempty(seg)
        swrState = NaN;
        return;
    end

    swrState = mode(seg);
end

function swrState = classify_swr_state_epochsplit(swrStart, swrEnd, start_end_rest, start_end_sac, start_end_mov, start_end_fix)
    timeInRestFix = 0;
    timeInRestSacc = 0;
    timeInMoveFix = 0;
    timeInMoveSacc = 0;

    for i = 1:size(start_end_rest, 1)
        for j = 1:size(start_end_fix, 1)
            overlap = max(0, min(start_end_rest(i,2), start_end_fix(j,2)) - max(start_end_rest(i,1), start_end_fix(j,1)));
            overlapSWR = max(0, min(swrEnd, start_end_rest(i,2)) - max(swrStart, start_end_rest(i,1)));
            if overlap > 0 && overlapSWR > 0
                timeInRestFix = timeInRestFix + min(overlap, overlapSWR);
            end
        end
    end

    for i = 1:size(start_end_rest, 1)
        for j = 1:size(start_end_sac, 1)
            overlap = max(0, min(start_end_rest(i,2), start_end_sac(j,2)) - max(start_end_rest(i,1), start_end_sac(j,1)));
            overlapSWR = max(0, min(swrEnd, start_end_rest(i,2)) - max(swrStart, start_end_rest(i,1)));
            if overlap > 0 && overlapSWR > 0
                timeInRestSacc = timeInRestSacc + min(overlap, overlapSWR);
            end
        end
    end

    for i = 1:size(start_end_mov, 1)
        for j = 1:size(start_end_fix, 1)
            overlap = max(0, min(start_end_mov(i,2), start_end_fix(j,2)) - max(start_end_mov(i,1), start_end_fix(j,1)));
            overlapSWR = max(0, min(swrEnd, start_end_mov(i,2)) - max(swrStart, start_end_mov(i,1)));
            if overlap > 0 && overlapSWR > 0
                timeInMoveFix = timeInMoveFix + min(overlap, overlapSWR);
            end
        end
    end

    for i = 1:size(start_end_mov, 1)
        for j = 1:size(start_end_sac, 1)
            overlap = max(0, min(start_end_mov(i,2), start_end_sac(j,2)) - max(start_end_mov(i,1), start_end_sac(j,1)));
            overlapSWR = max(0, min(swrEnd, start_end_mov(i,2)) - max(swrStart, start_end_mov(i,1)));
            if overlap > 0 && overlapSWR > 0
                timeInMoveSacc = timeInMoveSacc + min(overlap, overlapSWR);
            end
        end
    end

    [maxTime, swrState] = max([timeInRestFix, timeInRestSacc, timeInMoveFix, timeInMoveSacc]);
    if maxTime <= 0
        swrState = NaN;
    end
end

function plot_swr_states_in_maze_epochsplit(statePoints, centers, stateColors, plotTitleText)
    stateNames = {'State 1', 'State 2', 'State 3', 'State 4'};
    figure();
    gym();
    hold on;
    for stateIdx = 1:4
        pts = statePoints{stateIdx};
        if ~isempty(pts)
            plot3(pts(:,1), pts(:,2), pts(:,3), '.', 'Color', stateColors(stateIdx,:), 'MarkerSize', 12);
        end
    end
    % for i = 1:size(centers,1)
    %     text(centers(i, 1), centers(i, 2), centers(i, 3), num2str(i), 'FontSize', 10, 'HorizontalAlignment', 'center');
    % end
    title(plotTitleText);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    legend(stateNames, 'Location', 'bestoutside');
    hold off;
end

function annotate_significant_pairs_epochsplit(ax, significant_pairwise, showIndependent)
    if isempty(significant_pairwise)
        return;
    end

    labelMap = containers.Map( ...
        {'Both - Reward','Both - Other','View Only - Reward','View Only - Other','Body Only - Reward','Body Only - Other', ...
         'View-Reward','View-Other','Body-Reward','Body-Other','View - Reward','View - Other','Body - Reward','Body - Other'}, ...
        [1,2,3,4,5,6,7,8,9,10,7,8,9,10]);

    ylim_curr = ylim(ax);
    yBase = ylim_curr(2) * 0.4;
    yStep = (ylim_curr(2) - ylim_curr(1)) * 0.05;
    lineCount = 0;

    for k = 1:height(significant_pairwise)
        g1 = char(significant_pairwise.Group1(k));
        g2 = char(significant_pairwise.Group2(k));
        p = significant_pairwise.pValue(k);

        if ~(isKey(labelMap, g1) && isKey(labelMap, g2))
            continue;
        end

        x1 = labelMap(g1);
        x2 = labelMap(g2);

        if ~showIndependent && (x1 > 6 || x2 > 6)
            continue;
        end

        lineCount = lineCount + 1;
        y = yBase + (lineCount-1) * yStep;

        plot(ax, [x1 x1 x2 x2], [y-0.01 y y y-0.01], 'k-', 'LineWidth', 1.25);

        pText = regexprep(sprintf('p = %.2e', p), 'e([+-])0+(\d+)$', 'e$1$2');
        
        text(ax, mean([x1 x2]), y + 0.002, pText, ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', ...
            'FontSize', 12, ...
            'Color', 'k');
    end

    if lineCount > 0
        ylim(ax, [ylim_curr(1), max(ylim_curr(2), yBase + lineCount*yStep + 0.03)]);
    end
end
function out = ternary_epochsplit(cond, a, b)
    if cond
        out = a;
    else
        out = b;
    end
end
function A = force_Nx2_empty_ok(A)
    if isempty(A)
        A = zeros(0,2);
        return;
    end

    % If returned as 2xN instead of Nx2, transpose it
    if size(A,2) ~= 2 && size(A,1) == 2
        A = A.';
    end

    % If still malformed and empty, standardize it
    if isempty(A)
        A = zeros(0,2);
        return;
    end

    if size(A,2) ~= 2
        error('Epoch interval array must be Nx2 or 2xN.');
    end
end