%% FAST FULL-SESSION BODY LOCATION + HEAD DIRECTION MAPS
% SECOND FLOOR ONLY VERSION
%
% Body rest vs body movement only.
% Pink   = Body Rest
% Black  = Body Movement
% Yellow = spatial overlap
%
% This script is self-contained for plotting the second floor only.
% It includes its own local maze drawing function.
%
% REQUIRED external inputs/functions already existing in your environment:
%   trackingFiles
%   trackingPaths
%   movrestepoch
%   Head_Orientation_No_floors
%
% Optional epoch split file:
%   recording_notes.xlsx
%
% Carlos version: second floor only (middle usable floor, ignoring base floor)

clearvars -except trackingFiles trackingPaths
clc;

%% -----------------------------
% User settings
% ------------------------------
epochInfoPath   = swr_path('recording_notes.xlsx');
splitMode       = 'all';   % 'foraging', 'sequence', 'memory', or 'all'
outputDir       = fullfile(pwd, 'FullSession_BodyRestMove_HeadDirection_Maps_SecondFloorOnly');

% Parallel options
useParallel = true;
numWorkers  = [];   % [] = let MATLAB choose

% Colors
restColor    = [1 0.4 0.7];     % pink
moveColor    = [0 0 0];         % black
overlapColor = [1 1 0];         % yellow

% Plot order for pink/black only
% Options:
%   'pink_first'  = rest/pink plotted first, movement/black plotted second
%   'black_first' = movement/black plotted first, rest/pink plotted second
plotOrder = 'pink_first';

makePooledFigures = true;
leaveFiguresOpen  = true;

% For pooled figures, optionally subsample to keep plotting lighter
maxPtsPerClassPooled = 300000000;

% Transparency for pooled rest/move maps
alphaTransparent = 1;

% Spatial bin size for overlap detection
overlapBinSize = 0.001;

% Scatter sizes
scatterSizeTransparent = 0.8;
scatterSizeOverlap     = 0.8;

% Optional session skips
sessionsToSkip = [];   % e.g. [35]

exportDPI = 600;

% ------------------------------
% SECOND FLOOR ONLY SETTINGS
% ------------------------------
plotSecondFloorOnly = true;

% Base floor is ignored. The three usable floor heights are:
floorZCenters = [0.2 0.605 1.006];

% "Second floor" means the middle usable level
selectedFloorIndex = 2;
selectedFloorZ     = floorZCenters(selectedFloorIndex);

% Keep only the vertical space from the 2nd floor up to just below the 3rd floor
selectedFloorZLower = floorZCenters(selectedFloorIndex);
selectedFloorZUpper = floorZCenters(selectedFloorIndex + 1);

fprintf('Second floor only enabled.\n');
fprintf('Keeping points with %.4f <= Z < %.4f\n', ...
    selectedFloorZLower, selectedFloorZUpper);

if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

if ~exist('trackingFiles', 'var') || ~exist('trackingPaths', 'var')
    error(['trackingFiles and trackingPaths must already exist in the workspace ', ...
           'before running this script.']);
end

%% -----------------------------
% Build analysis units
% ------------------------------
analysisUnits = build_tracking_analysis_units_with_epoch_split( ...
    trackingFiles, trackingPaths, epochInfoPath, splitMode);

% Drop skipped sessions before processing
keepMask = true(numel(analysisUnits), 1);
for k = 1:numel(analysisUnits)
    keepMask(k) = ~ismember(analysisUnits(k).originalIndex, sessionsToSkip);
end
analysisUnits = analysisUnits(keepMask);

fprintf('Total analysis units to process: %d\n', numel(analysisUnits));

%% -----------------------------
% Start parallel pool if available
% ------------------------------
useParallelNow = false;

if useParallel
    try
        if license('test', 'Distrib_Computing_Toolbox')
            pool = gcp('nocreate');

            if isempty(pool)
                if isempty(numWorkers)
                    parpool;
                else
                    parpool(numWorkers);
                end
            elseif ~isempty(numWorkers) && pool.NumWorkers ~= numWorkers
                delete(pool);
                parpool(numWorkers);
            end

            useParallelNow = true;
        end
    catch ME
        warning('Parallel pool could not be started. Falling back to serial.');
        fprintf('Parallel warning: %s\n', ME.message);
        useParallelNow = false;
    end
end

fprintf('Parallel enabled: %d\n', useParallelNow);

%% -----------------------------
% Session processing
% ------------------------------
nUnits = numel(analysisUnits);
results = cell(nUnits, 1);

if useParallelNow
    parfor ii = 1:nUnits
        results{ii} = process_single_unit_body_rest_move(analysisUnits(ii));
    end
else
    for ii = 1:nUnits
        fprintf('Processing unit %d / %d: %s | %s\n', ...
            ii, nUnits, analysisUnits(ii).trackingFile, analysisUnits(ii).epochLabel);
        results{ii} = process_single_unit_body_rest_move(analysisUnits(ii));
    end
end

% Keep only successful results
isGood = false(nUnits, 1);
for ii = 1:nUnits
    isGood(ii) = ~isempty(results{ii}) && isfield(results{ii}, 'ok') && results{ii}.ok;
end

results = results(isGood);

fprintf('Successful analysis units: %d / %d\n', numel(results), nUnits);

if isempty(results)
    error('No valid sessions were processed.');
end

%% -----------------------------
% Aggregate pooled outputs
% ------------------------------
all_body_rest = vertcat_nonempty_epochsplit(cellfun(@(r) r.bodyRest, results, 'UniformOutput', false));
all_body_move = vertcat_nonempty_epochsplit(cellfun(@(r) r.bodyMove, results, 'UniformOutput', false));

all_headgaze_rest = vertcat_nonempty_epochsplit(cellfun(@(r) r.headRest, results, 'UniformOutput', false));
all_headgaze_move = vertcat_nonempty_epochsplit(cellfun(@(r) r.headMove, results, 'UniformOutput', false));

countsCell = cellfun(@(r) r.counts, results, 'UniformOutput', false);
countsMat  = vertcat(countsCell{:});
all_counts = sum(countsMat, 1);

fprintf('\n=====================================================\n');
fprintf('Full-session body rest/move mapping complete.\n');
fprintf('Body rest samples:          %d\n', size(all_body_rest, 1));
fprintf('Body movement samples:      %d\n', size(all_body_move, 1));
fprintf('Head-view body rest:        %d\n', size(all_headgaze_rest, 1));
fprintf('Head-view body movement:    %d\n', size(all_headgaze_move, 1));
fprintf('Unclassified samples:       %d\n', all_counts(1));
fprintf('Classified body rest:       %d\n', all_counts(2));
fprintf('Classified body movement:   %d\n', all_counts(3));
fprintf('=====================================================\n\n');

%% -----------------------------
% Pooled figures
% ------------------------------
if makePooledFigures

    pooled_rest      = subsample_xyz_epochsplit(all_body_rest,      maxPtsPerClassPooled);
    pooled_move      = subsample_xyz_epochsplit(all_body_move,      maxPtsPerClassPooled);
    pooled_head_rest = subsample_xyz_epochsplit(all_headgaze_rest,  maxPtsPerClassPooled);
    pooled_head_move = subsample_xyz_epochsplit(all_headgaze_move,  maxPtsPerClassPooled);

    % Keep only second floor
    if plotSecondFloorOnly
        pooled_rest      = keep_points_in_z_range_epochsplit(pooled_rest,      selectedFloorZLower, selectedFloorZUpper);
        pooled_move      = keep_points_in_z_range_epochsplit(pooled_move,      selectedFloorZLower, selectedFloorZUpper);
        pooled_head_rest = keep_points_in_z_range_epochsplit(pooled_head_rest, selectedFloorZLower, selectedFloorZUpper);
        pooled_head_move = keep_points_in_z_range_epochsplit(pooled_head_move, selectedFloorZLower, selectedFloorZUpper);

        fprintf('\nSecond-floor filtered pooled counts:\n');
        fprintf('Body rest points:      %d\n', size(pooled_rest, 1));
        fprintf('Body movement points:  %d\n', size(pooled_move, 1));
        fprintf('Head rest points:      %d\n', size(pooled_head_rest, 1));
        fprintf('Head movement points:  %d\n\n', size(pooled_head_move, 1));
    end

    %% -------------------------------------------------
    % 1) Body position — pink only
    %% -------------------------------------------------
    fig_body_rest = figure('Units','normalized','OuterPosition',[0 0 1 1], 'Color','none');
    draw_second_floor_maze(selectedFloorZ);
    ax = gca;
    set(ax, 'Color', 'none');
    hold on;

    plot_one_class(pooled_rest, restColor, scatterSizeTransparent, alphaTransparent);

    zlim([selectedFloorZLower selectedFloorZUpper]);
    title(sprintf('Pooled Body Position: Body Rest Only (Pink) | Second Floor Only [%s]', splitMode));
    xlabel('X'); ylabel('Y'); zlabel('Z');
    hold off;
    drawnow;

    exportgraphics(fig_body_rest, ...
        fullfile(outputDir, 'Pooled_Body_RestOnly_Pink_SecondFloorOnly.png'), ...
        'BackgroundColor', 'none', 'Resolution', exportDPI);

    if ~leaveFiguresOpen
        close(fig_body_rest);
    end

    %% -------------------------------------------------
    % 2) Body position — black only
    %% -------------------------------------------------
    fig_body_move = figure('Units','normalized','OuterPosition',[0 0 1 1], 'Color','none');
    draw_second_floor_maze(selectedFloorZ);
    ax = gca;
    set(ax, 'Color', 'none');
    hold on;

    plot_one_class(pooled_move, moveColor, scatterSizeTransparent, alphaTransparent);

    zlim([selectedFloorZLower selectedFloorZUpper]);
    title(sprintf('Pooled Body Position: Body Movement Only (Black) | Second Floor Only [%s]', splitMode));
    xlabel('X'); ylabel('Y'); zlabel('Z');
    hold off;
    drawnow;

    exportgraphics(fig_body_move, ...
        fullfile(outputDir, 'Pooled_Body_MoveOnly_Black_SecondFloorOnly.png'), ...
        'BackgroundColor', 'none', 'Resolution', exportDPI);

    if ~leaveFiguresOpen
        close(fig_body_move);
    end

    %% -------------------------------------------------
    % 3) Head direction/view — pink only
    %% -------------------------------------------------
    fig_head_rest = figure('Units','normalized','OuterPosition',[0 0 1 1], 'Color','none');
    draw_second_floor_maze(selectedFloorZ);
    ax = gca;
    set(ax, 'Color', 'none');
    hold on;

    plot_one_class(pooled_head_rest, restColor, scatterSizeTransparent, alphaTransparent);

    zlim([selectedFloorZLower selectedFloorZUpper]);
    title(sprintf('Pooled Head Direction/View: Body Rest Only (Pink) | Second Floor Only [%s]', splitMode));
    xlabel('X'); ylabel('Y'); zlabel('Z');
    hold off;
    drawnow;

    exportgraphics(fig_head_rest, ...
        fullfile(outputDir, 'Pooled_HeadView_RestOnly_Pink_SecondFloorOnly.png'), ...
        'BackgroundColor', 'none', 'Resolution', exportDPI);

    if ~leaveFiguresOpen
        close(fig_head_rest);
    end

    %% -------------------------------------------------
    % 4) Head direction/view — black only
    %% -------------------------------------------------
    fig_head_move = figure('Units','normalized','OuterPosition',[0 0 1 1], 'Color','none');
    draw_second_floor_maze(selectedFloorZ);
    ax = gca;
    set(ax, 'Color', 'none');
    hold on;

    plot_one_class(pooled_head_move, moveColor, scatterSizeTransparent, alphaTransparent);

    zlim([selectedFloorZLower selectedFloorZUpper]);
    title(sprintf('Pooled Head Direction/View: Body Movement Only (Black) | Second Floor Only [%s]', splitMode));
    xlabel('X'); ylabel('Y'); zlabel('Z');
    hold off;
    drawnow;

    exportgraphics(fig_head_move, ...
        fullfile(outputDir, 'Pooled_HeadView_MoveOnly_Black_SecondFloorOnly.png'), ...
        'BackgroundColor', 'none', 'Resolution', exportDPI);

    if ~leaveFiguresOpen
        close(fig_head_move);
    end

    % %% -------------------------------------------------
    % % 5) Pooled body overlap map
    % %% -------------------------------------------------
    % [bodyRestOnlyPts, bodyMoveOnlyPts, bodyOverlapPts] = classify_overlap_points_epochsplit( ...
    %     pooled_rest, pooled_move, overlapBinSize);
    % 
    % fig_body_overlap = figure('Units','normalized','OuterPosition',[0 0 1 1], 'Color','none');
    % draw_second_floor_maze(selectedFloorZ);
    % ax = gca;
    % set(ax, 'Color', 'none');
    % hold on;
    % 
    % plot_rest_move_overlap_ordered( ...
    %     bodyRestOnlyPts, bodyMoveOnlyPts, bodyOverlapPts, ...
    %     restColor, moveColor, overlapColor, ...
    %     scatterSizeOverlap, alphaTransparent, ...
    %     plotOrder);
    % 
    % zlim([selectedFloorZLower selectedFloorZUpper]);
    % title(sprintf('Pooled Body Overlap Map: Second Floor Only | Rest Only Pink, Move Only Black, Overlap Yellow [%s]', splitMode));
    % xlabel('X'); ylabel('Y'); zlabel('Z');
    % hold off;
    % drawnow;
    % 
    % exportgraphics(fig_body_overlap, ...
    %     fullfile(outputDir, 'Pooled_Body_OverlapMap_SecondFloorOnly.png'), ...
    %     'BackgroundColor', 'none', 'Resolution', exportDPI);
    % 
    % if ~leaveFiguresOpen
    %     close(fig_body_overlap);
    % end
    % 
    % %% -------------------------------------------------
    % % 6) Pooled head-view overlap map
    % %% -------------------------------------------------
    % [headRestOnlyPts, headMoveOnlyPts, headOverlapPts] = classify_overlap_points_epochsplit( ...
    %     pooled_head_rest, pooled_head_move, overlapBinSize);
    % 
    % fig_head_overlap = figure('Units','normalized','OuterPosition',[0 0 1 1], 'Color','none');
    % draw_second_floor_maze(selectedFloorZ);
    % ax = gca;
    % set(ax, 'Color', 'none');
    % hold on;
    % 
    % plot_rest_move_overlap_ordered( ...
    %     headRestOnlyPts, headMoveOnlyPts, headOverlapPts, ...
    %     restColor, moveColor, overlapColor, ...
    %     scatterSizeOverlap, alphaTransparent, ...
    %     plotOrder);
    % 
    % zlim([selectedFloorZLower selectedFloorZUpper]);
    % title(sprintf('Pooled Head-View Overlap Map: Second Floor Only | Rest Only Pink, Move Only Black, Overlap Yellow [%s]', splitMode));
    % xlabel('X'); ylabel('Y'); zlabel('Z');
    % hold off;
    % drawnow;
    % 
    % exportgraphics(fig_head_overlap, ...
    %     fullfile(outputDir, 'Pooled_HeadView_OverlapMap_SecondFloorOnly.png'), ...
    %     'BackgroundColor', 'none', 'Resolution', exportDPI);
    % 
    % if ~leaveFiguresOpen
    %     close(fig_head_overlap);
    % end

    %% -------------------------------------------------
    % Legends
    %% -------------------------------------------------
    fig_leg1 = figure('Units','normalized','OuterPosition',[0.35 0.35 0.24 0.16], 'Color','w');
    ax_leg1 = axes(fig_leg1);
    hold(ax_leg1, 'on');

    h1 = plot(ax_leg1, nan, nan, 'o', 'Color', restColor, 'MarkerFaceColor', restColor, 'MarkerSize', 8);
    h2 = plot(ax_leg1, nan, nan, 'o', 'Color', moveColor, 'MarkerFaceColor', moveColor, 'MarkerSize', 8);

    legend(ax_leg1, [h1 h2], {'Body Rest', 'Body Movement'}, ...
        'Location', 'northwest', 'Box', 'off', 'FontSize', 12);

    axis(ax_leg1, 'off');
    drawnow;

    exportgraphics(fig_leg1, ...
        fullfile(outputDir, 'Legend_RestVsMove.png'), ...
        'Resolution', exportDPI);

    close(fig_leg1);

    fig_leg2 = figure('Units','normalized','OuterPosition',[0.35 0.35 0.32 0.18], 'Color','w');
    ax_leg2 = axes(fig_leg2);
    hold(ax_leg2, 'on');

    h1 = plot(ax_leg2, nan, nan, 'o', 'Color', restColor, 'MarkerFaceColor', restColor, 'MarkerSize', 8);
    h2 = plot(ax_leg2, nan, nan, 'o', 'Color', moveColor, 'MarkerFaceColor', moveColor, 'MarkerSize', 8);
    h3 = plot(ax_leg2, nan, nan, 'o', 'Color', overlapColor, 'MarkerFaceColor', overlapColor, 'MarkerSize', 8);

    legend(ax_leg2, [h1 h2 h3], ...
        {'Rest Only', 'Movement Only', 'Overlap'}, ...
        'Location', 'northwest', 'Box', 'off', 'FontSize', 12);

    axis(ax_leg2, 'off');
    drawnow;

    exportgraphics(fig_leg2, ...
        fullfile(outputDir, 'Legend_RestMoveOverlap.png'), ...
        'Resolution', exportDPI);

    close(fig_leg2);
end
%% =========================================================
% Worker/session processing
% =========================================================
function result = process_single_unit_body_rest_move(currentUnit)

    result = struct( ...
        'ok', false, ...
        'bodyRest', zeros(0,3), ...
        'bodyMove', zeros(0,3), ...
        'headRest', zeros(0,3), ...
        'headMove', zeros(0,3), ...
        'counts', [0 0 0], ...
        'taskBucket', 'foraging');

    try
        if exist(currentUnit.trackingFullPath, 'file') ~= 2
            return;
        end

        S = load(currentUnit.trackingFullPath, 'TrackingData');

        if ~isfield(S, 'TrackingData') || isempty(S.TrackingData)
            return;
        end

        TrackingData = S.TrackingData;

        if ~isfield(TrackingData, 'neural_time') || isempty(TrackingData.neural_time)
            return;
        end

        if ~all(isfield(TrackingData, {'XPosition','YPosition','ZPosition'}))
            return;
        end

        epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, TrackingData.neural_time);
        epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd, TrackingData.neural_time);

        epochMask = TrackingData.neural_time >= epochStart & TrackingData.neural_time <= epochEnd;
        TrackingTime = TrackingData.neural_time(epochMask);

        if numel(TrackingTime) < 3
            return;
        end

        bodyPos_full = [TrackingData.XPosition, TrackingData.YPosition, TrackingData.ZPosition];
        bodyPos = bodyPos_full(epochMask, :);

        if isempty(bodyPos) || size(bodyPos,1) ~= numel(TrackingTime)
            return;
        end

        try
            headGaze_full = Head_Orientation_No_floors(TrackingData);
        catch
            headGaze_full = nan(size(bodyPos_full,1), 3);
        end

        if isempty(headGaze_full) || size(headGaze_full,1) ~= size(bodyPos_full,1)
            headGaze_full = nan(size(bodyPos_full,1), 3);
        end

        headGaze = headGaze_full(epochMask, :);

        [~, ~, start_end_mov, ~, start_end_rest, ~, ~, ~] = movrestepoch(TrackingData);

        [start_end_mov,  ~] = epochsToTime(start_end_mov,  TrackingData.neural_time);
        [start_end_rest, ~] = epochsToTime(start_end_rest, TrackingData.neural_time);

        start_end_mov  = clip_intervals_to_epoch_epochsplit(start_end_mov,  epochStart, epochEnd);
        start_end_rest = clip_intervals_to_epoch_epochsplit(start_end_rest, epochStart, epochEnd);

        isRest = intervals_to_mask_epochsplit(TrackingTime, start_end_rest);
        isMove = intervals_to_mask_epochsplit(TrackingTime, start_end_mov);

        % If rest and movement overlap, movement wins
        overlapMask = isRest & isMove;
        isRest(overlapMask) = false;

        validBody = all(isfinite(bodyPos), 2);
        validHead = all(isfinite(headGaze), 2);

        classifiedRestBody = validBody & isRest;
        classifiedMoveBody = validBody & isMove;

        classifiedHeadRest = validHead & isRest;
        classifiedHeadMove = validHead & isMove;

        result.bodyRest = bodyPos(classifiedRestBody, :);
        result.bodyMove = bodyPos(classifiedMoveBody, :);

        result.headRest = headGaze(classifiedHeadRest, :);
        result.headMove = headGaze(classifiedHeadMove, :);

        unclassified = validBody & ~isRest & ~isMove;

        result.counts = [sum(unclassified), sum(classifiedRestBody), sum(classifiedMoveBody)];
        result.taskBucket = infer_task_bucket_epochsplit(currentUnit);
        result.ok = true;

    catch ME
        fprintf('Failed unit: %s | %s\n', currentUnit.trackingFile, ME.message);
        result.ok = false;
    end
end

%% =========================================================
% Plotting helpers
% =========================================================
function plot_rest_move_points_ordered(restPts, movePts, restColor, moveColor, scatterSize, alphaVal, plotOrder)

    switch lower(plotOrder)
        case 'black_first'
            plot_one_class(movePts, moveColor, scatterSize, alphaVal);
            plot_one_class(restPts, restColor, scatterSize, alphaVal);

        case 'pink_first'
            plot_one_class(restPts, restColor, scatterSize, alphaVal);
            plot_one_class(movePts, moveColor, scatterSize, alphaVal);

        otherwise
            warning('Unknown plotOrder "%s". Using pink_first.', plotOrder);
            plot_one_class(restPts, restColor, scatterSize, alphaVal);
            plot_one_class(movePts, moveColor, scatterSize, alphaVal);
    end
end

function plot_rest_move_overlap_ordered(restOnlyPts, moveOnlyPts, overlapPts, restColor, moveColor, overlapColor, scatterSize, alphaVal, plotOrder)

    switch lower(plotOrder)
        case 'black_first'
            plot_one_class(moveOnlyPts, moveColor, scatterSize, alphaVal);
            plot_one_class(restOnlyPts, restColor, scatterSize, alphaVal);

        case 'pink_first'
            plot_one_class(restOnlyPts, restColor, scatterSize, alphaVal);
            plot_one_class(moveOnlyPts, moveColor, scatterSize, alphaVal);

        otherwise
            warning('Unknown plotOrder "%s". Using pink_first.', plotOrder);
            plot_one_class(restOnlyPts, restColor, scatterSize, alphaVal);
            plot_one_class(moveOnlyPts, moveColor, scatterSize, alphaVal);
    end

    plot_one_class(overlapPts, overlapColor, scatterSize, alphaVal);
end

function plot_one_class(pts, colorVal, scatterSize, alphaVal)
    if isempty(pts)
        return;
    end

    scatter3(pts(:,1), pts(:,2), pts(:,3), ...
        scatterSize, colorVal, 'filled', ...
        'MarkerFaceAlpha', alphaVal, ...
        'MarkerEdgeAlpha', alphaVal);
end

%% =========================================================
% SECOND FLOOR MAZE DRAWER
% =========================================================
function draw_second_floor_maze(secondFloorZ)

    gym = struct;
    gym.vertices = ...
      [0                   0    secondFloorZ;
       0                1.17    secondFloorZ;
       0.60000002384185791 1.17 secondFloorZ;
       0.60000002384185791 0    secondFloorZ];

    gym.faces = [1 2 3 4];

    patch(gym, ...
         'EdgeColor', 'k', ...
         'FaceAlpha', 0, ...
         'FaceColor', [0.1 0.1 0.6], ...
         'AmbientStrength', 0.1, ...
         'LineWidth', 2);

    camlight('right');
    material('default');
    axis('image');
    view([50 22]);
    hold on;

    % Reward circles on this floor only
    xCenter = [0.45 0.15 0.45 0.15];
    yCenter = [0.3862 0.3862 0.758 0.758];

    theta  = 0:0.01:2*pi;
    radius = 0.125;
    z      = secondFloorZ * ones(size(theta));

    for i = 1:4
        x = radius * cos(theta) + xCenter(i);
        y = radius * sin(theta) + yCenter(i);
        plot3(x, y, z, 'k', 'LineWidth', 1.5);
    end

    set(gca, 'visible', 'off');
end

%% =========================================================
% Helper functions
% =========================================================
function ptsOut = keep_points_in_z_range_epochsplit(ptsIn, zLower, zUpper)

    if isempty(ptsIn)
        ptsOut = zeros(0,3);
        return;
    end

    validMask = all(isfinite(ptsIn), 2);
    zMask = ptsIn(:,3) >= zLower & ptsIn(:,3) < zUpper;

    ptsOut = ptsIn(validMask & zMask, :);
end

function ptsOut = vertcat_nonempty_epochsplit(cellPts)

    if isempty(cellPts)
        ptsOut = zeros(0,3);
        return;
    end

    nonEmpty = ~cellfun(@isempty, cellPts);

    if ~any(nonEmpty)
        ptsOut = zeros(0,3);
        return;
    end

    ptsOut = vertcat(cellPts{nonEmpty});
end

function pts = subsample_xyz_epochsplit(pts, maxPts)

    if isempty(pts)
        return;
    end

    keep = all(isfinite(pts), 2);
    pts = pts(keep, :);

    if size(pts,1) <= maxPts
        return;
    end

    idx = randperm(size(pts,1), maxPts);
    pts = pts(idx, :);
end

function [restOnlyPts, moveOnlyPts, overlapPts] = classify_overlap_points_epochsplit(restPts, movePts, binSize)

    if isempty(restPts)
        restOnlyPts = zeros(0,3);
        moveOnlyPts = movePts;
        overlapPts  = zeros(0,3);
        return;
    end

    if isempty(movePts)
        restOnlyPts = restPts;
        moveOnlyPts = zeros(0,3);
        overlapPts  = zeros(0,3);
        return;
    end

    restBins = make_spatial_bins_epochsplit(restPts, binSize);
    moveBins = make_spatial_bins_epochsplit(movePts, binSize);

    sharedBins = intersect(restBins, moveBins, 'rows', 'stable');

    isRestOverlap = ismember(restBins, sharedBins, 'rows');
    isMoveOverlap = ismember(moveBins, sharedBins, 'rows');

    restOnlyPts = restPts(~isRestOverlap, :);
    moveOnlyPts = movePts(~isMoveOverlap, :);

    overlapPts = [restPts(isRestOverlap, :); movePts(isMoveOverlap, :)];
end

function bins = make_spatial_bins_epochsplit(pts, binSize)
    pts = double(pts);
    bins = floor(pts ./ binSize);
end

function taskBucket = infer_task_bucket_epochsplit(currentUnit)

    s = lower([char(string(currentUnit.epochLabel)) ' ' ...
               char(string(currentUnit.trackingFile)) ' ' ...
               char(string(currentUnit.trackingPath))]);

    if contains(s, 'foraging')
        taskBucket = 'foraging';
    elseif contains(s, 'memory') || contains(s, 'sequence') || contains(s, 'seq')
        taskBucket = 'memory';
    else
        taskBucket = 'foraging';
    end
end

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

            otherwise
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