%% ============================================================
% BODY TRACE IN MAZE COLORED BY NORMALIZED LOCAL SWR RATE
% DIRECT-ROW VERSION: loads ONLY the specified examples
%
% CURRENT EXAMPLES:
%   - Foraging row = 20
%   - Sequence row = 49
%
% CHANGES IN THIS VERSION:
%   - independent normalization for each example
%   - hot colormap
%   - semi-transparent colored trace segments
%   - optional thin gray underlay for visibility
%
% REQUIRED:
%   Workspace variables:
%       swrFiles, swrPath, trackingFiles, trackingPaths
%   Static file:
%       recording_notes.xlsx
%   External plotting function:
%       gym
%% ============================================================

% clear; clc; close all;

%% ---------------- USER SETTINGS ----------------
outputDir_maps = fullfile(pwd, 'trace_rate_exports_transparent');
if ~exist(outputDir_maps, 'dir')
    mkdir(outputDir_maps);
end

epochInfoPath = swr_path('recording_notes.xlsx');

% DIRECT ROW SELECTION
foragingRow = 20;
memoryRow   = 49;   % sequence / memory example

seqRanges      = [11 16; 25 49];
lateSplitRange = [25 49];

% 3D binning for local rate
nXBins         = 35;
nYBins         = 20;
nZBins         = 35;
minOccupancy_s = 0.10;   % bins with less than this occupancy become NaN

% plotting / export
lineWidthTrace    = 2.0;
traceAlpha        = 0.3;   % transparency for colored trace
plotGreyUnderlay  = false;
greyTraceColor    = [0.35 0.35 0.35];
greyTraceWidth    = 0.35;

showEventCenters  = true;
eventMarkerSize   = 10;
eventMarkerColor  = [0 0 0];
eventMarkerAlpha  = 0.22;

exportDPI         = 600;
leaveFigureOpen   = true;

% normalization mode:
%   'shared'      = both figures use the same 0-1 normalization max
%   'independent' = each figure normalized to its own max
normalizeMode = 'independent';

% colormap
traceColormap = hot(256);

%% ---------------- BASIC CHECKS ----------------
requiredVars = {'swrFiles','swrPath','trackingFiles','trackingPaths'};
for iVar = 1:numel(requiredVars)
    if ~evalin('base', sprintf('exist(''%s'',''var'')', requiredVars{iVar}))
        error('Required variable "%s" is missing from the workspace.', requiredVars{iVar});
    end
end

swrFiles      = evalin('base', 'swrFiles');
swrPath       = evalin('base', 'swrPath');
trackingFiles = evalin('base', 'trackingFiles');
trackingPaths = evalin('base', 'trackingPaths');

if ischar(swrFiles),      swrFiles = {swrFiles}; end
if ischar(trackingFiles), trackingFiles = {trackingFiles}; end

if numel(swrFiles) ~= numel(trackingFiles) || numel(swrFiles) ~= numel(trackingPaths)
    error('swrFiles, trackingFiles, and trackingPaths must have the same length.');
end

nSessions = numel(swrFiles);
seqRanges(:,2)      = min(seqRanges(:,2), nSessions);
lateSplitRange(:,2) = min(lateSplitRange(:,2), nSessions);

assert(foragingRow >= 1 && foragingRow <= nSessions, 'foragingRow is out of bounds.');
assert(memoryRow   >= 1 && memoryRow   <= nSessions, 'memoryRow is out of bounds.');

fprintf('Loaded sessions: %d\n', nSessions);
fprintf('Foraging example row: %d\n', foragingRow);
fprintf('Sequence example row: %d\n', memoryRow);

%% ---------------- LOAD EPOCH METADATA ONCE ----------------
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

%% ---------------- RESOLVE THE TWO SELECTED UNITS ----------------
foragingUnit = make_selected_unit_from_row( ...
    foragingRow, 'Foraging', ...
    swrFiles, swrPath, trackingFiles, trackingPaths, ...
    epochMeta, seqRanges, lateSplitRange);

memoryUnit = make_selected_unit_from_row( ...
    memoryRow, 'Memory Alternation', ...
    swrFiles, swrPath, trackingFiles, trackingPaths, ...
    epochMeta, seqRanges, lateSplitRange);

fprintf('\n===== Selected Units =====\n');
fprintf('FORAGING: row %d | session %s | %s\n', ...
    foragingUnit.originalSessionIndex, foragingUnit.sessionID, foragingUnit.epochLabel);
fprintf('SEQUENCE: row %d | session %s | %s\n', ...
    memoryUnit.originalSessionIndex, memoryUnit.sessionID, memoryUnit.epochLabel);

%% ---------------- COUNT EVENTS FOR THE TWO UNITS ----------------
[eventCountF, epochDurF] = count_valid_swr_events_in_unit(foragingUnit);
[eventCountM, epochDurM] = count_valid_swr_events_in_unit(memoryUnit);

fprintf('FORAGING valid SWR events: %d | epoch dur = %.3f s\n', eventCountF, epochDurF);
fprintf('SEQUENCE valid SWR events: %d | epoch dur = %.3f s\n', eventCountM, epochDurM);

%% ---------------- GET BODY TRAJECTORIES TO DEFINE SHARED EDGES ----------------
trajF = load_body_xyz_for_unit(foragingUnit);
trajM = load_body_xyz_for_unit(memoryUnit);

allX = [trajF.x(:); trajM.x(:)];
allY = [trajF.y(:); trajM.y(:)];
allZ = [trajF.z(:); trajM.z(:)];

allX = allX(isfinite(allX));
allY = allY(isfinite(allY));
allZ = allZ(isfinite(allZ));

if isempty(allX) || isempty(allY) || isempty(allZ)
    error('Could not extract finite body positions for selected sessions.');
end

xEdges = linspace(min(allX), max(allX), nXBins+1);
yEdges = linspace(min(allY), max(allY), nYBins+1);
zEdges = linspace(min(allZ), max(allZ), nZBins+1);

[xEdges, yEdges, zEdges] = expand_degenerate_edges_if_needed(xEdges, yEdges, zEdges);

%% ---------------- COMPUTE LOCAL RATE RESULTS ----------------
resultF = compute_body_trace_rate_result(foragingUnit, xEdges, yEdges, zEdges, minOccupancy_s);
resultM = compute_body_trace_rate_result(memoryUnit,   xEdges, yEdges, zEdges, minOccupancy_s);

if strcmpi(normalizeMode, 'shared')
    sharedMaxRate = max([resultF.maxRawRate, resultM.maxRawRate]);
    if ~isfinite(sharedMaxRate) || sharedMaxRate <= 0
        sharedMaxRate = 1;
    end
    resultF.normDenominator = sharedMaxRate;
    resultM.normDenominator = sharedMaxRate;
else
    resultF.normDenominator = max(resultF.maxRawRate, eps);
    resultM.normDenominator = max(resultM.maxRawRate, eps);
end

resultF.sampleRateNorm = resultF.sampleRate ./ resultF.normDenominator;
resultM.sampleRateNorm = resultM.sampleRate ./ resultM.normDenominator;

resultF.sampleRateNorm(resultF.sampleRateNorm < 0) = 0;
resultF.sampleRateNorm(resultF.sampleRateNorm > 1) = 1;

resultM.sampleRateNorm(resultM.sampleRateNorm < 0) = 0;
resultM.sampleRateNorm(resultM.sampleRateNorm > 1) = 1;

fprintf('\n===== Rate Diagnostics =====\n');
fprintf('Foraging max raw local rate: %.6f events/s\n', resultF.maxRawRate);
fprintf('Sequence max raw local rate: %.6f events/s\n', resultM.maxRawRate);
fprintf('Normalization mode: %s\n', normalizeMode);
fprintf('Foraging normalization denominator: %.6f\n', resultF.normDenominator);
fprintf('Sequence normalization denominator: %.6f\n', resultM.normDenominator);

%% ---------------- PLOT FORAGING EXAMPLE ----------------
plot_trace_colored_by_rate_on_maze( ...
    resultF, ...
    sprintf('Foraging Example | Row %d | %s | %s | Events = %d', ...
        foragingUnit.originalSessionIndex, foragingUnit.sessionID, ...
        foragingUnit.epochLabel, resultF.nEventsUsed), ...
    outputDir_maps, 'foraging_trace_colored_by_normalized_swr_rate_hot.png', ...
    lineWidthTrace, traceAlpha, plotGreyUnderlay, greyTraceColor, greyTraceWidth, ...
    showEventCenters, eventMarkerSize, eventMarkerColor, eventMarkerAlpha, ...
    traceColormap, exportDPI, leaveFigureOpen);

%% ---------------- PLOT SEQUENCE / MEMORY EXAMPLE ----------------
plot_trace_colored_by_rate_on_maze( ...
    resultM, ...
    sprintf('Sequence Example | Row %d | %s | %s | Events = %d', ...
        memoryUnit.originalSessionIndex, memoryUnit.sessionID, ...
        memoryUnit.epochLabel, resultM.nEventsUsed), ...
    outputDir_maps, 'sequence_trace_colored_by_normalized_swr_rate_hot.png', ...
    lineWidthTrace, traceAlpha, plotGreyUnderlay, greyTraceColor, greyTraceWidth, ...
    showEventCenters, eventMarkerSize, eventMarkerColor, eventMarkerAlpha, ...
    traceColormap, exportDPI, leaveFigureOpen);

%% ---------------- SUMMARY TABLE ----------------
SelectedTraceSummary = table( ...
    ["Foraging"; "Sequence"], ...
    [foragingUnit.originalSessionIndex; memoryUnit.originalSessionIndex], ...
    [string(foragingUnit.sessionID); string(memoryUnit.sessionID)], ...
    [string(foragingUnit.epochLabel); string(memoryUnit.epochLabel)], ...
    [eventCountF; eventCountM], ...
    [epochDurF; epochDurM], ...
    [resultF.maxRawRate; resultM.maxRawRate], ...
    [resultF.normDenominator; resultM.normDenominator], ...
    'VariableNames', {'Task','OriginalRow','SessionID','EpochLabel','TotalValidEvents','EpochDuration_s','MaxRawLocalRate_eventsPerSec','NormalizationDenominator'});
disp(' ');
disp('=== Selected trace session summary ===');
disp(SelectedTraceSummary);

%% ============================================================
% HELPERS
%% ============================================================

function unit = make_selected_unit_from_row(rowIdx, requestedTask, ...
    swrFiles, swrPath, trackingFiles, trackingPaths, ...
    epochMeta, seqRanges, lateSplitRange)

    swrName   = swrFiles{rowIdx};
    trackName = trackingFiles{rowIdx};
    trackPath = trackingPaths{rowIdx};

    if iscell(swrPath)
        swrDir = swrPath{rowIdx};
    else
        swrDir = swrPath;
    end

    combo = [char(string(swrName)) ' ' char(string(trackName)) ' ' char(string(trackPath))];
    sessionID = extract_session_id_epochsplit(combo);
    subject   = infer_subject_epochsplit(combo);

    inSeqRange      = is_in_ranges_epochsplit(rowIdx, seqRanges, numel(swrFiles));
    inLateSplitZone = is_in_ranges_epochsplit(rowIdx, lateSplitRange, numel(swrFiles));

    [forageStart, memoryStart] = lookup_epoch_starts_epochsplit(epochMeta, sessionID);

    requestedTask = lower(strtrim(string(requestedTask)));

    switch requestedTask
        case "foraging"
            if ~inSeqRange
                conditionCode  = 0;
                conditionLabel = 'Foraging';
                epochLabel     = 'ForagingFull';
                epochStart     = -inf;
                epochEnd       = inf;
                isSplitDerived = false;
            else
                if inLateSplitZone && isfinite(forageStart) && isfinite(memoryStart) && (memoryStart > forageStart)
                    conditionCode  = 0;
                    conditionLabel = 'Foraging';
                    epochLabel     = 'ForagingEpoch';
                    epochStart     = forageStart;
                    epochEnd       = memoryStart;
                    isSplitDerived = true;
                else
                    error('Row %d does not contain a valid foraging epoch under the epoch-split rules.', rowIdx);
                end
            end

        case {"memory alternation","memory","sequence"}
            if ~inSeqRange
                error('Row %d is not a memory/sequence row under the epoch-aware rules.', rowIdx);
            else
                if inLateSplitZone && isfinite(forageStart) && isfinite(memoryStart) && (memoryStart > forageStart)
                    conditionCode  = 1;
                    conditionLabel = 'Memory Alternation';
                    epochLabel     = 'MemoryEpoch';
                    epochStart     = memoryStart;
                    epochEnd       = inf;
                    isSplitDerived = true;
                else
                    conditionCode  = 1;
                    conditionLabel = 'Memory Alternation';
                    epochLabel     = 'MemoryFull';
                    epochStart     = -inf;
                    epochEnd       = inf;
                    isSplitDerived = false;
                end
            end

        otherwise
            error('Unknown requestedTask: %s', requestedTask);
    end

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
    unit.originalSessionIndex = rowIdx;
end

function plot_trace_colored_by_rate_on_maze(result, plotTitleText, outputDir_maps, outputFileName, ...
    lineWidthTrace, traceAlpha, plotGreyUnderlay, greyTraceColor, greyTraceWidth, ...
    showEventCenters, eventMarkerSize, eventMarkerColor, eventMarkerAlpha, ...
    traceColormap, exportDPI, leaveFigureOpen)

    fig = figure('Units','normalized','OuterPosition',[0 0 1 1], 'Color','none');
    gym();
    ax = gca;
    set(ax, 'Color', 'none');
    hold(ax, 'on');

    colormap(ax, traceColormap);
    clim(ax, [0 1]);

    % Optional thin gray underlay for visibility
    if plotGreyUnderlay
        validGrey = all(isfinite([result.x(:), result.y(:), result.z(:)]), 2);
        if any(validGrey)
            plot3(ax, result.x(validGrey), result.y(validGrey), result.z(validGrey), ...
                '-', 'Color', greyTraceColor, 'LineWidth', greyTraceWidth);
        end
    end

    % Plot semi-transparent colored trajectory segments
    for i = 1:(numel(result.x)-1)
        val = result.sampleRateNorm(i);
        if ~isfinite(val)
            continue;
        end

        p1 = [result.x(i),   result.y(i),   result.z(i)];
        p2 = [result.x(i+1), result.y(i+1), result.z(i+1)];

        if any(~isfinite([p1 p2]))
            continue;
        end

        draw_transparent_colored_segment(ax, p1, p2, val, lineWidthTrace, traceAlpha, traceColormap);
    end

    % Optional SWR event centers
    if showEventCenters && ~isempty(result.eventXYZ)
        validEvt = all(isfinite(result.eventXYZ), 2);
        evt = result.eventXYZ(validEvt,:);
        if ~isempty(evt)
            scatter3(ax, evt(:,1), evt(:,2), evt(:,3), ...
                eventMarkerSize, eventMarkerColor, 'filled', ...
                'MarkerFaceAlpha', eventMarkerAlpha, ...
                'MarkerEdgeAlpha', eventMarkerAlpha);
        end
    end

    title(plotTitleText, 'Interpreter', 'none');
    xlabel('X');
    ylabel('Y');
    zlabel('Z');

    cb = colorbar(ax);
    cb.Label.String = 'Normalized local SWR rate';

    hold(ax, 'off');
    drawnow;

    exportgraphics(fig, fullfile(outputDir_maps, outputFileName), ...
        'BackgroundColor', 'none', 'Resolution', exportDPI);

    if ~leaveFigureOpen
        close(fig);
    end
end

function draw_transparent_colored_segment(ax, p1, p2, val, lineWidthTrace, traceAlpha, traceColormap)
    % Draw as a tiny degenerate surface so we can use edge alpha.
    % Fallback to opaque plot3 if needed.

    try
        surface(ax, ...
            [p1(1) p2(1); p1(1) p2(1)], ...
            [p1(2) p2(2); p1(2) p2(2)], ...
            [p1(3) p2(3); p1(3) p2(3)], ...
            [val val; val val], ...
            'FaceColor', 'none', ...
            'EdgeColor', 'interp', ...
            'LineWidth', lineWidthTrace, ...
            'EdgeAlpha', traceAlpha);
    catch
        rgb = value_to_rgb_epochsplit(val, traceColormap);
        plot3(ax, [p1(1) p2(1)], [p1(2) p2(2)], [p1(3) p2(3)], ...
            '-', 'LineWidth', lineWidthTrace, 'Color', rgb);
    end
end

function rgb = value_to_rgb_epochsplit(val, cmap)
    if ~isfinite(val)
        rgb = [0.7 0.7 0.7];
        return;
    end
    val = max(0, min(1, val));
    idx = 1 + round((size(cmap,1)-1) * val);
    idx = max(1, min(size(cmap,1), idx));
    rgb = cmap(idx,:);
end

function result = compute_body_trace_rate_result(currentUnit, xEdges, yEdges, zEdges, minOccupancy_s)

    swrMat = load(currentUnit.swrFullPath);
    trkMat = load(currentUnit.trackingFullPath);

    if ~isfield(swrMat,'SWR_results')
        error('No SWR_results found in %s', currentUnit.swrFullPath);
    end
    SWR_results = swrMat.SWR_results;

    TrackingData = [];
    if isfield(trkMat,'TrackingData')
        TrackingData = trkMat.TrackingData;
    else
        fn = fieldnames(trkMat);
        for k = 1:numel(fn)
            if isstruct(trkMat.(fn{k})) && isfield(trkMat.(fn{k}), 'neural_time')
                TrackingData = trkMat.(fn{k});
                break;
            end
        end
    end

    if isempty(TrackingData) || ~isfield(TrackingData,'neural_time') || isempty(TrackingData.neural_time)
        error('Could not find TrackingData.neural_time in %s', currentUnit.trackingFullPath);
    end

    epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, TrackingData.neural_time);
    epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd,   TrackingData.neural_time);

    t = double(TrackingData.neural_time(:));
    x = get_numeric_field_epochsplit(TrackingData, {'XPosition','xposition','X','x'});
    y = get_numeric_field_epochsplit(TrackingData, {'YPosition','yposition','Y','y'});
    z = get_numeric_field_epochsplit(TrackingData, {'ZPosition','zposition','Z','z'});

    n = min([numel(t), numel(x), numel(y), numel(z)]);
    t = t(1:n);
    x = x(1:n);
    y = y(1:n);
    z = z(1:n);

    valid = isfinite(t) & isfinite(x) & isfinite(y) & isfinite(z) & t >= epochStart & t <= epochEnd;
    t = t(valid);
    x = x(valid);
    y = y(valid);
    z = z(valid);

    if numel(t) < 2
        error('Not enough valid tracking samples inside epoch.');
    end

    dt = median(diff(t), 'omitnan');
    if ~isfinite(dt) || dt <= 0
        dt = 1/60;
    end

    % 3D occupancy
    xBinOcc = discretize(x, xEdges);
    yBinOcc = discretize(y, yEdges);
    zBinOcc = discretize(z, zEdges);

    validOcc = ~isnan(xBinOcc) & ~isnan(yBinOcc) & ~isnan(zBinOcc);
    occSubs = [xBinOcc(validOcc), yBinOcc(validOcc), zBinOcc(validOcc)];

    occCounts = accumarray(occSubs, 1, [numel(xEdges)-1, numel(yEdges)-1, numel(zEdges)-1], @sum, 0);
    occTime   = occCounts .* dt;

    % SWR event centers
    eventCenters = [];
    for ch = 1:numel(SWR_results)
        if ~isfield(SWR_results(ch),'Indices') || isempty(SWR_results(ch).Indices)
            continue;
        end
        if ~isfield(SWR_results(ch),'time') || isempty(SWR_results(ch).time)
            continue;
        end

        tSec_ch = double(SWR_results(ch).time(:)) / 1000;
        idxMat  = double(SWR_results(ch).Indices);

        idxMat(:,1) = max(idxMat(:,1), 1);
        idxMat(:,2) = min(idxMat(:,2), numel(tSec_ch));

        swrTimes = [tSec_ch(idxMat(:,1)), tSec_ch(idxMat(:,2))];
        validMask = (swrTimes(:,1) >= epochStart) & (swrTimes(:,2) <= epochEnd);
        swrTimes = swrTimes(validMask,:);

        eventCenters = [eventCenters; mean(swrTimes,2)]; %#ok<AGROW>
    end

    xEvt = interp1(t, x, eventCenters, 'linear', NaN);
    yEvt = interp1(t, y, eventCenters, 'linear', NaN);
    zEvt = interp1(t, z, eventCenters, 'linear', NaN);

    validEvt = isfinite(xEvt) & isfinite(yEvt) & isfinite(zEvt);
    xEvt = xEvt(validEvt);
    yEvt = yEvt(validEvt);
    zEvt = zEvt(validEvt);

    xBinEvt = discretize(xEvt, xEdges);
    yBinEvt = discretize(yEvt, yEdges);
    zBinEvt = discretize(zEvt, zEdges);

    validEvtBins = ~isnan(xBinEvt) & ~isnan(yBinEvt) & ~isnan(zBinEvt);
    evtSubs = [xBinEvt(validEvtBins), yBinEvt(validEvtBins), zBinEvt(validEvtBins)];

    evtCounts = accumarray(evtSubs, 1, [numel(xEdges)-1, numel(yEdges)-1, numel(zEdges)-1], @sum, 0);

    rateMap = evtCounts ./ occTime;
    rateMap(occTime < minOccupancy_s) = NaN;
    rateMap(~isfinite(rateMap)) = NaN;

    maxRawRate = max(rateMap(:), [], 'omitnan');
    if isempty(maxRawRate) || ~isfinite(maxRawRate)
        maxRawRate = 0;
    end

    sampleRate = nan(size(x));
    for i = 1:numel(x)
        xb = xBinOcc(i);
        yb = yBinOcc(i);
        zb = zBinOcc(i);
        if ~isnan(xb) && ~isnan(yb) && ~isnan(zb)
            sampleRate(i) = rateMap(xb, yb, zb);
        end
    end

    result.t = t;
    result.x = x;
    result.y = y;
    result.z = z;
    result.eventXYZ = [xEvt(:), yEvt(:), zEvt(:)];
    result.rateMap = rateMap;
    result.sampleRate = sampleRate;
    result.maxRawRate = maxRawRate;
    result.nEventsUsed = numel(xEvt);
    result.normDenominator = NaN;
    result.sampleRateNorm = nan(size(sampleRate));
end

function traj = load_body_xyz_for_unit(currentUnit)
    trkMat = load(currentUnit.trackingFullPath);

    TrackingData = [];
    if isfield(trkMat,'TrackingData')
        TrackingData = trkMat.TrackingData;
    else
        fn = fieldnames(trkMat);
        for k = 1:numel(fn)
            if isstruct(trkMat.(fn{k})) && isfield(trkMat.(fn{k}), 'neural_time')
                TrackingData = trkMat.(fn{k});
                break;
            end
        end
    end

    epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, TrackingData.neural_time);
    epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd,   TrackingData.neural_time);

    t = double(TrackingData.neural_time(:));
    x = get_numeric_field_epochsplit(TrackingData, {'XPosition','xposition','X','x'});
    y = get_numeric_field_epochsplit(TrackingData, {'YPosition','yposition','Y','y'});
    z = get_numeric_field_epochsplit(TrackingData, {'ZPosition','zposition','Z','z'});

    n = min([numel(t), numel(x), numel(y), numel(z)]);
    t = t(1:n);
    x = x(1:n);
    y = y(1:n);
    z = z(1:n);

    valid = isfinite(t) & isfinite(x) & isfinite(y) & isfinite(z) & t >= epochStart & t <= epochEnd;

    traj.t = t(valid);
    traj.x = x(valid);
    traj.y = y(valid);
    traj.z = z(valid);
end

function [count, dur] = count_valid_swr_events_in_unit(currentUnit)
    swrMat = load(currentUnit.swrFullPath);
    trkMat = load(currentUnit.trackingFullPath);

    if ~isfield(swrMat,'SWR_results')
        count = -inf;
        dur = NaN;
        return;
    end
    SWR_results = swrMat.SWR_results;

    TrackingData = [];
    if isfield(trkMat,'TrackingData')
        TrackingData = trkMat.TrackingData;
    else
        fn = fieldnames(trkMat);
        for k = 1:numel(fn)
            if isstruct(trkMat.(fn{k})) && isfield(trkMat.(fn{k}), 'neural_time')
                TrackingData = trkMat.(fn{k});
                break;
            end
        end
    end

    if isempty(TrackingData) || ~isfield(TrackingData,'neural_time') || isempty(TrackingData.neural_time)
        count = -inf;
        dur = NaN;
        return;
    end

    epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, TrackingData.neural_time);
    epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd,   TrackingData.neural_time);
    dur = epochEnd - epochStart;

    count = 0;
    for ch = 1:numel(SWR_results)
        if ~isfield(SWR_results(ch),'Indices') || isempty(SWR_results(ch).Indices)
            continue;
        end
        if ~isfield(SWR_results(ch),'time') || isempty(SWR_results(ch).time)
            continue;
        end

        tSec_ch = double(SWR_results(ch).time(:)) / 1000;
        idxMat  = double(SWR_results(ch).Indices);

        idxMat(:,1) = max(idxMat(:,1), 1);
        idxMat(:,2) = min(idxMat(:,2), numel(tSec_ch));

        swrTimes = [tSec_ch(idxMat(:,1)), tSec_ch(idxMat(:,2))];
        validMask = (swrTimes(:,1) >= epochStart) & (swrTimes(:,2) <= epochEnd);
        count = count + sum(validMask);
    end
end

function vals = get_numeric_field_epochsplit(S, candidates)
    vals = [];
    for i = 1:numel(candidates)
        if isfield(S, candidates{i})
            vals = double(S.(candidates{i})(:));
            return;
        end
    end
    error('Could not find any of these fields: %s', strjoin(candidates, ', '));
end

function [xEdges, yEdges, zEdges] = expand_degenerate_edges_if_needed(xEdges, yEdges, zEdges)
    if numel(unique(xEdges)) < 2
        x0 = xEdges(1);
        xEdges = linspace(x0-1, x0+1, numel(xEdges));
    end
    if numel(unique(yEdges)) < 2
        y0 = yEdges(1);
        yEdges = linspace(y0-1, y0+1, numel(yEdges));
    end
    if numel(unique(zEdges)) < 2
        z0 = zEdges(1);
        zEdges = linspace(z0-1, z0+1, numel(zEdges));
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