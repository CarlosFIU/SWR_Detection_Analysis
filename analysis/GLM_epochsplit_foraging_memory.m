%% ================================================================
%  GLM: P(SWR | Animal + Task + BodySpeed + HeadSpeed + RewardBody + RewardView)
%  Epoch-aware Foraging + Memory combined model version
%  ---------------------------------------------------------------
%  This script keeps the same GLM logic as your foraging-only script,
%  but first builds epoch-aware analysis units:
%
%  CONDITION / EPOCH RULE:
%    - Rows 11-16: full-session Memory
%    - Rows 25-49: split into ForagingEpoch + MemoryEpoch if valid
%                  split/epoch times exist in recording_notes.xlsx
%                  otherwise treat as full-session Memory
%    - All other rows: full-session Foraging
%
%  It then fits ONE combined GLM across all valid samples, with Animal,
%  Task, body speed, head speed, RewardBody, and RewardView as independent
%  predictors. Body speed and head speed are modeled separately, not as a
%  head-body product term.
%
%  Assumes the workspace already has:
%    - swrPath, swrFiles
%    - trackingPaths, trackingFiles
%
%  Also requires functions/files on path:
%    - wallfaceceters.mat
%    - 3Dpartionswithfloor.matn
%    - HeadSpeed, HeadVelocity, Head_Orientation_No_floors
%% ================================================================

clearvars -except swrPath swrFiles trackingPaths trackingFiles
clc;

%% ---------------- USER SETTINGS ----------------
epochInfoPath   = swr_path('recording_notes.xlsx');
sessionsToSkip  = 35;   % original row/session indices to skip; set [] to keep all

seqRanges       = [11 16; 25 49];
lateSplitRange  = [25 49];

facecenterspath = swr_path('maze','wallfaceceters.mat');       %#ok<NASGU>
quadrantspath   = swr_path('maze','3Dpartionswithfloor.mat');

% Reward faces used for both body-position and view-position predictors.
reward_faces = [5, 6, 9, 10, 13, 14, 21, 22, 25, 26, 29, 30];


% GLM options.
% For the combined model, speeds are z-scored across the full included dataset.
% BodySpeedZ and HeadSpeedZ are independent predictors, not multiplied.
zscoreSpeedsGlobally = true; %#ok<NASGU>

% Output options.
saveOutputs = true;
outBaseName = 'GLM_epochsplit_Combined_AnimalTaskSpeeds';
%% ---------------- SANITY CHECKS ----------------
assert(exist('swrFiles','var')==1 && exist('swrPath','var')==1, ...
    'Need swrFiles + swrPath in workspace');
assert(exist('trackingFiles','var')==1 && exist('trackingPaths','var')==1, ...
    'Need trackingFiles + trackingPaths in workspace');

if ischar(swrFiles),      swrFiles      = {swrFiles};      end
if isstring(swrFiles),    swrFiles      = cellstr(swrFiles); end
if ischar(trackingFiles), trackingFiles = {trackingFiles}; end
if isstring(trackingFiles), trackingFiles = cellstr(trackingFiles); end

assert(numel(swrFiles)==numel(trackingFiles), ...
    'swrFiles and trackingFiles must match 1-to-1');
assert(numel(trackingPaths)==numel(trackingFiles), ...
    'trackingPaths must match trackingFiles');

nSessions = numel(swrFiles);
seqRanges(:,2)      = min(seqRanges(:,2), nSessions);
lateSplitRange(:,2) = min(lateSplitRange(:,2), nSessions);

fprintf('Loaded sessions: %d\n', nSessions);
fprintf('Rows 11-16 are full-session Memory.\n');
fprintf('Rows %d-%d are split if valid split times exist; otherwise full-session Memory.\n', ...
    lateSplitRange(1), lateSplitRange(2));
fprintf('All other rows are full-session Foraging.\n');
fprintf('Skipping original row(s): %s\n', mat2str(sessionsToSkip));

%% ---------------- LOAD STATIC FACE / QUADRANT INFO ----------------
load(quadrantspath, 'all_quads');
quad_centers = compute_quad_centers(all_quads);

%% ---------------- BUILD EPOCH-AWARE ANALYSIS UNITS ----------------
analysisUnits = build_task_analysis_units_epochaware_GLM( ...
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
    string({analysisUnits.subject})', ...
    string({analysisUnits.conditionLabel})', ...
    string({analysisUnits.epochLabel})', ...
    [analysisUnits.epochStart]', ...
    [analysisUnits.epochEnd]', ...
    [analysisUnits.isSplitDerived]', ...
    string({analysisUnits.swrFile})', ...
    string({analysisUnits.trackingFile})', ...
    'VariableNames', {'AnalysisUnit','OriginalSessionRow','SessionID','Subject','Task', ...
                      'EpochLabel','EpochStart_s','EpochEnd_s','IsSplitDerived', ...
                      'SWRFile','TrackingFile'});
disp(unitSummary);

%% ---------------- GLOBAL SAMPLE-LEVEL ACCUMULATORS ----------------
all_head_speed  = [];
all_body_speed  = [];
all_SWR_binary  = [];
all_labels_body = [];
all_labels_view = [];
all_task        = strings(0,1);
all_epoch_label = strings(0,1);
all_subject     = strings(0,1);
all_unit_id     = [];
all_orig_row    = [];

%% ================================================================
%  MAIN LOOP ACROSS EPOCH-AWARE ANALYSIS UNITS
%% ================================================================
for u = 1:nUnits
    currentUnit = analysisUnits(u);

    fprintf('\n--- Analysis unit %d/%d | row %d | %s | %s | %s ---\n', ...
        u, nUnits, currentUnit.originalSessionIndex, currentUnit.sessionID, ...
        currentUnit.conditionLabel, currentUnit.epochLabel);

    swrMat = load(currentUnit.swrFullPath);
    trkMat = load(currentUnit.trackingFullPath);

    if ~isfield(swrMat, 'SWR_results')
        warning('No SWR_results in %s. Skipping.', currentUnit.swrFile);
        continue;
    end
    SWR_results = swrMat.SWR_results;

    TrackingData = getTrackingDataFromLoadedStruct(trkMat);
    if isempty(TrackingData) || ~isfield(TrackingData,'neural_time') || isempty(TrackingData.neural_time)
        warning('Could not find TrackingData.neural_time in %s. Skipping.', currentUnit.trackingFile);
        continue;
    end

    TrackingTime_full = double(TrackingData.neural_time(:));
    epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, TrackingTime_full);
    epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd,   TrackingTime_full);

    if ~(isfinite(epochStart) && isfinite(epochEnd)) || epochEnd <= epochStart
        warning('Invalid epoch bounds for unit %d. Skipping.', u);
        continue;
    end

    % ----- Basic time / sampling info -----
    if isfield(SWR_results(1), 'Samplingrate') && ~isempty(SWR_results(1).Samplingrate)
        fs = SWR_results(1).Samplingrate;
    else
        warning('Missing Samplingrate in SWR_results. Using fs = 30000 as fallback.');
        fs = 30000;
    end

    % ----- Behavioral positions -----
    heatm_view = Head_Orientation_No_floors(TrackingData);  % [N x 3]

    XPosition  = TrackingData.XPosition(:);
    YPosition  = TrackingData.YPosition(:);
    ZPosition  = TrackingData.ZPosition(:);
    heatm_body = [XPosition, YPosition, ZPosition];         % [N x 3]

    % ----- Head and body velocities: same logic as original GLM -----
    ang_vel              = HeadSpeed(TrackingData, 1/fs, []);
    [h_vel, v_vel, r_vel] = HeadVelocity(TrackingData, 1/fs, []);

    head_speed = abs(ang_vel(:));
    body_speed = sqrt(h_vel(:).^2 + v_vel(:).^2 + r_vel(:).^2);

    % ----- Align lengths before labeling / SWR binary -----
    N_s = min([numel(TrackingTime_full), size(heatm_view,1), size(heatm_body,1), ...
               numel(head_speed), numel(body_speed)]);

    TrackingTime = TrackingTime_full(1:N_s);
    heatm_view   = heatm_view(1:N_s, :);
    heatm_body   = heatm_body(1:N_s, :);
    head_speed   = head_speed(1:N_s);
    body_speed   = body_speed(1:N_s);

    % ----- Assign face labels for body and view -----
    labels_body = assign_quadrant_labels_fast(heatm_body, quad_centers);
    labels_view = assign_quadrant_labels_fast(heatm_view, quad_centers);

    % ----- Build sample-level SWR binary using only SWRs overlapping this epoch -----
    SWR_binary_session = build_swr_binary_epochsafe(SWR_results, TrackingTime, epochStart, epochEnd);

    % ----- Keep samples inside this task epoch only -----
    epochMask = TrackingTime >= epochStart & TrackingTime <= epochEnd;

    head_speed_epoch   = head_speed(epochMask);
    body_speed_epoch   = body_speed(epochMask);
    SWR_binary_epoch   = SWR_binary_session(epochMask);
    labels_body_epoch  = labels_body(epochMask);
    labels_view_epoch  = labels_view(epochMask);

    % ----- Append to global accumulators -----
    nKeep = numel(head_speed_epoch);
    all_head_speed  = [all_head_speed;  head_speed_epoch(:)];       %#ok<AGROW>
    all_body_speed  = [all_body_speed;  body_speed_epoch(:)];       %#ok<AGROW>
    all_SWR_binary  = [all_SWR_binary;  SWR_binary_epoch(:)];       %#ok<AGROW>
    all_labels_body = [all_labels_body; labels_body_epoch(:)];      %#ok<AGROW>
    all_labels_view = [all_labels_view; labels_view_epoch(:)];      %#ok<AGROW>
    all_task        = [all_task;        repmat(string(currentUnit.conditionLabel), nKeep, 1)]; %#ok<AGROW>
    all_epoch_label = [all_epoch_label; repmat(string(currentUnit.epochLabel),     nKeep, 1)]; %#ok<AGROW>
    all_subject     = [all_subject;     repmat(string(currentUnit.subject),        nKeep, 1)]; %#ok<AGROW>
    all_unit_id     = [all_unit_id;     u*ones(nKeep,1)];           %#ok<AGROW>
    all_orig_row    = [all_orig_row;    currentUnit.originalSessionIndex*ones(nKeep,1)]; %#ok<AGROW>

    fprintf('  Epoch bounds: %.3f to %.3f s | kept samples: %d | SWR-positive samples: %d\n', ...
        epochStart, epochEnd, nKeep, sum(SWR_binary_epoch(:) > 0));
end

%% ================================================================
%  CREATE SAMPLE-LEVEL GLM DATA TABLE
%% ================================================================
N = min([numel(all_head_speed), numel(all_body_speed), numel(all_SWR_binary), ...
         numel(all_labels_body), numel(all_labels_view), numel(all_task)]);

GLMData = table( ...
    all_task(1:N), ...
    all_epoch_label(1:N), ...
    all_subject(1:N), ...
    all_unit_id(1:N), ...
    all_orig_row(1:N), ...
    all_head_speed(1:N), ...
    all_body_speed(1:N), ...
    logical(all_SWR_binary(1:N)), ...
    all_labels_body(1:N), ...
    all_labels_view(1:N), ...
    double(ismember(all_labels_body(1:N), reward_faces)), ...
    double(ismember(all_labels_view(1:N), reward_faces)), ...
    'VariableNames', {'Task','EpochLabel','Subject','AnalysisUnit','OriginalSessionRow', ...
                      'HeadSpeed','BodySpeed','SWR','BodyLabel','ViewLabel', ...
                      'RewardBody','RewardView'});

% Remove invalid samples.
valid_idx = isfinite(GLMData.HeadSpeed) & isfinite(GLMData.BodySpeed) & ...
            isfinite(GLMData.BodyLabel) & isfinite(GLMData.ViewLabel) & ...
            GLMData.BodyLabel > 0 & GLMData.ViewLabel > 0;
GLMData = GLMData(valid_idx, :);

fprintf('\n===== Final GLM sample table =====\n');
fprintf('Total valid samples: %d\n', height(GLMData));
fprintf('Foraging samples:    %d | SWR-positive samples: %d\n', ...
    sum(GLMData.Task == "Foraging"), sum(GLMData.SWR & GLMData.Task == "Foraging"));
fprintf('Memory samples:      %d | SWR-positive samples: %d\n', ...
    sum(GLMData.Task == "Memory"), sum(GLMData.SWR & GLMData.Task == "Memory"));

% Global z-scored versions are useful if you want both tasks on one common scale.
GLMData.HeadSpeedZ_Global = safe_zscore(GLMData.HeadSpeed);
GLMData.BodySpeedZ_Global = safe_zscore(GLMData.BodySpeed);
%% ================================================================
%  FIT ONE COMBINED GLM
%
%  Combined model:
%     P(SWR) ~ Animal + Task + BodySpeedZ + HeadSpeedZ + RewardBody + RewardView
%
%  Notes:
%    - BodySpeedZ and HeadSpeedZ are independent predictors.
%    - There is no HeadBodyProd term in this model.
%    - Animal and Task are categorical predictors.
%    - Reference levels are printed below.
%% ================================================================
[glm_CombinedMainEffects, coefSummary, modelInfoSummary, GLMData] = ...
    fit_and_print_combined_main_glm(GLMData);

%% ---------------- SAVE OUTPUTS ----------------
if saveOutputs
    matFile = [outBaseName '.mat'];
    save(matFile, 'GLMData', 'unitSummary', 'coefSummary', 'modelInfoSummary', ...
        'glm_CombinedMainEffects', '-v7.3');
    fprintf('\nSaved MAT output: %s\n', matFile);

    xlsxFile = [outBaseName '.xlsx'];
    writetable(unitSummary, xlsxFile, 'Sheet', 'AnalysisUnits');
    writetable(modelInfoSummary, xlsxFile, 'Sheet', 'ModelInfo');
    writetable(coefSummary, xlsxFile, 'Sheet', 'CombinedMainEffects');
    fprintf('Saved Excel summary: %s\n', xlsxFile);
end

%  HELPER FUNCTIONS
%% ================================================================

function centers = compute_quad_centers(all_quads)
    num_quadrants = size(all_quads, 1) / 4;
    centers = zeros(num_quadrants, 3);
    for i = 1:num_quadrants
        startIdx = (i-1)*4 + 1;
        quad_points = all_quads(startIdx:startIdx+3, :);
        centers(i, :) = mean(quad_points, 1, 'omitnan');
    end
end

function labels = assign_quadrant_labels_fast(heatm, centers)
    labels = zeros(size(heatm, 1), 1);
    valid = all(isfinite(heatm), 2);
    if ~any(valid)
        return;
    end

    pts = heatm(valid, :);
    idxValid = find(valid);

    % Chunked to avoid allocating huge point-by-face distance matrices.
    chunkSize = 50000;
    for a = 1:chunkSize:size(pts,1)
        b = min(a + chunkSize - 1, size(pts,1));
        chunk = pts(a:b, :);
        D = zeros(size(chunk,1), size(centers,1));
        for c = 1:size(centers,1)
            dif = chunk - centers(c,:);
            D(:,c) = sum(dif.^2, 2);
        end
        [~, closest] = min(D, [], 2);
        labels(idxValid(a:b)) = closest;
    end
end

function TrackingData = getTrackingDataFromLoadedStruct(trkMat)
    TrackingData = [];
    if isfield(trkMat, 'TrackingData')
        TrackingData = trkMat.TrackingData;
        return;
    end

    fn = fieldnames(trkMat);
    for k = 1:numel(fn)
        candidate = trkMat.(fn{k});
        if isstruct(candidate) && isfield(candidate, 'neural_time')
            TrackingData = candidate;
            return;
        end
    end
end

function analysisUnits = build_task_analysis_units_epochaware_GLM( ...
    swrFiles, swrPath, trackingFiles, trackingPaths, epochInfoPath, seqRanges, lateSplitRange)

    nSessions = numel(swrFiles);
    analysisUnits = struct([]);

    T = table();
    if exist(epochInfoPath, 'file') == 2
        try
            T = readtable(epochInfoPath, 'VariableNamingRule', 'preserve');
            fprintf('Loaded epoch info table: %s | rows=%d | cols=%d\n', ...
                epochInfoPath, height(T), width(T));
        catch ME
            warning('Could not read %s: %s. Late sessions will be treated as full-session Memory.', ...
                epochInfoPath, ME.message);
        end
    else
        warning('Epoch info file not found: %s. Late sessions will be treated as full-session Memory.', epochInfoPath);
    end

    for s = 1:nSessions
        rowIdx = s;
        subj = infer_subject_from_filename(swrFiles{s}, trackingFiles{s});
        sessionID = infer_session_id_from_filename(swrFiles{s}, trackingFiles{s}, s);

        isEarlyMemory = rowIdx >= seqRanges(1,1) && rowIdx <= seqRanges(1,2);
        isLateSplitZone = rowIdx >= lateSplitRange(1) && rowIdx <= lateSplitRange(2);

        if isEarlyMemory
            analysisUnits = appendUnit(analysisUnits, rowIdx, sessionID, subj, ...
                'Memory', 1, 'FullSessionMemory', NaN, NaN, false, ...
                swrFiles{s}, swrPath, trackingFiles{s}, trackingPaths{s});

        elseif isLateSplitZone
            [hasSplit, fStart, fEnd, mStart, mEnd] = infer_foraging_memory_epoch_bounds(T, rowIdx);

            if hasSplit
                analysisUnits = appendUnit(analysisUnits, rowIdx, sessionID, subj, ...
                    'Foraging', 0, 'ForagingEpoch', fStart, fEnd, true, ...
                    swrFiles{s}, swrPath, trackingFiles{s}, trackingPaths{s});

                analysisUnits = appendUnit(analysisUnits, rowIdx, sessionID, subj, ...
                    'Memory', 1, 'MemoryEpoch', mStart, mEnd, true, ...
                    swrFiles{s}, swrPath, trackingFiles{s}, trackingPaths{s});
            else
                analysisUnits = appendUnit(analysisUnits, rowIdx, sessionID, subj, ...
                    'Memory', 1, 'FullSessionMemory_NoValidSplitFound', NaN, NaN, false, ...
                    swrFiles{s}, swrPath, trackingFiles{s}, trackingPaths{s});
            end

        else
            analysisUnits = appendUnit(analysisUnits, rowIdx, sessionID, subj, ...
                'Foraging', 0, 'FullSessionForaging', NaN, NaN, false, ...
                swrFiles{s}, swrPath, trackingFiles{s}, trackingPaths{s});
        end
    end
end

function analysisUnits = appendUnit(analysisUnits, rowIdx, sessionID, subj, conditionLabel, conditionCode, ...
                                    epochLabel, epochStart, epochEnd, isSplitDerived, ...
                                    swrFile, swrPath, trackingFile, trackingPath)
    newUnit.originalSessionIndex = rowIdx;
    newUnit.sessionID            = sessionID;
    newUnit.subject              = subj;
    newUnit.conditionLabel       = conditionLabel;
    newUnit.conditionCode        = conditionCode;
    newUnit.epochLabel           = epochLabel;
    newUnit.epochStart           = epochStart;
    newUnit.epochEnd             = epochEnd;
    newUnit.isSplitDerived       = isSplitDerived;
    newUnit.swrFile              = swrFile;
    newUnit.swrFullPath          = fullfile(swrPath, swrFile);
    newUnit.trackingFile         = trackingFile;
    newUnit.trackingFullPath     = fullfile(trackingPath, trackingFile);

    if isempty(analysisUnits)
        analysisUnits = newUnit;
    else
        analysisUnits(end+1) = newUnit; %#ok<AGROW>
    end
end

function [hasSplit, fStart, fEnd, mStart, mEnd] = infer_foraging_memory_epoch_bounds(T, rowIdx)
    % Robust inference from recording_notes.xlsx.
    % The preferred options are explicit columns such as:
    %   ForagingStart / ForagingEnd / MemoryStart / MemoryEnd
    % If only one split/transition time is found, it is used as:
    %   ForagingEnd = split time; MemoryStart = split time.

    hasSplit = false;
    fStart = NaN; fEnd = NaN; mStart = NaN; mEnd = NaN;

    if isempty(T) || rowIdx > height(T)
        return;
    end

    fStart = find_time_value_by_keywords(T, rowIdx, {'forag'}, {'start','begin','onset'});
    fEnd   = find_time_value_by_keywords(T, rowIdx, {'forag'}, {'end','stop','offset','finish'});
    mStart = find_time_value_by_keywords(T, rowIdx, {'mem'},   {'start','begin','onset'});
    mEnd   = find_time_value_by_keywords(T, rowIdx, {'mem'},   {'end','stop','offset','finish'});

    splitTime = find_time_value_by_keywords(T, rowIdx, {'split'},      {});
    if ~isfinite(splitTime)
        splitTime = find_time_value_by_keywords(T, rowIdx, {'transition'}, {});
    end
    if ~isfinite(splitTime)
        splitTime = find_time_value_by_keywords(T, rowIdx, {'switch'},     {});
    end
    if ~isfinite(splitTime)
        splitTime = find_time_value_by_keywords(T, rowIdx, {'taskchange'}, {});
    end

    % If one side of the split is present, mirror it to the other side.
    if ~isfinite(fEnd) && isfinite(mStart), fEnd = mStart; end
    if ~isfinite(mStart) && isfinite(fEnd), mStart = fEnd; end

    % If a generic split time exists, use it as ForagingEnd/MemoryStart.
    if ~isfinite(fEnd) && ~isfinite(mStart) && isfinite(splitTime)
        fEnd   = splitTime;
        mStart = splitTime;
    end

    % Final decision: a usable split needs at least a foraging end or memory start.
    hasSplit = isfinite(fEnd) || isfinite(mStart);

    if hasSplit
        if ~isfinite(fEnd) && isfinite(mStart), fEnd = mStart; end
        if ~isfinite(mStart) && isfinite(fEnd), mStart = fEnd; end
    end
end

function valSec = find_time_value_by_keywords(T, rowIdx, requiredTokens, anyTokens)
    valSec = NaN;
    names = T.Properties.VariableNames;

    for c = 1:numel(names)
        nm = normalize_name_for_match(names{c});
        good = true;
        for r = 1:numel(requiredTokens)
            tok = normalize_name_for_match(requiredTokens{r});
            if ~contains(nm, tok)
                good = false;
                break;
            end
        end
        if ~good
            continue;
        end

        if ~isempty(anyTokens)
            hasAny = false;
            for a = 1:numel(anyTokens)
                tok = normalize_name_for_match(anyTokens{a});
                if contains(nm, tok)
                    hasAny = true;
                    break;
                end
            end
            if ~hasAny
                continue;
            end
        end

        candidate = T{rowIdx, c};
        valSec = parse_epoch_time_to_seconds(candidate);
        if isfinite(valSec)
            return;
        end
    end
end

function nm = normalize_name_for_match(x)
    nm = lower(char(string(x)));
    nm = regexprep(nm, '[^a-z0-9]', '');
end

function secVal = parse_epoch_time_to_seconds(x)
    secVal = NaN;

    if istable(x) || isempty(x)
        return;
    end

    if iscell(x)
        if isempty(x), return; end
        x = x{1};
    end

    if isduration(x)
        secVal = seconds(x);
        if isfinite(secVal), secVal = double(secVal); end
        return;
    end

    if isdatetime(x)
        % If an Excel time-of-day slips in as datetime, use time of day.
        secVal = seconds(timeofday(x));
        secVal = double(secVal);
        return;
    end

    if isnumeric(x)
        if isempty(x) || ~isfinite(double(x(1)))
            return;
        end
        secVal = double(x(1));
        % Heuristics for common Excel encodings.
        % 0 < x < 1 often means fraction of a day in Excel.
        if secVal > 0 && secVal < 1
            secVal = secVal * 24 * 3600;
        end
        % Very large values are usually milliseconds.
        if secVal > 1e5
            secVal = secVal / 1000;
        end
        return;
    end

    s = strtrim(char(string(x)));
    if isempty(s) || any(strcmpi(s, {'nan','na','n/a','none','missing','-'}))
        return;
    end

    % Remove common labels and units.
    sClean = lower(s);
    sClean = strrep(sClean, 'seconds', '');
    sClean = strrep(sClean, 'second',  '');
    sClean = strrep(sClean, 'secs',    '');
    sClean = strrep(sClean, 'sec',     '');
    sClean = strrep(sClean, 's',       '');
    sClean = strtrim(sClean);

    if contains(sClean, ':')
        parts = regexp(sClean, ':', 'split');
        nums = nan(size(parts));
        for i = 1:numel(parts)
            nums(i) = str2double(regexprep(parts{i}, '[^0-9\.]', ''));
        end
        if all(isfinite(nums))
            if numel(nums) == 2
                secVal = nums(1)*60 + nums(2);
            elseif numel(nums) == 3
                secVal = nums(1)*3600 + nums(2)*60 + nums(3);
            end
            return;
        end
    end

    token = regexp(sClean, '[-+]?\d*\.?\d+', 'match', 'once');
    if ~isempty(token)
        secVal = str2double(token);
        if isfinite(secVal) && secVal > 1e5
            secVal = secVal / 1000;
        end
    end
end

function tf = isduration(x)
    tf = isa(x, 'duration');
end

function epochStart = resolve_epoch_start_epochsplit(epochStartRaw, neuralTime)
    if isempty(epochStartRaw) || ~isfinite(epochStartRaw)
        epochStart = min(neuralTime, [], 'omitnan');
    else
        epochStart = epochStartRaw;
    end
end

function epochEnd = resolve_epoch_end_epochsplit(epochEndRaw, neuralTime)
    if isempty(epochEndRaw) || ~isfinite(epochEndRaw)
        epochEnd = max(neuralTime, [], 'omitnan');
    else
        epochEnd = epochEndRaw;
    end
end

function SWR_binary = build_swr_binary_epochsafe(SWR_results, TrackingTime, epochStart, epochEnd)
    SWR_binary = false(size(TrackingTime));
    if isempty(TrackingTime)
        return;
    end

    for ch = 1:numel(SWR_results)
        if ~isfield(SWR_results(ch), 'Indices') || isempty(SWR_results(ch).Indices)
            continue;
        end
        if ~isfield(SWR_results(ch), 'time') || isempty(SWR_results(ch).time)
            continue;
        end

        tSec = double(SWR_results(ch).time(:)) / 1000;
        idxMat = double(SWR_results(ch).Indices);
        idxMat(:,1) = max(idxMat(:,1), 1);
        idxMat(:,2) = min(idxMat(:,2), numel(tSec));

        swrTimes = [tSec(idxMat(:,1)), tSec(idxMat(:,2))];
        valid = swrTimes(:,2) >= epochStart & swrTimes(:,1) <= epochEnd;
        swrTimes = swrTimes(valid, :);

        for e = 1:size(swrTimes,1)
            swrStart = max(swrTimes(e,1), epochStart);
            swrEnd   = min(swrTimes(e,2), epochEnd);

            idx1 = find(TrackingTime <= swrStart, 1, 'last');
            if isempty(idx1), idx1 = 1; end

            idx2 = find(TrackingTime >= swrEnd, 1, 'first');
            if isempty(idx2), idx2 = numel(TrackingTime); end

            if idx2 < idx1
                idx2 = idx1;
            end

            SWR_binary(idx1:idx2) = true;
        end
    end
end

function [mdl, coefOut, infoOut, GLMData] = fit_and_print_combined_main_glm(GLMData)
    % One combined GLM across all valid Foraging + Memory samples.
    % Head and body speeds are independent predictors here.

    D = GLMData;

    % Remove missing/unknown task/animal rows before making categoricals.
    valid = ~ismissing(D.Task) & ~ismissing(D.Subject) & ...
            D.Task ~= "" & D.Subject ~= "" & ...
            isfinite(D.HeadSpeed) & isfinite(D.BodySpeed) & ...
            isfinite(D.RewardBody) & isfinite(D.RewardView);
    D = D(valid, :);

    % Reference order. The first category is the reference level in fitglm.
    taskCats = ["Foraging", "Memory"];
    animalPreferred = ["C", "PB", "L", "Unknown"];

    observedAnimals = unique(string(D.Subject), 'stable');
    animalCats = animalPreferred(ismember(animalPreferred, observedAnimals));
    extraAnimals = setdiff(observedAnimals, animalPreferred, 'stable');
    animalCats = [animalCats, extraAnimals'];

    Task   = categorical(string(D.Task),    taskCats);
    Animal = categorical(string(D.Subject), animalCats);

    validCat = ~isundefined(Task) & ~isundefined(Animal);
    D = D(validCat, :);
    Task = Task(validCat);
    Animal = Animal(validCat);

    SWR = logical(D.SWR);

    if numel(unique(SWR)) < 2
        error('Combined GLM cannot be fit because SWR has only one class after filtering.');
    end

    % Independent continuous predictors.
    HeadSpeedZ = safe_zscore(D.HeadSpeed);
    BodySpeedZ = safe_zscore(D.BodySpeed);

    % Binary reward predictors. Keep these as numeric 0/1 so the coefficient
    % is directly interpretable as reward-face vs other-face log-odds change.
    RewardBody = double(D.RewardBody);
    RewardView = double(D.RewardView);

    % Store the exact predictors back into GLMData for later checking/saving.
    GLMData = D;
    GLMData.Animal = Animal;
    GLMData.TaskCat = Task;
    GLMData.HeadSpeedZ = HeadSpeedZ;
    GLMData.BodySpeedZ = BodySpeedZ;

    glm_tbl = table(SWR, Animal, Task, BodySpeedZ, HeadSpeedZ, RewardBody, RewardView, ...
        'VariableNames', {'SWR','Animal','Task','BodySpeedZ','HeadSpeedZ','RewardBody','RewardView'});

    glm_formula = 'SWR ~ Animal + Task + BodySpeedZ + HeadSpeedZ + RewardBody + RewardView';

    fprintf('\n============================================================\n');
    fprintf('ONE COMBINED GLM:\n');
    fprintf('P(SWR) ~ Animal + Task + BodySpeedZ + HeadSpeedZ + RewardBody + RewardView\n');
    fprintf('BodySpeedZ and HeadSpeedZ are independent predictors, not multiplied.\n');
    fprintf('Samples = %d | SWR-positive samples = %d | Empirical P(SWR) = %.6f\n', ...
        height(glm_tbl), sum(SWR), mean(SWR));

    animalCatsCell = categories(Animal);
    taskCatsCell   = categories(Task);
    fprintf('Reference Animal: %s\n', animalCatsCell{1});
    fprintf('Reference Task:   %s\n', taskCatsCell{1});
    fprintf('------------------------------------------------------------\n');

    mdl = fitglm(glm_tbl, glm_formula, ...
        'Distribution', 'binomial', ...
        'Link', 'logit');

    coefTbl = mdl.Coefficients;
    coefOut = table( ...
        string(coefTbl.Properties.RowNames), ...
        coefTbl.Estimate, coefTbl.SE, coefTbl.tStat, coefTbl.pValue, exp(coefTbl.Estimate), ...
        'VariableNames', {'Term','Estimate_logOdds','SE','tStat','pValue','OddsRatio'});

    disp(coefOut);

    pred = mdl.Fitted.Response;
    infoOut = table( ...
        height(glm_tbl), sum(SWR), mean(SWR), mean(pred), ...
        string(glm_formula), string(animalCatsCell{1}), string(taskCatsCell{1}), ...
        'VariableNames', {'NSamples','NSWRPositiveSamples','EmpiricalSWRProbability', ...
                          'MeanPredictedProbability','Formula','ReferenceAnimal','ReferenceTask'});

    fprintf('\nKey effects from the combined model:\n');
    print_combined_key_effect(coefOut, 'Task_Memory');
    print_combined_key_effect(coefOut, 'BodySpeedZ');
    print_combined_key_effect(coefOut, 'HeadSpeedZ');
    print_combined_key_effect(coefOut, 'RewardBody');
    print_combined_key_effect(coefOut, 'RewardView');
end

function print_combined_key_effect(coefOut, termName)
    idx = coefOut.Term == string(termName);
    if any(idx)
        fprintf('%-16s beta = %+0.5f | OR = %0.4f | p = %.3g\n', ...
            termName, coefOut.Estimate_logOdds(idx), coefOut.OddsRatio(idx), coefOut.pValue(idx));
    else
        fprintf('%-16s not found. Check coefficient table row names.\n', termName);
    end
end

function [mdl, coefOut, infoOut] = fit_and_print_task_glm(GLMData, taskLabel, zscoreWithinTask)
    taskMask = GLMData.Task == taskLabel;
    D = GLMData(taskMask, :);

    if isempty(D)
        warning('No data found for task: %s', taskLabel);
        mdl = [];
        coefOut = table();
        infoOut = table(string(taskLabel), 0, 0, NaN, NaN, ...
            'VariableNames', {'Task','NSamples','NSWRPositiveSamples','EmpiricalSWRProbability','MeanPredictedProbability'});
        return;
    end

    SWR = logical(D.SWR);
    if numel(unique(SWR)) < 2
        warning('Task %s has only one SWR class. GLM cannot be fit.', taskLabel);
        mdl = [];
        coefOut = table();
        infoOut = table(string(taskLabel), height(D), sum(SWR), mean(SWR), NaN, ...
            'VariableNames', {'Task','NSamples','NSWRPositiveSamples','EmpiricalSWRProbability','MeanPredictedProbability'});
        return;
    end

    if zscoreWithinTask
        HeadSpeedZ = safe_zscore(D.HeadSpeed);
        BodySpeedZ = safe_zscore(D.BodySpeed);
    else
        HeadSpeedZ = D.HeadSpeedZ_Global;
        BodySpeedZ = D.BodySpeedZ_Global;
    end

    HeadBodyProd = HeadSpeedZ .* BodySpeedZ;
    RewardBody   = double(D.RewardBody);
    RewardView   = double(D.RewardView);

    glm_tbl = table(SWR, HeadBodyProd, RewardBody, RewardView, ...
        'VariableNames', {'SWR','HeadBodyProd','RewardBody','RewardView'});

    glm_formula = 'SWR ~ HeadBodyProd + RewardBody + RewardView';

    mdl = fitglm(glm_tbl, glm_formula, ...
        'Distribution', 'binomial', ...
        'Link', 'logit');

    coefTbl = mdl.Coefficients;
    terms = string(coefTbl.Properties.RowNames);
    coefOut = table( ...
        repmat(string(taskLabel), height(coefTbl), 1), ...
        terms, ...
        coefTbl.Estimate, coefTbl.SE, coefTbl.tStat, coefTbl.pValue, exp(coefTbl.Estimate), ...
        'VariableNames', {'Task','Term','Estimate_logOdds','SE','tStat','pValue','OddsRatio'});

    pred = mdl.Fitted.Response;
    infoOut = table(string(taskLabel), height(D), sum(SWR), mean(SWR), mean(pred), ...
        'VariableNames', {'Task','NSamples','NSWRPositiveSamples','EmpiricalSWRProbability','MeanPredictedProbability'});

    fprintf('\n============================================================\n');
    fprintf('GLM for %s: P(SWR | HeadBodyProd + RewardBody + RewardView)\n', taskLabel);
    fprintf('Samples = %d | SWR-positive samples = %d | Empirical P(SWR) = %.6f\n', ...
        height(D), sum(SWR), mean(SWR));
    fprintf('------------------------------------------------------------\n');
    disp(coefOut);

    print_key_effect(coefOut, taskLabel, 'HeadBodyProd');
    print_key_effect(coefOut, taskLabel, 'RewardBody');
    print_key_effect(coefOut, taskLabel, 'RewardView');
end

function [mdl, coefOut] = fit_and_print_task_interaction_glm(GLMData)
    D = GLMData;
    SWR = logical(D.SWR);

    Task = categorical(D.Task, ["Foraging", "Memory"]);
    HeadSpeedZ = safe_zscore(D.HeadSpeed);
    BodySpeedZ = safe_zscore(D.BodySpeed);
    HeadBodyProd = HeadSpeedZ .* BodySpeedZ;
    RewardBody = double(D.RewardBody);
    RewardView = double(D.RewardView);

    glm_tbl = table(SWR, Task, HeadBodyProd, RewardBody, RewardView, ...
        'VariableNames', {'SWR','Task','HeadBodyProd','RewardBody','RewardView'});

    glm_formula = 'SWR ~ Task*(HeadBodyProd + RewardBody + RewardView)';

    fprintf('\n============================================================\n');
    fprintf('Combined task-interaction GLM:\n');
    fprintf('P(SWR) ~ Task*(HeadBodyProd + RewardBody + RewardView)\n');
    fprintf('Reference task is Foraging; Memory terms estimate Memory-vs-Foraging differences.\n');

    mdl = fitglm(glm_tbl, glm_formula, ...
        'Distribution', 'binomial', ...
        'Link', 'logit');

    coefTbl = mdl.Coefficients;
    coefOut = table( ...
        string(coefTbl.Properties.RowNames), ...
        coefTbl.Estimate, coefTbl.SE, coefTbl.tStat, coefTbl.pValue, exp(coefTbl.Estimate), ...
        'VariableNames', {'Term','Estimate_logOdds','SE','tStat','pValue','OddsRatio'});
    disp(coefOut);
end

function z = safe_zscore(x)
    x = double(x(:));
    mu = mean(x, 'omitnan');
    sd = std(x, 'omitnan');
    if ~isfinite(sd) || sd == 0
        z = zeros(size(x));
    else
        z = (x - mu) ./ sd;
    end
end

function print_key_effect(coefOut, taskLabel, termName)
    idx = coefOut.Term == string(termName);
    if any(idx)
        fprintf('%s | %-12s beta = %+0.5f | OR = %0.4f | p = %.3g\n', ...
            taskLabel, termName, coefOut.Estimate_logOdds(idx), coefOut.OddsRatio(idx), coefOut.pValue(idx));
    else
        fprintf('%s | %-12s not found in coefficient table.\n', taskLabel, termName);
    end
end

function subj = infer_subject_from_filename(swrFile, trackingFile)
    txt = lower([char(string(swrFile)) ' ' char(string(trackingFile))]);
    if contains(txt, 'pb') || contains(txt, 'pablo')
        subj = 'PB';
    elseif contains(txt, 'celestine') || contains(txt, '_c_') || startsWith(txt, 'c')
        subj = 'C';
    elseif contains(txt, 'leopold') || contains(txt, '_l_') || startsWith(txt, 'l')
        subj = 'L';
    else
        subj = 'Unknown';
    end
end

function sessionID = infer_session_id_from_filename(swrFile, trackingFile, s)
    txt = char(string(swrFile));
    if isempty(txt)
        txt = char(string(trackingFile));
    end
    [~, nm, ~] = fileparts(txt);
    if isempty(nm)
        sessionID = sprintf('Session_%03d', s);
    else
        sessionID = nm;
    end
end
