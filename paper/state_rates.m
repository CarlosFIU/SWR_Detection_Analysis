function T_taskCompare = state_rates()
%STATE_RATES Compute per-epoch SWR counts, occupancy, rates and selectivity.
% Use the original 49-row order. See README.md for the required MAT fields.
C = swr_catalogue();
swrFiles = C.swrFiles; swrPath = C.swrPath;
trackingFiles = C.trackingFiles; trackingPaths = C.trackingPaths;
assert(numel(swrFiles)==49, 'The study task map requires the ordered 49-session catalogue.');
epochInfoPath = swr_path('recording_notes.xlsx');
assert(isfile(epochInfoPath),'Missing recording_notes.xlsx in the data root.');
sessionsToSkip  = [35];      % original row indices to skip manually, e.g. 35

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

%% ---------------- STORAGE ----------------
totalTime_State1 = zeros(nUnits,1);
totalTime_State2 = zeros(nUnits,1);
totalTime_State3 = zeros(nUnits,1);

count_State1 = zeros(nUnits,1);
count_State2 = zeros(nUnits,1);
count_State3 = zeros(nUnits,1);

Dur_State1 = cell(nUnits,1);
Dur_State2 = cell(nUnits,1);
Dur_State3 = cell(nUnits,1);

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

    % ----- Movement / head epochs -----
    [~, ~, start_end_mov,  ~, start_end_rest, ~, ~, ~] = movrestepoch(TrackingData);
    [~, start_end_sac, ~, start_end_fix,  ~, ~, ~]    = fixsacepoch(TrackingData);

    [start_end_mov,  ~] = epochsToTime(start_end_mov,  TrackingData.neural_time);
    [start_end_rest, ~] = epochsToTime(start_end_rest, TrackingData.neural_time);
    [start_end_fix,  ~] = epochsToTime(start_end_fix,  TrackingData.neural_time);
    [start_end_sac,  ~] = epochsToTime(start_end_sac,  TrackingData.neural_time);

    start_end_mov  = clip_intervals_to_epoch_epochsplit(start_end_mov,  epochStart, epochEnd);
    start_end_rest = clip_intervals_to_epoch_epochsplit(start_end_rest, epochStart, epochEnd);
    start_end_fix  = clip_intervals_to_epoch_epochsplit(start_end_fix,  epochStart, epochEnd);
    start_end_sac  = clip_intervals_to_epoch_epochsplit(start_end_sac,  epochStart, epochEnd);

    % ----- State durations -----
    computeOverlap = @(A, B) sum(max(0, min(A(:,2), B(:,2)') - max(A(:,1), B(:,1)')), 'all');

    if ~isempty(start_end_fix) && ~isempty(start_end_rest)
        totalTime_State1(u) = computeOverlap(start_end_rest, start_end_fix);
    else
        totalTime_State1(u) = 0;
    end

    if ~isempty(start_end_sac) && ~isempty(start_end_rest)
        totalTime_State2(u) = computeOverlap(start_end_rest, start_end_sac);
    else
        totalTime_State2(u) = 0;
    end

    if ~isempty(start_end_mov)
        totalTime_State3(u) = sum(start_end_mov(:,2) - start_end_mov(:,1), 'omitnan');
    else
        totalTime_State3(u) = 0;
    end

    % Bout durations
    int1 = intersectIntervals(start_end_rest, start_end_fix);
    int2 = intersectIntervals(start_end_rest, start_end_sac);
    int3 = start_end_mov;

    Dur_State1{u} = intervalDurations(int1);
    Dur_State2{u} = intervalDurations(int2);
    Dur_State3{u} = intervalDurations(int3);

    % ----- SWR event assignment -----
    minTime = epochStart;
    maxTime = epochEnd;

    c1 = 0;
    c2 = 0;
    c3 = 0;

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

        validMask = (swrTimes(:,1) >= minTime) & (swrTimes(:,2) <= maxTime);
        swrTimes = swrTimes(validMask,:);

        for swrIdx = 1:size(swrTimes,1)
            swrStart = swrTimes(swrIdx,1);
            swrEnd   = swrTimes(swrIdx,2);

            timeInState1 = 0;
            timeInState2 = 0;
            timeInState3 = 0;

            % ---- State 1: Rest + Fixation ----
            for i = 1:size(start_end_rest,1)
                for j = 1:size(start_end_fix,1)
                    overlap    = max(0, min(start_end_rest(i,2), start_end_fix(j,2)) - max(start_end_rest(i,1), start_end_fix(j,1)));
                    overlapSWR = max(0, min(swrEnd, start_end_rest(i,2)) - max(swrStart, start_end_rest(i,1)));

                    if overlap > 0 && overlapSWR > 0
                        timeInState1 = timeInState1 + min(overlap, overlapSWR);
                    end
                end
            end

            % ---- State 2: Rest + Saccade ----
            for i = 1:size(start_end_rest,1)
                for j = 1:size(start_end_sac,1)
                    overlap    = max(0, min(start_end_rest(i,2), start_end_sac(j,2)) - max(start_end_rest(i,1), start_end_sac(j,1)));
                    overlapSWR = max(0, min(swrEnd, start_end_rest(i,2)) - max(swrStart, start_end_rest(i,1)));

                    if overlap > 0 && overlapSWR > 0
                        timeInState2 = timeInState2 + min(overlap, overlapSWR);
                    end
                end
            end

            % ---- State 3: Any moving-body overlap ----
            for i = 1:size(start_end_mov,1)
                overlapSWR = max(0, min(swrEnd, start_end_mov(i,2)) - max(swrStart, start_end_mov(i,1)));

                if overlapSWR > 0
                    timeInState3 = timeInState3 + overlapSWR;
                end
            end

            [~, categoryIdx] = max([timeInState1, timeInState2, timeInState3]);

            if categoryIdx == 1
                c1 = c1 + 1;
            elseif categoryIdx == 2
                c2 = c2 + 1;
            elseif categoryIdx == 3
                c3 = c3 + 1;
            end
        end
    end

    count_State1(u) = c1;
    count_State2(u) = c2;
    count_State3(u) = c3;

    fprintf('  Original counts: S1=%d | S2=%d | S3=%d\n', c1, c2, c3);
    fprintf('  Combined counts: BodyRest=%d | BodyMove=%d\n', c1 + c2, c3);
end

%% ---------------- Original Rates ----------------
rate_State1 = count_State1 ./ totalTime_State1;
rate_State2 = count_State2 ./ totalTime_State2;
rate_State3 = count_State3 ./ totalTime_State3;

rate_State1(~isfinite(rate_State1)) = 0;
rate_State2(~isfinite(rate_State2)) = 0;
rate_State3(~isfinite(rate_State3)) = 0;

%% ---------------- Combine States ----------------
totalTime_BodyRest = totalTime_State1 + totalTime_State2;
totalTime_BodyMove = totalTime_State3;

count_BodyRest = count_State1 + count_State2;
count_BodyMove = count_State3;

rate_BodyRest = count_BodyRest ./ totalTime_BodyRest;
rate_BodyMove = count_BodyMove ./ totalTime_BodyMove;

rate_BodyRest(~isfinite(rate_BodyRest)) = 0;
rate_BodyMove(~isfinite(rate_BodyMove)) = 0;

%% ---------------- Rest vs Movement index ----------------
% One index per analysis unit (i.e., one per task session / split epoch)
rateIndex_RestVsMove = (rate_BodyRest - rate_BodyMove) ./ (rate_BodyRest + rate_BodyMove);
zeroDenMask = (rate_BodyRest + rate_BodyMove) == 0;
rateIndex_RestVsMove(zeroDenMask) = NaN;

Dur_BodyRest = cell(nUnits,1);
Dur_BodyMove = Dur_State3;

for u = 1:nUnits
    Dur_BodyRest{u} = [Dur_State1{u}(:); Dur_State2{u}(:)];
end

%% ---------------- Table ----------------
T_taskCompare = table( ...
    (1:nUnits)', OriginalRow, SessionID, Monkey, Task, EpochLabel, SWRFile, TrackingFile, EpochStart_s, EpochEnd_s, ...
    totalTime_BodyRest, totalTime_BodyMove, ...
    count_BodyRest, count_BodyMove, ...
    rate_BodyRest, rate_BodyMove, rateIndex_RestVsMove, ...
    totalTime_State1, totalTime_State2, totalTime_State3, ...
    count_State1, count_State2, count_State3, ...
    rate_State1, rate_State2, rate_State3, ...
    'VariableNames', {'AnalysisUnit','OriginalRow','SessionID','Monkey','Task','EpochLabel','SWRFile','TrackingFile','EpochStart_s','EpochEnd_s', ...
                      'BodyRestTime_s','BodyMoveTime_s', ...
                      'BodyRestCount','BodyMoveCount', ...
                      'BodyRestRate','BodyMoveRate','RestMoveIndex', ...
                      'State1Time_s','State2Time_s','State3Time_s', ...
                      'State1Count','State2Count','State3Count', ...
                      'State1Rate','State2Rate','State3Rate'});
rateIndex_State12 = (rate_State1 - rate_State2) ./ (rate_State1 + rate_State2);
zeroDenMask = (rate_State1 + rate_State2) == 0;
rateIndex_State12(zeroDenMask) = NaN;
T_taskCompare.HeadIndex = rateIndex_State12;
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

