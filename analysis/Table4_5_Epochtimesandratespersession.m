%% ============================================================
% EPOCH-AWARE PER-ANALYSIS-UNIT TABLE FOR:
%   1) Body Movement
%   2) Body Rest
%   3) State 1 = Both Body and Head Rest
%   4) State 2 = Body Rest, Head Moving
%
% OUTPUT:
%   One row per analysis unit (not per raw session), so split sessions
%   contribute separate ForagingEpoch and MemoryEpoch rows.
%
% EXPECTED WITH CURRENT DATASET:
%   ~61 rows total (30 Foraging, 31 Memory Alternation)
%
% EXPORTS:
%   - Behavior_BodyRestMove_State1_State2_EpochAware.xlsx
%   - Behavior_BodyRestMove_State1_State2_EpochAware.mat
%% ============================================================

% clear; clc; close all;

%% ---------------- USER SETTINGS ----------------
epochInfoPath   = swr_path('recording_notes.xlsx');
sessionsToSkip  = [];      % original row indices to skip manually if needed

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
analysisUnits = build_task_analysis_units_epochaware_forBodyHead( ...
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
AnalysisUnit = (1:nUnits)';

OriginalRow  = zeros(nUnits,1);
SessionID    = strings(nUnits,1);
Monkey       = strings(nUnits,1);
Task         = strings(nUnits,1);
EpochLabel   = strings(nUnits,1);
SWRFile      = strings(nUnits,1);
TrackingFile = strings(nUnits,1);
EpochStart_s = nan(nUnits,1);
EpochEnd_s   = nan(nUnits,1);
IsSplitDerived = false(nUnits,1);

% Total times
totalTime_BodyMove = zeros(nUnits,1);
totalTime_BodyRest = zeros(nUnits,1);
totalTime_State1   = zeros(nUnits,1);
totalTime_State2   = zeros(nUnits,1);

% SWR counts
swrCount_BodyMove = zeros(nUnits,1);
swrCount_BodyRest = zeros(nUnits,1);
swrCount_State1   = zeros(nUnits,1);
swrCount_State2   = zeros(nUnits,1);

% Intervals
Int_BodyMove = cell(nUnits,1);
Int_BodyRest = cell(nUnits,1);
Int_State1   = cell(nUnits,1);
Int_State2   = cell(nUnits,1);

% Durations
Dur_BodyMove = cell(nUnits,1);
Dur_BodyRest = cell(nUnits,1);
Dur_State1   = cell(nUnits,1);
Dur_State2   = cell(nUnits,1);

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

    epochStart = resolve_epoch_start_epochsplit_forBodyHead(currentUnit.epochStart, TrackingData.neural_time);
    epochEnd   = resolve_epoch_end_epochsplit_forBodyHead(currentUnit.epochEnd,   TrackingData.neural_time);

    if ~(isfinite(epochStart) && isfinite(epochEnd)) || epochEnd <= epochStart
        warning('Invalid epoch bounds for unit %d. Skipping.', u);
        continue;
    end

    OriginalRow(u)    = currentUnit.originalSessionIndex;
    SessionID(u)      = string(currentUnit.sessionID);
    Monkey(u)         = string(currentUnit.subject);
    Task(u)           = string(currentUnit.conditionLabel);
    EpochLabel(u)     = string(currentUnit.epochLabel);
    SWRFile(u)        = string(currentUnit.swrFile);
    TrackingFile(u)   = string(currentUnit.trackingFile);
    EpochStart_s(u)   = epochStart;
    EpochEnd_s(u)     = epochEnd;
    IsSplitDerived(u) = currentUnit.isSplitDerived;

    % ----- Movement / head epochs -----
    [~, ~, start_end_mov,  ~, start_end_rest, ~, ~, ~] = movrestepoch(TrackingData);
    [~, start_end_sac, ~, start_end_fix,  ~, ~, ~]    = fixsacepoch(TrackingData);

    [start_end_mov,  ~] = epochsToTime_forBodyHead(start_end_mov,  TrackingData.neural_time);
    [start_end_rest, ~] = epochsToTime_forBodyHead(start_end_rest, TrackingData.neural_time);
    [start_end_fix,  ~] = epochsToTime_forBodyHead(start_end_fix,  TrackingData.neural_time);
    [start_end_sac,  ~] = epochsToTime_forBodyHead(start_end_sac,  TrackingData.neural_time);

    start_end_mov  = clip_intervals_to_epoch_forBodyHead(start_end_mov,  epochStart, epochEnd);
    start_end_rest = clip_intervals_to_epoch_forBodyHead(start_end_rest, epochStart, epochEnd);
    start_end_fix  = clip_intervals_to_epoch_forBodyHead(start_end_fix,  epochStart, epochEnd);
    start_end_sac  = clip_intervals_to_epoch_forBodyHead(start_end_sac,  epochStart, epochEnd);

    % ----- Body move/rest -----
    Int_BodyMove{u} = start_end_mov;
    Int_BodyRest{u} = start_end_rest;

    Dur_BodyMove{u} = intervalDurations_forBodyHead(start_end_mov);
    Dur_BodyRest{u} = intervalDurations_forBodyHead(start_end_rest);

    if ~isempty(start_end_mov)
        totalTime_BodyMove(u) = sum(start_end_mov(:,2) - start_end_mov(:,1), 'omitnan');
    else
        totalTime_BodyMove(u) = 0;
    end

    if ~isempty(start_end_rest)
        totalTime_BodyRest(u) = sum(start_end_rest(:,2) - start_end_rest(:,1), 'omitnan');
    else
        totalTime_BodyRest(u) = 0;
    end

    % ----- State 1 / State 2 -----
    int1 = intersectIntervals_forBodyHead(start_end_rest, start_end_fix); % State 1
    int2 = intersectIntervals_forBodyHead(start_end_rest, start_end_sac); % State 2

    Int_State1{u} = int1;
    Int_State2{u} = int2;

    Dur_State1{u} = intervalDurations_forBodyHead(int1);
    Dur_State2{u} = intervalDurations_forBodyHead(int2);

    if ~isempty(int1)
        totalTime_State1(u) = sum(int1(:,2) - int1(:,1), 'omitnan');
    else
        totalTime_State1(u) = 0;
    end

    if ~isempty(int2)
        totalTime_State2(u) = sum(int2(:,2) - int2(:,1), 'omitnan');
    else
        totalTime_State2(u) = 0;
    end

    % ----- SWR assignment -----
    cBodyMove = 0;
    cBodyRest = 0;
    cState1   = 0;
    cState2   = 0;

    for ch = 1:numel(SWR_results)
        if isempty(SWR_results(ch)) || ~isfield(SWR_results(ch), 'Indices') || isempty(SWR_results(ch).Indices)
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
        swrTimes = swrTimes(validMask, :);

        for swrIdx = 1:size(swrTimes,1)
            swrStart = swrTimes(swrIdx,1);
            swrEnd   = swrTimes(swrIdx,2);

            % Body-level assignment
            timeInBodyMove = overlapWithIntervals_forBodyHead(swrStart, swrEnd, start_end_mov);
            timeInBodyRest = overlapWithIntervals_forBodyHead(swrStart, swrEnd, start_end_rest);

            if max([timeInBodyMove, timeInBodyRest]) > 0
                [~, idxBody] = max([timeInBodyMove, timeInBodyRest]);
                if idxBody == 1
                    cBodyMove = cBodyMove + 1;
                else
                    cBodyRest = cBodyRest + 1;
                end
            end

            % State-level assignment
            timeInState1 = overlapWithIntervals_forBodyHead(swrStart, swrEnd, int1);
            timeInState2 = overlapWithIntervals_forBodyHead(swrStart, swrEnd, int2);

            if max([timeInState1, timeInState2]) > 0
                [~, idxState] = max([timeInState1, timeInState2]);
                if idxState == 1
                    cState1 = cState1 + 1;
                else
                    cState2 = cState2 + 1;
                end
            end
        end
    end

    swrCount_BodyMove(u) = cBodyMove;
    swrCount_BodyRest(u) = cBodyRest;
    swrCount_State1(u)   = cState1;
    swrCount_State2(u)   = cState2;
end

%% ---------------- Rates ----------------
swrRate_BodyMove = swrCount_BodyMove ./ totalTime_BodyMove;
swrRate_BodyRest = swrCount_BodyRest ./ totalTime_BodyRest;
swrRate_State1   = swrCount_State1   ./ totalTime_State1;
swrRate_State2   = swrCount_State2   ./ totalTime_State2;

swrRate_BodyMove(~isfinite(swrRate_BodyMove)) = 0;
swrRate_BodyRest(~isfinite(swrRate_BodyRest)) = 0;
swrRate_State1(~isfinite(swrRate_State1))     = 0;
swrRate_State2(~isfinite(swrRate_State2))     = 0;

%% ---------------- Bout stats ----------------
SBM = computeSessionStats_forBodyHead(Dur_BodyMove);
SBR = computeSessionStats_forBodyHead(Dur_BodyRest);
S1  = computeSessionStats_forBodyHead(Dur_State1);
S2  = computeSessionStats_forBodyHead(Dur_State2);

%% ---------------- Build table ----------------
T_epochAware = table( ...
    AnalysisUnit, OriginalRow, SessionID, Monkey, Task, EpochLabel, ...
    EpochStart_s, EpochEnd_s, IsSplitDerived, SWRFile, TrackingFile, ...
    totalTime_BodyMove, totalTime_BodyRest, totalTime_State1, totalTime_State2, ...
    SBM.N, SBM.Median, SBM.Mean, SBM.Std, ...
    SBR.N, SBR.Median, SBR.Mean, SBR.Std, ...
    S1.N,  S1.Median,  S1.Mean,  S1.Std, ...
    S2.N,  S2.Median,  S2.Mean,  S2.Std, ...
    swrCount_BodyMove, swrCount_BodyRest, swrCount_State1, swrCount_State2, ...
    swrRate_BodyMove, swrRate_BodyRest, swrRate_State1, swrRate_State2);

T_epochAware.Properties.VariableNames = { ...
    'AnalysisUnit','OriginalRow','SessionID','Monkey','Task','EpochLabel', ...
    'EpochStart_s','EpochEnd_s','IsSplitDerived','SWRFile','TrackingFile', ...
    'TotalTime_BodyMove_s','TotalTime_BodyRest_s','TotalTime_State1_s','TotalTime_State2_s', ...
    'BodyMove_Nbouts','BodyMove_MedianBout_s','BodyMove_MeanBout_s','BodyMove_StdBout_s', ...
    'BodyRest_Nbouts','BodyRest_MedianBout_s','BodyRest_MeanBout_s','BodyRest_StdBout_s', ...
    'State1_Nbouts','State1_MedianBout_s','State1_MeanBout_s','State1_StdBout_s', ...
    'State2_Nbouts','State2_MedianBout_s','State2_MeanBout_s','State2_StdBout_s', ...
    'SWRcount_BodyMove','SWRcount_BodyRest','SWRcount_State1','SWRcount_State2', ...
    'SWRrate_BodyMove','SWRrate_BodyRest','SWRrate_State1','SWRrate_State2'};

disp(' ');
disp('=== EPOCH-AWARE BODY/STATE TABLE ===');
disp(T_epochAware);

fprintf('\nFinal row count: %d\n', height(T_epochAware));
fprintf('Foraging rows:   %d\n', sum(strcmpi(T_epochAware.Task,'Foraging')));
fprintf('Memory rows:     %d\n', sum(strcmpi(T_epochAware.Task,'Memory Alternation')));

%% ---------------- Export ----------------
writetable(T_epochAware, 'Behavior_BodyRestMove_State1_State2_EpochAware.xlsx');
fprintf('\nSaved: Behavior_BodyRestMove_State1_State2_EpochAware.xlsx\n');

save('Behavior_BodyRestMove_State1_State2_EpochAware.mat', ...
    'analysisUnits','T_epochAware', ...
    'Dur_BodyMove','Dur_BodyRest','Dur_State1','Dur_State2', ...
    'Int_BodyMove','Int_BodyRest','Int_State1','Int_State2', ...
    'totalTime_BodyMove','totalTime_BodyRest','totalTime_State1','totalTime_State2', ...
    'swrCount_BodyMove','swrCount_BodyRest','swrCount_State1','swrCount_State2', ...
    'swrRate_BodyMove','swrRate_BodyRest','swrRate_State1','swrRate_State2');

fprintf('Saved: Behavior_BodyRestMove_State1_State2_EpochAware.mat\n');

%% ============================================================
% HELPERS
%% ============================================================

function analysisUnits = build_task_analysis_units_epochaware_forBodyHead( ...
    swrFiles, swrPath, trackingFiles, trackingPaths, epochInfoPath, seqRanges, lateSplitRange)

    swrFiles      = make_cellstr_epochsplit_forBodyHead(swrFiles);
    trackingFiles = make_cellstr_epochsplit_forBodyHead(trackingFiles);
    trackingPaths = make_cellstr_epochsplit_forBodyHead(trackingPaths);

    if ischar(swrPath) || isstring(swrPath)
        swrPathCell = repmat({char(string(swrPath))}, numel(swrFiles), 1);
    elseif iscell(swrPath)
        swrPathCell = make_cellstr_epochsplit_forBodyHead(swrPath);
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
        sessionID = extract_session_id_epochsplit_forBodyHead(combo);
        subject   = infer_subject_epochsplit_forBodyHead(combo);

        inSeqRange      = is_in_ranges_epochsplit_forBodyHead(s, seqRanges, nSessions);
        inLateSplitZone = is_in_ranges_epochsplit_forBodyHead(s, lateSplitRange, nSessions);

        [forageStart, memoryStart] = lookup_epoch_starts_epochsplit_forBodyHead(epochMeta, sessionID);

        if ~inSeqRange
            analysisUnits(end+1) = make_task_unit_epochsplit_forBodyHead( ...
                swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                0, 'Foraging', 'ForagingFull', -inf, inf, false, s); %#ok<AGROW>
        else
            if inLateSplitZone && isfinite(forageStart) && isfinite(memoryStart) && (memoryStart > forageStart)
                analysisUnits(end+1) = make_task_unit_epochsplit_forBodyHead( ...
                    swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                    0, 'Foraging', 'ForagingEpoch', forageStart, memoryStart, true, s); %#ok<AGROW>

                analysisUnits(end+1) = make_task_unit_epochsplit_forBodyHead( ...
                    swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                    1, 'Memory Alternation', 'MemoryEpoch', memoryStart, inf, true, s); %#ok<AGROW>
            else
                analysisUnits(end+1) = make_task_unit_epochsplit_forBodyHead( ...
                    swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                    1, 'Memory Alternation', 'MemoryFull', -inf, inf, false, s); %#ok<AGROW>
            end
        end
    end
end

function unit = make_task_unit_epochsplit_forBodyHead( ...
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

function tf = is_in_ranges_epochsplit_forBodyHead(idx, ranges, nSessions)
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

function out = make_cellstr_epochsplit_forBodyHead(x)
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

function sessionID = extract_session_id_epochsplit_forBodyHead(textIn)
    tokens = regexp(char(string(textIn)), '(\d{6})', 'tokens', 'once');
    if isempty(tokens)
        sessionID = '';
    else
        sessionID = tokens{1};
    end
end

function subject = infer_subject_epochsplit_forBodyHead(textIn)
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

function [forageStart, memoryStart] = lookup_epoch_starts_epochsplit_forBodyHead(epochMeta, sessionID)
    forageStart = NaN;
    memoryStart = NaN;

    if isempty(epochMeta) || isempty(sessionID)
        return;
    end

    sessionCol = epochMeta(:,1);
    rowIdx = [];

    for r = 2:size(epochMeta,1)
        candidate = normalize_session_id_epochsplit_forBodyHead(sessionCol{r});
        if strcmp(candidate, sessionID)
            rowIdx = r;
            break;
        end
    end

    if isempty(rowIdx)
        return;
    end

    if size(epochMeta,2) >= 6
        forageStart = parse_epoch_value_epochsplit_forBodyHead(epochMeta{rowIdx,6});
    end

    if size(epochMeta,2) >= 7
        memoryStart = parse_epoch_value_epochsplit_forBodyHead(epochMeta{rowIdx,7});
    end
end

function sessionID = normalize_session_id_epochsplit_forBodyHead(val)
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

function value = parse_epoch_value_epochsplit_forBodyHead(x)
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

function epochStart = resolve_epoch_start_epochsplit_forBodyHead(epochStartIn, neural_time)
    if isempty(epochStartIn) || ~isfinite(epochStartIn)
        epochStart = neural_time(1);
    else
        epochStart = max(epochStartIn, neural_time(1));
    end
end

function epochEnd = resolve_epoch_end_epochsplit_forBodyHead(epochEndIn, neural_time)
    if isempty(epochEndIn) || ~isfinite(epochEndIn)
        epochEnd = neural_time(end);
    else
        epochEnd = min(epochEndIn, neural_time(end));
    end
end

function intervals = clip_intervals_to_epoch_forBodyHead(intervals, epochStart, epochEnd)
    if isempty(intervals)
        return;
    end

    intervals(:,1) = max(intervals(:,1), epochStart);
    intervals(:,2) = min(intervals(:,2), epochEnd);

    keep = intervals(:,2) > intervals(:,1);
    intervals = intervals(keep,:);
end

function intervals = intersectIntervals_forBodyHead(A, B)
    intervals = [];
    if isempty(A) || isempty(B), return; end
    A = sortrows(A,1);
    B = sortrows(B,1);

    i = 1; j = 1;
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

function durs = intervalDurations_forBodyHead(intervals)
    if isempty(intervals)
        durs = [];
    else
        durs = intervals(:,2) - intervals(:,1);
        durs = durs(durs > 0);
    end
end

function S = computeSessionStats_forBodyHead(DurCell)
    n = numel(DurCell);
    S.N      = zeros(n,1);
    S.Mean   = nan(n,1);
    S.Median = nan(n,1);
    S.Std    = nan(n,1);

    for k = 1:n
        x = DurCell{k};
        x = x(:);
        x = x(~isnan(x));
        S.N(k) = numel(x);
        if isempty(x), continue; end
        S.Mean(k)   = mean(x, 'omitnan');
        S.Median(k) = median(x, 'omitnan');
        S.Std(k)    = std(x, 'omitnan');
    end
end

function [E_t, mode] = epochsToTime_forBodyHead(E, neural_time)
    mode = "empty";
    E_t = [];

    if isempty(E)
        return;
    end

    E = double(E);

    if size(E,2) == 2
        % ok
    elseif size(E,1) == 2
        E = E.';
    else
        error('epochsToTime_forBodyHead expected Nx2 or 2xN matrix, got %dx%d', size(E,1), size(E,2));
    end

    E = E(all(isfinite(E),2), :);
    if isempty(E), return; end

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
        mode = "indices->time";
    elseif fracInTimeRange > 0.75
        E_t = E;
        mode = "time";
    else
        E_t = E;
        mode = "ambiguous_assumed_time";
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

function totalOverlap = overlapWithIntervals_forBodyHead(swrStart, swrEnd, intervals)
    totalOverlap = 0;
    if isempty(intervals), return; end
    for i = 1:size(intervals,1)
        totalOverlap = totalOverlap + max(0, min(swrEnd, intervals(i,2)) - max(swrStart, intervals(i,1)));
    end
end