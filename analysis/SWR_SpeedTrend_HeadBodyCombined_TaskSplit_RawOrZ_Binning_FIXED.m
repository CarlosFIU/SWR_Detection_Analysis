%% ============================================================
% BODY REST/MOVEMENT + SPEED-BIN SWR RATE ANALYSIS WITH NONLINEAR FITS
% Epoch-aware task split: Foraging vs Memory Alternation
%
% GOALS:
%   1) Split sessions into Foraging and Memory analysis units using the same
%      epoch-aware logic as previous scripts.
%   2) Compute SWR rates during Body Rest vs Body Movement using movrestepoch().
%   3) Compute occupancy-corrected SWR rate as a function of:
%        - body speed
%        - head angular speed
%        - optional combined body/head speed
%      separately for Foraging and Memory.
%   4) Fit nonlinear rate-vs-speed curves because rates may rise and then
%      decrease at higher speeds.
%
% NONLINEAR FITS:
%   For each task/metric, this script fits:
%      - Linear model:       y = b0 + b1*x
%      - Quadratic model:    y = b0 + b1*x + b2*x^2
%      - Gaussian-hump model: y = baseline + amplitude*exp(-0.5*((x-mu)/sigma)^2)
%
%   The main study-friendly output is the quadratic or Gaussian-hump fit,
%   with peak speed estimates. AIC/RMSE/R2 are exported for model comparison.
%
% IMPORTANT:
%   This script does NOT use Poisson GLM.
%   It uses weighted least-squares / nonlinear regression on binned,
%   occupancy-corrected SWR rates, with occupancy time as weights.
%
% REQUIRED WORKSPACE VARIABLES:
%   swrFiles, swrPath, trackingFiles, trackingPaths
%
% REQUIRED FUNCTIONS:
%   movrestepoch.m
%   TracVelocity.m
%   find_epochs.m
%   HeadSpeed.m
%   HeadVelocity.m
%
% SPEED UNITS:
%   Body speed from HeadVelocity() is labeled cm/s by default.
%   Head angular speed from HeadSpeed() is labeled deg/s by default.
%% ============================================================

% clear; clc; close all;

%% ---------------- USER SETTINGS ----------------
epochInfoPath   = swr_path('recording_notes.xlsx');
sessionsToSkip  = [];      % example: 35 or [12 35]

seqRanges      = [11 16; 25 49];
lateSplitRange = [25 49];

%% ----- Task options -----
analyzePooled = true;
analyzeByTask = true;
tasksToAnalyze = ["Foraging", "Memory Alternation"];

%% ----- Body rest/movement options -----
assignZeroOverlapToRest = true;
removeZeroTimeUnits = true;

%% ----- SWR event handling -----
mergeSWRsAcrossChannels = false;  % false = count each channel-detected event, matching previous exact scripts
mergeGap_s              = 0.010;  % only used if mergeSWRsAcrossChannels = true
swrSpeedSummary         = 'mean'; % 'center', 'mean', or 'median' speed during SWR

%% ----- Speed analysis options -----
speedScaleMode = 'raw';           % 'raw' or 'zscore'
baselineCorrectSpeeds = false;    % true subtracts each analysis unit's baseline before binning
baselineStatistic = 'median';     % 'median' or 'mean'
includeCombinedSpeed = true;

% Unit labels for study-ready axes/tables
bodySpeedUnitLabel = 'cm/s';
headSpeedUnitLabel = 'deg/s';
combinedSpeedUnitLabel = 'normalized units';

% Binning options
nSpeedBins = 14;
binningMethodBody = 'zero_plus_quantile';  % best for zero-heavy body speed: 'zero_plus_quantile', 'quantile', 'linear', 'percentile_linear', 'custom'
binningMethodHead = 'quantile';            % head speed is usually less zero-heavy
binningMethodCombined = 'quantile';

binPercentileRange = [1 99];               % for percentile_linear
minOccupancy_s = 1.0;
zeroBinUpperValue_body = 1e-6;             % raw body speed values <= this go in the zero/rest bin
customBodyEdges = [];                      % e.g., [0 1 2 4 8 16 32 64]
customHeadEdges = [];                      % e.g., [0 25 50 100 150 200 300 500]
customCombinedEdges = [];

% Nonlinear fitting options
fitModelsToUse = ["linear", "quadratic", "gaussian_hump"];
minBinsForFit = 5;
fitUseWeights = true;
preferModelForPlot = "quadratic";          % "best_aic", "quadratic", or "gaussian_hump"

%% ----- Plot/export settings -----
makeFigures   = true;
exportFigures = true;
exportDPI     = 600;
dotSize       = 24;
dotAlpha      = 0.55;
jitterWidth   = 0.06;
outPrefix     = 'TaskSplit_BodyRestMove_SpeedBins_NonlinearFits';

%% ---------------- SANITY CHECKS ----------------
assert(exist('swrFiles','var')==1 && exist('swrPath','var')==1, ...
    'Need swrFiles + swrPath in workspace.');
assert(exist('trackingFiles','var')==1 && exist('trackingPaths','var')==1, ...
    'Need trackingFiles + trackingPaths in workspace.');
assert(exist('movrestepoch','file')==2, ...
    'movrestepoch.m must be on the MATLAB path.');
assert(exist('HeadSpeed','file')==2, ...
    'HeadSpeed.m must be on the MATLAB path.');
assert(exist('HeadVelocity','file')==2, ...
    'HeadVelocity.m must be on the MATLAB path.');

if ischar(swrFiles), swrFiles = {swrFiles}; end
if isstring(swrFiles), swrFiles = cellstr(swrFiles); end
if ischar(trackingFiles), trackingFiles = {trackingFiles}; end
if isstring(trackingFiles), trackingFiles = cellstr(trackingFiles); end

assert(numel(swrFiles)==numel(trackingFiles), ...
    'swrFiles and trackingFiles must match 1-to-1.');
assert(numel(trackingPaths)==numel(trackingFiles), ...
    'trackingPaths must match trackingFiles.');

nSessions = numel(swrFiles);
seqRanges(:,2)      = min(seqRanges(:,2), nSessions);
lateSplitRange(:,2) = min(lateSplitRange(:,2), nSessions);

fprintf('Loaded sessions: %d\n', nSessions);
fprintf('Speed scale mode: %s\n', speedScaleMode);
fprintf('Baseline correction: %d\n', baselineCorrectSpeeds);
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
    'VariableNames', {'AnalysisUnit','OriginalSessionRow','SessionID','Monkey','Task', ...
                      'EpochLabel','EpochStart_s','EpochEnd_s','IsSplitDerived', ...
                      'SWRFile','TrackingFile'});

fprintf('\n===== Analysis Unit Summary =====\n');
disp(unitSummary);

%% ---------------- STORAGE ----------------
AnalysisUnit = (1:nUnits)';
OriginalRow  = nan(nUnits,1);
SessionID    = strings(nUnits,1);
Monkey       = strings(nUnits,1);
Task         = strings(nUnits,1);
EpochLabel   = strings(nUnits,1);
SWRFile      = strings(nUnits,1);
TrackingFile = strings(nUnits,1);
EpochStart_s = nan(nUnits,1);
EpochEnd_s   = nan(nUnits,1);

RestTime_s = zeros(nUnits,1);
MoveTime_s = zeros(nUnits,1);
RestCount  = zeros(nUnits,1);
MoveCount  = zeros(nUnits,1);
UnassignedCount = zeros(nUnits,1);
TotalSWRIntervals = zeros(nUnits,1);

EventRows = table();
BaselineRows = table();

% Occupancy samples for rate denominator
allBodySpeed = [];
allHeadSpeed = [];
allCombinedSpeed = [];
allBodyRaw = [];
allHeadRaw = [];
allDt = [];
allTask = strings(0,1);
allMonkey = strings(0,1);
allUnitID = [];

%% ============================================================
% MAIN LOOP
%% ============================================================
for u = 1:nUnits
    currentUnit = analysisUnits(u);

    fprintf('\n--- Analysis unit %d/%d | row %d | %s | %s | %s ---\n', ...
        u, nUnits, currentUnit.originalSessionIndex, currentUnit.sessionID, ...
        currentUnit.conditionLabel, currentUnit.epochLabel);

    swrMat = load(currentUnit.swrFullPath);
    trkMat = load(currentUnit.trackingFullPath);

    if ~isfield(swrMat,'SWR_results')
        warning('No SWR_results in %s. Skipping.', currentUnit.swrFile);
        continue;
    end
    SWR_results = swrMat.SWR_results;

    TrackingData = find_tracking_struct_epochsplit(trkMat);
    if isempty(TrackingData) || ~isfield(TrackingData,'neural_time') || isempty(TrackingData.neural_time)
        warning('Could not find TrackingData.neural_time in %s. Skipping.', currentUnit.trackingFile);
        continue;
    end

    neural_time = double(TrackingData.neural_time(:));

    epochStart = resolve_epoch_start_epochsplit(currentUnit.epochStart, neural_time);
    epochEnd   = resolve_epoch_end_epochsplit(currentUnit.epochEnd,   neural_time);

    if ~(isfinite(epochStart) && isfinite(epochEnd)) || epochEnd <= epochStart
        warning('Invalid epoch bounds for unit %d. Skipping.', u);
        continue;
    end

    OriginalRow(u)  = currentUnit.originalSessionIndex;
    SessionID(u)    = string(currentUnit.sessionID);
    Monkey(u)       = string(currentUnit.subject);
    Task(u)         = string(currentUnit.conditionLabel);
    EpochLabel(u)   = string(currentUnit.epochLabel);
    SWRFile(u)      = string(currentUnit.swrFile);
    TrackingFile(u) = string(currentUnit.trackingFile);
    EpochStart_s(u) = epochStart;
    EpochEnd_s(u)   = epochEnd;

    %% ----- Sampling rate -----
    if isfield(SWR_results(1), 'Samplingrate') && ~isempty(SWR_results(1).Samplingrate)
        fs = double(SWR_results(1).Samplingrate);
    else
        warning('Missing Samplingrate in SWR_results for unit %d. Using fs = 30000.', u);
        fs = 30000;
    end

    %% ----- Speeds from the same logic as GLM script -----
    try
        [tTrack, bodyRaw, headRaw, speedInfo] = get_body_head_speeds_epochaware(TrackingData, fs);
    catch ME
        warning('Could not extract speeds for unit %d: %s. Skipping speed analysis for this unit.', u, ME.message);
        tTrack = neural_time(:);
        bodyRaw = nan(size(tTrack));
        headRaw = nan(size(tTrack));
        speedInfo.bodySource = "failed";
        speedInfo.headSource = "failed";
    end

    tTrack = double(tTrack(:));
    bodyRaw = double(bodyRaw(:));
    headRaw = double(headRaw(:));

    goodSpeed = isfinite(tTrack) & isfinite(bodyRaw) & isfinite(headRaw) & ...
                tTrack >= epochStart & tTrack <= epochEnd;

    if sum(goodSpeed) >= 10
        tE = tTrack(goodSpeed);
        bRawE = bodyRaw(goodSpeed);
        hRawE = headRaw(goodSpeed);

        [tE, sortIdx] = sort(tE);
        bRawE = bRawE(sortIdx);
        hRawE = hRawE(sortIdx);

        dtE = estimate_sample_dt_epochaware(tE);

        % Choose raw or z-score scale.
        switch lower(speedScaleMode)
            case 'raw'
                bMetric = bRawE;
                hMetric = hRawE;
            case 'zscore'
                bMetric = local_zscore_epochaware(bRawE);
                hMetric = local_zscore_epochaware(hRawE);
            otherwise
                error('Unknown speedScaleMode: %s. Use raw or zscore.', speedScaleMode);
        end

        % Baseline correction per analysis unit/epoch.
        if baselineCorrectSpeeds
            switch lower(baselineStatistic)
                case 'median'
                    bBase = median(bMetric, 'omitnan');
                    hBase = median(hMetric, 'omitnan');
                case 'mean'
                    bBase = mean(bMetric, 'omitnan');
                    hBase = mean(hMetric, 'omitnan');
                otherwise
                    error('Unknown baselineStatistic: %s.', baselineStatistic);
            end
            bMetric = bMetric - bBase;
            hMetric = hMetric - hBase;
        else
            bBase = NaN;
            hBase = NaN;
        end

        if strcmpi(speedScaleMode, 'raw') && ~baselineCorrectSpeeds
            cMetric = sqrt(local_zscore_epochaware(bRawE).^2 + local_zscore_epochaware(hRawE).^2);
        else
            cMetric = sqrt(local_zscore_epochaware(bMetric).^2 + local_zscore_epochaware(hMetric).^2);
        end

        baselineRow = table();
        baselineRow.AnalysisUnit = u;
        baselineRow.OriginalRow = currentUnit.originalSessionIndex;
        baselineRow.SessionID = string(currentUnit.sessionID);
        baselineRow.Monkey = string(currentUnit.subject);
        baselineRow.Task = string(currentUnit.conditionLabel);
        baselineRow.EpochLabel = string(currentUnit.epochLabel);
        baselineRow.SpeedScaleMode = string(speedScaleMode);
        baselineRow.BaselineCorrected = baselineCorrectSpeeds;
        baselineRow.BaselineStatistic = string(baselineStatistic);
        baselineRow.BodyBaseline = bBase;
        baselineRow.HeadBaseline = hBase;
        baselineRow.BodyRawMedian = median(bRawE, 'omitnan');
        baselineRow.HeadRawMedian = median(hRawE, 'omitnan');
        baselineRow.BodyRawMean = mean(bRawE, 'omitnan');
        baselineRow.HeadRawMean = mean(hRawE, 'omitnan');
        baselineRow.BodySpeedSource = string(speedInfo.bodySource);
        baselineRow.HeadSpeedSource = string(speedInfo.headSource);
        BaselineRows = [BaselineRows; baselineRow]; %#ok<AGROW>

    else
        warning('Too few valid speed samples in unit %d. Speed-bin analysis will skip this unit.', u);
        tE = [];
        bRawE = [];
        hRawE = [];
        bMetric = [];
        hMetric = [];
        cMetric = [];
        dtE = [];
    end

    %% ----- Body rest/movement epochs -----
    try
        [~, ~, start_end_mov, ~, start_end_rest, ~, ~, ~] = movrestepoch(TrackingData);
    catch ME
        warning('movrestepoch failed for unit %d: %s. Skipping body-state assignment.', u, ME.message);
        start_end_mov = [];
        start_end_rest = [];
    end

    [start_end_mov_t,  movMode]  = epochsToTime_bodyrest(start_end_mov,  neural_time);
    [start_end_rest_t, restMode] = epochsToTime_bodyrest(start_end_rest, neural_time);

    start_end_mov_t  = clip_intervals_to_epoch_epochsplit(start_end_mov_t,  epochStart, epochEnd);
    start_end_rest_t = clip_intervals_to_epoch_epochsplit(start_end_rest_t, epochStart, epochEnd);

    MoveTime_s(u) = sum(intervalDurations(start_end_mov_t), 'omitnan');
    RestTime_s(u) = sum(intervalDurations(start_end_rest_t), 'omitnan');

    %% ----- SWR intervals -----
    swrIntervals = extract_swr_intervals_epochaware( ...
        SWR_results, epochStart, epochEnd, mergeSWRsAcrossChannels, mergeGap_s);

    nSWR = size(swrIntervals,1);
    TotalSWRIntervals(u) = nSWR;

    cRest = 0;
    cMove = 0;
    cUnassigned = 0;

    if nSWR > 0
        ev = table();
        ev.AnalysisUnit = repmat(u, nSWR, 1);
        ev.OriginalRow  = repmat(currentUnit.originalSessionIndex, nSWR, 1);
        ev.SessionID    = repmat(string(currentUnit.sessionID), nSWR, 1);
        ev.Monkey       = repmat(string(currentUnit.subject), nSWR, 1);
        ev.Task         = repmat(string(currentUnit.conditionLabel), nSWR, 1);
        ev.EpochLabel   = repmat(string(currentUnit.epochLabel), nSWR, 1);
        ev.SWRStart_s   = swrIntervals(:,1);
        ev.SWREnd_s     = swrIntervals(:,2);
        ev.SWRCenter_s  = mean(swrIntervals,2);
        ev.SWRDuration_s = swrIntervals(:,2) - swrIntervals(:,1);

        ev.RestOverlap_s = zeros(nSWR,1);
        ev.MoveOverlap_s = zeros(nSWR,1);
        ev.AssignedBodyState = strings(nSWR,1);

        ev.BodySpeedRaw_forBin = nan(nSWR,1);
        ev.HeadSpeedRaw_forBin = nan(nSWR,1);
        ev.BodySpeed_forBin = nan(nSWR,1);
        ev.HeadSpeed_forBin = nan(nSWR,1);
        ev.CombinedSpeed_forBin = nan(nSWR,1);

        for e = 1:nSWR
            swrStart = swrIntervals(e,1);
            swrEnd   = swrIntervals(e,2);
            swrCtr   = mean(swrIntervals(e,:));

            restOverlap = total_overlap_with_intervals(swrStart, swrEnd, start_end_rest_t);
            moveOverlap = total_overlap_with_intervals(swrStart, swrEnd, start_end_mov_t);

            ev.RestOverlap_s(e) = restOverlap;
            ev.MoveOverlap_s(e) = moveOverlap;

            if restOverlap == 0 && moveOverlap == 0 && ~assignZeroOverlapToRest
                cUnassigned = cUnassigned + 1;
                ev.AssignedBodyState(e) = "Unassigned";
            elseif restOverlap >= moveOverlap
                cRest = cRest + 1;
                ev.AssignedBodyState(e) = "BodyRest";
            else
                cMove = cMove + 1;
                ev.AssignedBodyState(e) = "BodyMovement";
            end

            % Extract speed during SWR if speed vectors exist.
            if ~isempty(tE)
                inSWR = tE >= swrStart & tE <= swrEnd;
                if ~any(inSWR)
                    [~, nearestIdx] = min(abs(tE - swrCtr));
                    inSWR(nearestIdx) = true;
                end

                switch lower(swrSpeedSummary)
                    case 'center'
                        ev.BodySpeedRaw_forBin(e) = interp1(tE, bRawE, swrCtr, 'linear', 'extrap');
                        ev.HeadSpeedRaw_forBin(e) = interp1(tE, hRawE, swrCtr, 'linear', 'extrap');
                        ev.BodySpeed_forBin(e) = interp1(tE, bMetric, swrCtr, 'linear', 'extrap');
                        ev.HeadSpeed_forBin(e) = interp1(tE, hMetric, swrCtr, 'linear', 'extrap');
                        ev.CombinedSpeed_forBin(e) = interp1(tE, cMetric, swrCtr, 'linear', 'extrap');
                    case 'mean'
                        ev.BodySpeedRaw_forBin(e) = mean(bRawE(inSWR), 'omitnan');
                        ev.HeadSpeedRaw_forBin(e) = mean(hRawE(inSWR), 'omitnan');
                        ev.BodySpeed_forBin(e) = mean(bMetric(inSWR), 'omitnan');
                        ev.HeadSpeed_forBin(e) = mean(hMetric(inSWR), 'omitnan');
                        ev.CombinedSpeed_forBin(e) = mean(cMetric(inSWR), 'omitnan');
                    case 'median'
                        ev.BodySpeedRaw_forBin(e) = median(bRawE(inSWR), 'omitnan');
                        ev.HeadSpeedRaw_forBin(e) = median(hRawE(inSWR), 'omitnan');
                        ev.BodySpeed_forBin(e) = median(bMetric(inSWR), 'omitnan');
                        ev.HeadSpeed_forBin(e) = median(hMetric(inSWR), 'omitnan');
                        ev.CombinedSpeed_forBin(e) = median(cMetric(inSWR), 'omitnan');
                    otherwise
                        error('Unknown swrSpeedSummary: %s.', swrSpeedSummary);
                end
            end
        end

        EventRows = [EventRows; ev]; %#ok<AGROW>
    end

    RestCount(u) = cRest;
    MoveCount(u) = cMove;
    UnassignedCount(u) = cUnassigned;

    % Store occupancy speed samples.
    if ~isempty(tE)
        allBodySpeed = [allBodySpeed; bMetric(:)]; %#ok<AGROW>
        allHeadSpeed = [allHeadSpeed; hMetric(:)]; %#ok<AGROW>
        allCombinedSpeed = [allCombinedSpeed; cMetric(:)]; %#ok<AGROW>
        allBodyRaw = [allBodyRaw; bRawE(:)]; %#ok<AGROW>
        allHeadRaw = [allHeadRaw; hRawE(:)]; %#ok<AGROW>
        allDt = [allDt; dtE(:)]; %#ok<AGROW>
        allTask = [allTask; repmat(string(currentUnit.conditionLabel), numel(tE), 1)]; %#ok<AGROW>
        allMonkey = [allMonkey; repmat(string(currentUnit.subject), numel(tE), 1)]; %#ok<AGROW>
        allUnitID = [allUnitID; repmat(u, numel(tE), 1)]; %#ok<AGROW>
    end

    fprintf('  movrestepoch modes: mov=%s | rest=%s\n', string(movMode), string(restMode));
    fprintf('  Body-state time: Rest=%.3f s | Move=%.3f s\n', RestTime_s(u), MoveTime_s(u));
    fprintf('  Body-state SWRs: Rest=%d | Move=%d | Unassigned=%d | Total=%d\n', ...
        cRest, cMove, cUnassigned, nSWR);
end

if isempty(EventRows)
    error('No SWR event rows were created. Check SWR_results and epoch bounds.');
end

%% ---------------- BODY REST/MOVEMENT RATE TABLE ----------------
RestRate_events_s = RestCount ./ RestTime_s;
MoveRate_events_s = MoveCount ./ MoveTime_s;

RestRate_events_s(~isfinite(RestRate_events_s)) = NaN;
MoveRate_events_s(~isfinite(MoveRate_events_s)) = NaN;

RateTable = table( ...
    AnalysisUnit, OriginalRow, SessionID, Monkey, Task, EpochLabel, SWRFile, TrackingFile, ...
    EpochStart_s, EpochEnd_s, ...
    RestTime_s, MoveTime_s, RestCount, MoveCount, UnassignedCount, TotalSWRIntervals, ...
    RestRate_events_s, MoveRate_events_s);

if removeZeroTimeUnits
    goodRateRows = isfinite(RateTable.RestRate_events_s) & isfinite(RateTable.MoveRate_events_s) & ...
                   RateTable.RestTime_s > 0 & RateTable.MoveTime_s > 0;
else
    goodRateRows = isfinite(RateTable.RestRate_events_s) | isfinite(RateTable.MoveRate_events_s);
end

RateTableGood = RateTable(goodRateRows,:);

PooledSummary = make_pooled_summary_bodyrest(RateTable, "All");
TaskSummary = table();

taskListRate = unique(string(RateTable.Task), 'stable');
for i = 1:numel(taskListRate)
    thisTask = taskListRate(i);
    TaskSummary = [TaskSummary; make_pooled_summary_bodyrest(RateTable(strcmpi(string(RateTable.Task), thisTask),:), thisTask)]; %#ok<AGROW>
end

Stats_All = compare_paired_rest_move_bodyrest( ...
    RateTableGood.RestRate_events_s, RateTableGood.MoveRate_events_s, "All");

Stats_ByTask = table();
for i = 1:numel(taskListRate)
    thisTask = taskListRate(i);
    Ttask = RateTableGood(strcmpi(string(RateTableGood.Task), thisTask), :);
    Stats_ByTask = [Stats_ByTask; compare_paired_rest_move_bodyrest( ...
        Ttask.RestRate_events_s, Ttask.MoveRate_events_s, thisTask)]; %#ok<AGROW>
end

disp(' ');
disp('=== Body Rest vs Body Movement rate table ===');
disp(RateTable);

disp(' ');
disp('=== Pooled total-time normalized rates ===');
disp(PooledSummary);
disp(TaskSummary);

disp(' ');
disp('=== Paired unit-level Rest vs Movement tests ===');
disp(Stats_All);
disp(Stats_ByTask);

%% ============================================================
% SPEED-BIN RATE ANALYSIS BY TASK + NONLINEAR FITTING
%% ============================================================
SpeedRateTable = table();
FitSummary = table();
FitPredictionTable = table();

groupsToRun = strings(0,1);
if analyzePooled
    groupsToRun(end+1,1) = "All";
end
if analyzeByTask
    groupsToRun = [groupsToRun; tasksToAnalyze(:)];
end

for gi = 1:numel(groupsToRun)
    groupName = groupsToRun(gi);

    if groupName == "All"
        sampleMask = true(size(allTask));
        eventMask  = true(height(EventRows),1);
    else
        sampleMask = strcmpi(allTask, groupName);
        eventMask  = strcmpi(string(EventRows.Task), groupName);
    end

    if ~any(sampleMask) || ~any(eventMask)
        warning('Skipping speed-bin group %s because samples or events are missing.', groupName);
        continue;
    end

    % Body speed bins
    Tb = build_speed_rate_table_epochaware( ...
        allBodySpeed(sampleMask), allDt(sampleMask), EventRows.BodySpeed_forBin(eventMask), ...
        nSpeedBins, binningMethodBody, minOccupancy_s, ...
        "Body speed", groupName, get_speed_axis_label("body", speedScaleMode, baselineCorrectSpeeds, bodySpeedUnitLabel), ...
        binPercentileRange, zeroBinUpperValue_body, customBodyEdges);

    % Head speed bins
    Th = build_speed_rate_table_epochaware( ...
        allHeadSpeed(sampleMask), allDt(sampleMask), EventRows.HeadSpeed_forBin(eventMask), ...
        nSpeedBins, binningMethodHead, minOccupancy_s, ...
        "Head angular speed", groupName, get_speed_axis_label("head", speedScaleMode, baselineCorrectSpeeds, headSpeedUnitLabel), ...
        binPercentileRange, NaN, customHeadEdges);

    SpeedRateTable = [SpeedRateTable; Tb; Th]; %#ok<AGROW>

    [fitB, predB] = fit_speed_rate_models_epochaware(Tb, fitModelsToUse, minBinsForFit, fitUseWeights);
    [fitH, predH] = fit_speed_rate_models_epochaware(Th, fitModelsToUse, minBinsForFit, fitUseWeights);

    FitSummary = [FitSummary; fitB; fitH]; %#ok<AGROW>
    FitPredictionTable = [FitPredictionTable; predB; predH]; %#ok<AGROW>

    if includeCombinedSpeed
        Tc = build_speed_rate_table_epochaware( ...
            allCombinedSpeed(sampleMask), allDt(sampleMask), EventRows.CombinedSpeed_forBin(eventMask), ...
            nSpeedBins, binningMethodCombined, minOccupancy_s, ...
            "Combined body/head speed", groupName, get_speed_axis_label("combined", speedScaleMode, baselineCorrectSpeeds, combinedSpeedUnitLabel), ...
            binPercentileRange, NaN, customCombinedEdges);

        SpeedRateTable = [SpeedRateTable; Tc]; %#ok<AGROW>
        [fitC, predC] = fit_speed_rate_models_epochaware(Tc, fitModelsToUse, minBinsForFit, fitUseWeights);
        FitSummary = [FitSummary; fitC]; %#ok<AGROW>
        FitPredictionTable = [FitPredictionTable; predC]; %#ok<AGROW>
    end
end

disp(' ');
disp('=== Speed-bin occupancy-corrected SWR rates ===');
disp(SpeedRateTable);

disp(' ');
disp('=== Nonlinear fit summary ===');
disp(FitSummary);

fprintf('\nReadable fit summary, preferred model = %s\n', preferModelForPlot);
print_best_fit_summary(FitSummary);

%% ============================================================
% FIGURES
%% ============================================================
if makeFigures
    restColor = [0.15 0.45 0.85];
    moveColor = [0.85 0.35 0.15];

    %% Figure 1: Body rest vs movement rates by task
    fig1 = figure('Color','w', 'Units','normalized', 'OuterPosition',[0 0 1 0.80]);
    tiledlayout(1, max(1,numel(taskListRate)), 'TileSpacing','compact', 'Padding','compact');

    for ti = 1:numel(taskListRate)
        thisTask = taskListRate(ti);
        Ttask = RateTableGood(strcmpi(string(RateTableGood.Task), thisTask), :);

        nexttile;
        hold on;

        for i = 1:height(Ttask)
            plot([1 2], [Ttask.RestRate_events_s(i), Ttask.MoveRate_events_s(i)], ...
                '-', 'Color', [0.55 0.55 0.55 0.35], 'LineWidth', 1.0);
        end

        scatter(ones(height(Ttask),1) + randn(height(Ttask),1)*jitterWidth, Ttask.RestRate_events_s, dotSize, ...
            'filled', 'MarkerFaceColor', restColor, 'MarkerFaceAlpha', dotAlpha, 'MarkerEdgeColor','k');
        scatter(2*ones(height(Ttask),1) + randn(height(Ttask),1)*jitterWidth, Ttask.MoveRate_events_s, dotSize, ...
            'filled', 'MarkerFaceColor', moveColor, 'MarkerFaceAlpha', dotAlpha, 'MarkerEdgeColor','k');

        xlim([0.5 2.5]);
        xticks([1 2]);
        xticklabels({'Body rest','Body movement'});
        ylabel('SWR rate (events/s)');
        title(string(thisTask), 'Interpreter','none');
        set(gca, 'FontSize', 14);
        grid on;

        idxStat = find(strcmpi(string(Stats_ByTask.Group), thisTask), 1);
        if ~isempty(idxStat)
            yMaxTask = max([Ttask.RestRate_events_s; Ttask.MoveRate_events_s], [], 'omitnan');
            if ~isfinite(yMaxTask) || yMaxTask <= 0, yMaxTask = 0.1; end
            ylim([0 yMaxTask*1.30]);
            text(1.5, yMaxTask*1.17, sprintf('%s, p=%.3g', Stats_ByTask.TestUsed(idxStat), Stats_ByTask.pValue(idxStat)), ...
                'HorizontalAlignment','center', 'FontSize', 11, 'BackgroundColor','w', 'EdgeColor','k');
        end

        hold off;
    end

    sgtitle('SWR rates during body rest vs body movement', 'FontSize', 18, 'FontWeight','bold');

    if exportFigures
        exportgraphics(fig1, [outPrefix '_BodyRest_vs_BodyMovement_ByTask.png'], 'Resolution', exportDPI);
    end

    %% Figure 2: Speed-bin nonlinear fits, task split
    plotGroups = groupsToRun;
    plotMetrics = ["Body speed", "Head angular speed"];
    if includeCombinedSpeed
        plotMetrics = [plotMetrics, "Combined body/head speed"];
    end

    fig2 = figure('Color','w', 'Units','normalized', 'OuterPosition',[0 0 1 1]);
    tiledlayout(numel(plotGroups), numel(plotMetrics), 'TileSpacing','compact', 'Padding','compact');

    for gi = 1:numel(plotGroups)
        for mi = 1:numel(plotMetrics)
            nexttile;
            groupName = plotGroups(gi);
            metricName = plotMetrics(mi);

            Tplot = SpeedRateTable(strcmpi(string(SpeedRateTable.Group), groupName) & ...
                                   strcmpi(string(SpeedRateTable.SpeedMetric), metricName), :);

            Fplot = FitSummary(strcmpi(string(FitSummary.Group), groupName) & ...
                               strcmpi(string(FitSummary.SpeedMetric), metricName), :);

            Pplot = FitPredictionTable(strcmpi(string(FitPredictionTable.Group), groupName) & ...
                                       strcmpi(string(FitPredictionTable.SpeedMetric), metricName), :);

            plot_speed_rate_with_nonlinear_fit(Tplot, Fplot, Pplot, preferModelForPlot);
            title(sprintf('%s | %s', groupName, metricName), 'Interpreter','none');
        end
    end

    sgtitle('Occupancy-corrected SWR rate vs speed with nonlinear fits', ...
        'FontSize', 18, 'FontWeight','bold');

    if exportFigures
        exportgraphics(fig2, [outPrefix '_SpeedBins_NonlinearFits_TaskSplit.png'], 'Resolution', exportDPI);
    end

    %% Figure 3: Raw SWR speed distributions by task
    fig3 = figure('Color','w', 'Units','normalized', 'OuterPosition',[0 0 1 0.75]);
    tiledlayout(2, max(1,numel(tasksToAnalyze)), 'TileSpacing','compact', 'Padding','compact');

    for ti = 1:numel(tasksToAnalyze)
        thisTask = tasksToAnalyze(ti);
        evTask = EventRows(strcmpi(string(EventRows.Task), thisTask), :);

        nexttile;
        histogram(evTask.BodySpeedRaw_forBin, 40, 'Normalization','probability');
        xlabel(sprintf('Body speed during SWR (%s)', bodySpeedUnitLabel));
        ylabel('Probability');
        title(sprintf('%s body speed', thisTask), 'Interpreter','none');
        set(gca,'FontSize',13);
        grid on;

        nexttile;
        histogram(evTask.HeadSpeedRaw_forBin, 40, 'Normalization','probability');
        xlabel(sprintf('Head angular speed during SWR (%s)', headSpeedUnitLabel));
        ylabel('Probability');
        title(sprintf('%s head speed', thisTask), 'Interpreter','none');
        set(gca,'FontSize',13);
        grid on;
    end

    if exportFigures
        exportgraphics(fig3, [outPrefix '_SWR_SpeedDistributions_ByTask.png'], 'Resolution', exportDPI);
    end
end

%% ---------------- EXPORT TABLES ----------------
writetable(unitSummary,        [outPrefix '_AnalysisUnits.xlsx']);
writetable(RateTable,          [outPrefix '_BodyRestMove_RateTable.xlsx']);
writetable(RateTableGood,      [outPrefix '_BodyRestMove_RateTable_ValidPairedRows.xlsx']);
writetable(EventRows,          [outPrefix '_EventRows_WithBodyStateAndSpeeds.xlsx']);
writetable(BaselineRows,       [outPrefix '_SpeedBaselines.xlsx']);
writetable(PooledSummary,      [outPrefix '_BodyRestMove_PooledSummary_All.xlsx']);
writetable(TaskSummary,        [outPrefix '_BodyRestMove_PooledSummary_ByTask.xlsx']);
writetable(Stats_All,          [outPrefix '_BodyRestMove_Stats_All.xlsx']);
writetable(Stats_ByTask,       [outPrefix '_BodyRestMove_Stats_ByTask.xlsx']);
writetable(SpeedRateTable,     [outPrefix '_SpeedBinRates_TaskSplit.xlsx']);
writetable(FitSummary,         [outPrefix '_SpeedBin_NonlinearFitSummary.xlsx']);
writetable(FitPredictionTable, [outPrefix '_SpeedBin_NonlinearFitPredictions.xlsx']);

fprintf('\nDone. Exported tables and figures using prefix: %s\n', outPrefix);

%% ============================================================
% HELPER FUNCTIONS
%% ============================================================

function TrackingData = find_tracking_struct_epochsplit(trkMat)
    TrackingData = [];
    if isfield(trkMat,'TrackingData')
        TrackingData = trkMat.TrackingData;
        return;
    end

    fn = fieldnames(trkMat);
    for k = 1:numel(fn)
        if isstruct(trkMat.(fn{k})) && isfield(trkMat.(fn{k}),'neural_time')
            TrackingData = trkMat.(fn{k});
            return;
        end
    end
end

function [t, bodySpeed, headSpeed, info] = get_body_head_speeds_epochaware(TrackingData, fs)
    t = double(TrackingData.neural_time(:));

    if nargin < 2 || isempty(fs) || ~isfinite(fs) || fs <= 0
        fs = 30000;
    end

    ang_vel = HeadSpeed(TrackingData, 1/fs, []);
    [h_vel, v_vel, r_vel] = HeadVelocity(TrackingData, 1/fs, []);

    headSpeed = abs(double(ang_vel(:)));
    bodySpeed = sqrt(double(h_vel(:)).^2 + double(v_vel(:)).^2 + double(r_vel(:)).^2);

    if numel(bodySpeed) ~= numel(t)
        bodySpeed = resample_vector_to_time_length_epochaware(bodySpeed, numel(t), 'bodySpeed');
    end
    if numel(headSpeed) ~= numel(t)
        headSpeed = resample_vector_to_time_length_epochaware(headSpeed, numel(t), 'headSpeed');
    end

    info.bodySource = sprintf('HeadVelocity(TrackingData,1/%g,[])', fs);
    info.headSource = sprintf('HeadSpeed(TrackingData,1/%g,[])', fs);
end

function vOut = resample_vector_to_time_length_epochaware(vIn, nTarget, name)
    vIn = double(vIn(:));
    if isempty(vIn)
        error('%s is empty.', name);
    end
    if numel(vIn) == nTarget
        vOut = vIn;
        return;
    end

    xOld = linspace(0,1,numel(vIn));
    xNew = linspace(0,1,nTarget);
    vOut = interp1(xOld, vIn, xNew, 'linear', 'extrap')';
    warning('%s length did not match neural_time; linearly resampled from %d to %d samples.', name, numel(vIn), nTarget);
end

function dt = estimate_sample_dt_epochaware(t)
    t = double(t(:));
    n = numel(t);
    if n < 2
        dt = 0;
        return;
    end

    d = diff(t);
    medDt = median(d(d > 0 & isfinite(d)), 'omitnan');
    if ~isfinite(medDt) || medDt <= 0
        medDt = 1;
    end

    dt = [d; medDt];
    dt(dt <= 0 | ~isfinite(dt)) = medDt;
    dt(dt > 10*medDt) = medDt;
end

function z = local_zscore_epochaware(x)
    mu = mean(x, 'omitnan');
    sig = std(x, 'omitnan');
    if ~isfinite(sig) || sig == 0
        z = zeros(size(x));
    else
        z = (x - mu) ./ sig;
    end
end

function axisLabel = get_speed_axis_label(metricType, speedScaleMode, baselineCorrected, unitLabel)
    metricType = string(metricType);
    if strcmpi(speedScaleMode, 'zscore')
        if baselineCorrected
            axisLabel = sprintf('\\Delta %s speed from baseline (z-score)', metricType);
        else
            axisLabel = sprintf('%s speed (z-score)', metricType);
        end
    else
        if baselineCorrected
            axisLabel = sprintf('\\Delta %s speed from baseline (%s)', metricType, unitLabel);
        else
            axisLabel = sprintf('%s speed (%s)', metricType, unitLabel);
        end
    end
end

function [E_t, mode] = epochsToTime_bodyrest(E, neural_time)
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
        error('epochsToTime expected Nx2 or 2xN matrix, got %dx%d.', size(E,1), size(E,2));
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

function intervals = clip_intervals_to_epoch_epochsplit(intervals, epochStart, epochEnd)
    if isempty(intervals)
        return;
    end

    intervals(:,1) = max(intervals(:,1), epochStart);
    intervals(:,2) = min(intervals(:,2), epochEnd);

    keep = intervals(:,2) > intervals(:,1);
    intervals = intervals(keep,:);
end

function durs = intervalDurations(intervals)
    if isempty(intervals)
        durs = [];
    else
        durs = intervals(:,2) - intervals(:,1);
        durs = durs(durs > 0);
    end
end

function overlapTotal = total_overlap_with_intervals(swrStart, swrEnd, intervals)
    overlapTotal = 0;
    if isempty(intervals)
        return;
    end

    overlaps = max(0, min(swrEnd, intervals(:,2)) - max(swrStart, intervals(:,1)));
    overlapTotal = sum(overlaps, 'omitnan');
end

function swrIntervals = extract_swr_intervals_epochaware(SWR_results, epochStart, epochEnd, mergeAcrossChannels, mergeGap_s)
    swrIntervals = [];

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

        thisIntervals = [tSec_ch(idxMat(:,1)), tSec_ch(idxMat(:,2))];

        good = isfinite(thisIntervals(:,1)) & isfinite(thisIntervals(:,2)) & ...
               thisIntervals(:,2) > thisIntervals(:,1) & ...
               thisIntervals(:,1) >= epochStart & thisIntervals(:,2) <= epochEnd;

        swrIntervals = [swrIntervals; thisIntervals(good,:)]; %#ok<AGROW>
    end

    if isempty(swrIntervals)
        return;
    end

    swrIntervals = sortrows(swrIntervals, 1);

    if mergeAcrossChannels
        swrIntervals = merge_intervals_epochaware(swrIntervals, mergeGap_s);
    end
end

function merged = merge_intervals_epochaware(intervals, gap_s)
    if isempty(intervals)
        merged = intervals;
        return;
    end

    intervals = sortrows(intervals,1);
    merged = intervals(1,:);

    for i = 2:size(intervals,1)
        if intervals(i,1) <= merged(end,2) + gap_s
            merged(end,2) = max(merged(end,2), intervals(i,2));
        else
            merged = [merged; intervals(i,:)]; %#ok<AGROW>
        end
    end
end

function S = make_pooled_summary_bodyrest(T, groupName)
    restTime = sum(T.RestTime_s, 'omitnan');
    moveTime = sum(T.MoveTime_s, 'omitnan');
    restCount = sum(T.RestCount, 'omitnan');
    moveCount = sum(T.MoveCount, 'omitnan');

    S = table();
    S.Group = string(groupName);
    S.nAnalysisUnits = height(T);
    S.RestTime_s = restTime;
    S.MoveTime_s = moveTime;
    S.RestCount = restCount;
    S.MoveCount = moveCount;
    S.RestRate_events_s = restCount ./ restTime;
    S.MoveRate_events_s = moveCount ./ moveTime;
    S.RestMinusMove_RateDiff = S.RestRate_events_s - S.MoveRate_events_s;
    S.RestDivMove_RateRatio = S.RestRate_events_s ./ S.MoveRate_events_s;

    if ~isfinite(S.RestRate_events_s), S.RestRate_events_s = NaN; end
    if ~isfinite(S.MoveRate_events_s), S.MoveRate_events_s = NaN; end
    if ~isfinite(S.RestDivMove_RateRatio), S.RestDivMove_RateRatio = NaN; end
end

function Stats = compare_paired_rest_move_bodyrest(restRates, moveRates, groupName)
    restRates = restRates(:);
    moveRates = moveRates(:);

    good = isfinite(restRates) & isfinite(moveRates);
    restRates = restRates(good);
    moveRates = moveRates(good);

    d = restRates - moveRates;
    nPairs = numel(d);

    pNormDiff = NaN;
    TestUsed = "insufficient data";
    pValue = NaN;
    TestStatistic = NaN;

    if nPairs >= 4 && std(d, 'omitnan') > 0
        try
            [~, pNormDiff] = lillietest(d);
        catch
            pNormDiff = NaN;
        end
    end

    if nPairs < 2
        TestUsed = "insufficient data";
    elseif all(d == 0)
        TestUsed = "all differences zero";
        pValue = 1;
        TestStatistic = 0;
    else
        diffNormal = isfinite(pNormDiff) && pNormDiff > 0.05;

        if diffNormal
            [~, pValue, ~, stats] = ttest(restRates, moveRates);
            TestUsed = "paired ttest";
            TestStatistic = stats.tstat;
        else
            [pValue, ~, stats] = signrank(restRates, moveRates);
            TestUsed = "signrank";
            if isfield(stats,'signedrank')
                TestStatistic = stats.signedrank;
            elseif isfield(stats,'zval')
                TestStatistic = stats.zval;
            end
        end
    end

    Stats = table();
    Stats.Group = string(groupName);
    Stats.nPairs = nPairs;
    Stats.Rest_mean = mean(restRates, 'omitnan');
    Stats.Rest_median = median(restRates, 'omitnan');
    Stats.Rest_std = std(restRates, 'omitnan');
    Stats.Move_mean = mean(moveRates, 'omitnan');
    Stats.Move_median = median(moveRates, 'omitnan');
    Stats.Move_std = std(moveRates, 'omitnan');
    Stats.RestMinusMove_mean = mean(d, 'omitnan');
    Stats.RestMinusMove_median = median(d, 'omitnan');
    Stats.RestDivMove_medianRatio = median(restRates ./ moveRates, 'omitnan');
    Stats.normP_diff = pNormDiff;
    Stats.TestUsed = TestUsed;
    Stats.pValue = pValue;
    Stats.TestStatistic = TestStatistic;
end

function T = build_speed_rate_table_epochaware(sampleSpeed, sampleDt, eventSpeed, nBins, binningMethod, minOccupancy_s, metricName, groupName, xAxisLabel, percentileRange, zeroUpper, customEdges)
    sampleSpeed = sampleSpeed(:);
    sampleDt = sampleDt(:);
    eventSpeed = eventSpeed(:);

    goodS = isfinite(sampleSpeed) & isfinite(sampleDt) & sampleDt > 0;
    sampleSpeed = sampleSpeed(goodS);
    sampleDt = sampleDt(goodS);
    eventSpeed = eventSpeed(isfinite(eventSpeed));

    if isempty(sampleSpeed)
        error('No valid samples for %s | %s.', metricName, groupName);
    end

    edges = make_speed_bin_edges_epochaware(sampleSpeed, nBins, binningMethod, percentileRange, zeroUpper, customEdges);
    nActualBins = numel(edges) - 1;

    SpeedMetric = strings(nActualBins,1);
    Group = strings(nActualBins,1);
    XAxisLabel = strings(nActualBins,1);
    Bin = (1:nActualBins)';
    BinStart = edges(1:end-1)';
    BinEnd = edges(2:end)';
    BinCenter = (BinStart + BinEnd) ./ 2;
    BinMedianSampleSpeed = nan(nActualBins,1);
    Occupancy_s = zeros(nActualBins,1);
    SWRCount = zeros(nActualBins,1);
    SWRRate_events_s = nan(nActualBins,1);

    [~,~,sampleBin] = histcounts(sampleSpeed, edges);
    [~,~,eventBin]  = histcounts(eventSpeed, edges);

    for b = 1:nActualBins
        SpeedMetric(b) = string(metricName);
        Group(b) = string(groupName);
        XAxisLabel(b) = string(xAxisLabel);
        sampleInBin = sampleBin == b;
        Occupancy_s(b) = sum(sampleDt(sampleInBin), 'omitnan');
        SWRCount(b) = sum(eventBin == b);
        if any(sampleInBin)
            BinMedianSampleSpeed(b) = median(sampleSpeed(sampleInBin), 'omitnan');
        else
            BinMedianSampleSpeed(b) = BinCenter(b);
        end
        if Occupancy_s(b) >= minOccupancy_s
            SWRRate_events_s(b) = SWRCount(b) ./ Occupancy_s(b);
        end
    end

    TrendX = BinMedianSampleSpeed;
    T = table(SpeedMetric, Group, XAxisLabel, Bin, BinStart, BinEnd, BinCenter, ...
        BinMedianSampleSpeed, TrendX, Occupancy_s, SWRCount, SWRRate_events_s);
end

function edges = make_speed_bin_edges_epochaware(sampleSpeed, nBins, binningMethod, percentileRange, zeroUpper, customEdges)
    sampleSpeed = sampleSpeed(:);
    sampleSpeed = sampleSpeed(isfinite(sampleSpeed));

    if isempty(sampleSpeed)
        edges = [0 1];
        return;
    end

    switch lower(string(binningMethod))
        case "custom"
            edges = customEdges(:)';
            if isempty(edges) || numel(edges) < 2
                error('Custom edges requested, but customEdges has fewer than 2 values.');
            end

        case "quantile"
            q = linspace(0,1,nBins+1);
            edges = quantile(sampleSpeed, q);
            edges = unique(edges, 'stable');
            if numel(edges) < 3
                edges = linspace(min(sampleSpeed), max(sampleSpeed), nBins+1);
            end

        case "zero_plus_quantile"
            if ~isfinite(zeroUpper)
                zeroUpper = 0;
            end
            zeroMask = sampleSpeed <= zeroUpper;
            positiveVals = sampleSpeed(~zeroMask);
            if isempty(positiveVals) || numel(unique(positiveVals)) < 3
                edges = linspace(min(sampleSpeed), max(sampleSpeed), nBins+1);
            else
                qEdges = quantile(positiveVals, linspace(0,1,nBins));
                edges = unique([min(sampleSpeed), zeroUpper, qEdges], 'stable');
                edges = sort(edges);
                if numel(edges) < 3
                    edges = linspace(min(sampleSpeed), max(sampleSpeed), nBins+1);
                end
            end

        case "percentile_linear"
            lo = prctile(sampleSpeed, percentileRange(1));
            hi = prctile(sampleSpeed, percentileRange(2));
            if ~isfinite(lo) || ~isfinite(hi) || hi <= lo
                lo = min(sampleSpeed);
                hi = max(sampleSpeed);
            end
            edges = linspace(lo, hi, nBins+1);

        case "linear"
            edges = linspace(min(sampleSpeed), max(sampleSpeed), nBins+1);

        otherwise
            error('Unknown binningMethod: %s', binningMethod);
    end

    edges = edges(isfinite(edges));
    edges = unique(edges, 'stable');
    edges = sort(edges);

    if numel(edges) < 2 || edges(end) <= edges(1)
        edges = [min(sampleSpeed), max(sampleSpeed)];
        if edges(2) <= edges(1)
            edges = edges(1) + [-0.5 0.5];
        end
    end

    epsVal = max(eps(max(abs(edges))), 1e-9);
    edges(1) = edges(1) - epsVal;
    edges(end) = edges(end) + epsVal;
end

function [FitSummary, PredTable] = fit_speed_rate_models_epochaware(T, modelsToUse, minBinsForFit, useWeights)
    good = isfinite(T.TrendX) & isfinite(T.SWRRate_events_s) & ...
           isfinite(T.Occupancy_s) & T.Occupancy_s > 0;

    x = T.TrendX(good);
    y = T.SWRRate_events_s(good);
    w = T.Occupancy_s(good);

    metricName = string(T.SpeedMetric(find(good,1,'first')));
    groupName  = string(T.Group(find(good,1,'first')));
    xLabel = string(T.XAxisLabel(find(good,1,'first')));

    FitSummary = table();
    PredTable = table();

    if numel(x) < minBinsForFit || std(x) == 0 || all(~isfinite(y))
        for m = 1:numel(modelsToUse)
            FitSummary = [FitSummary; blank_fit_row(metricName, groupName, xLabel, modelsToUse(m), numel(x))]; %#ok<AGROW>
        end
        return;
    end

    xGrid = linspace(min(x), max(x), 250)';

    for m = 1:numel(modelsToUse)
        modelName = string(modelsToUse(m));

        try
            [coef, yhat, yGrid, fitStats, peakX, peakY] = fit_one_model_epochaware(x, y, w, xGrid, modelName, useWeights);

            row = table();
            row.SpeedMetric = metricName;
            row.Group = groupName;
            row.XAxisLabel = xLabel;
            row.ModelName = modelName;
            row.nBinsUsed = numel(x);
            row.AIC = fitStats.AIC;
            row.BIC = fitStats.BIC;
            row.RMSE = fitStats.RMSE;
            row.R2 = fitStats.R2;
            row.PeakX = peakX;
            row.PeakY = peakY;
            row.Coef1 = get_coef_safe(coef,1);
            row.Coef2 = get_coef_safe(coef,2);
            row.Coef3 = get_coef_safe(coef,3);
            row.Coef4 = get_coef_safe(coef,4);
            row.FitSucceeded = true;

            FitSummary = [FitSummary; row]; %#ok<AGROW>

            pred = table();
            pred.SpeedMetric = repmat(metricName, numel(xGrid), 1);
            pred.Group = repmat(groupName, numel(xGrid), 1);
            pred.XAxisLabel = repmat(xLabel, numel(xGrid), 1);
            pred.ModelName = repmat(modelName, numel(xGrid), 1);
            pred.X = xGrid;
            pred.PredictedRate = yGrid;
            PredTable = [PredTable; pred]; %#ok<AGROW>

        catch ME
            warning('Fit failed for %s | %s | %s: %s', groupName, metricName, modelName, ME.message);
            FitSummary = [FitSummary; blank_fit_row(metricName, groupName, xLabel, modelName, numel(x))]; %#ok<AGROW>
        end
    end
end

function row = blank_fit_row(metricName, groupName, xLabel, modelName, nBins)
    row = table();
    row.SpeedMetric = string(metricName);
    row.Group = string(groupName);
    row.XAxisLabel = string(xLabel);
    row.ModelName = string(modelName);
    row.nBinsUsed = nBins;
    row.AIC = NaN;
    row.BIC = NaN;
    row.RMSE = NaN;
    row.R2 = NaN;
    row.PeakX = NaN;
    row.PeakY = NaN;
    row.Coef1 = NaN;
    row.Coef2 = NaN;
    row.Coef3 = NaN;
    row.Coef4 = NaN;
    row.FitSucceeded = false;
end

function [coef, yhat, yGrid, fitStats, peakX, peakY] = fit_one_model_epochaware(x, y, w, xGrid, modelName, useWeights)
    x = x(:);
    y = y(:);
    w = w(:);

    if ~useWeights
        w = ones(size(w));
    end

    w = w ./ mean(w, 'omitnan');
    w(~isfinite(w) | w <= 0) = 1;

    switch lower(string(modelName))
        case "linear"
            X = [ones(size(x)), x];
            coef = weighted_lm_epochaware(X, y, w);
            yhat = X * coef;
            yGrid = [ones(size(xGrid)), xGrid] * coef;

            if coef(2) > 0
                [peakY, idx] = max(yGrid);
            else
                [peakY, idx] = min(yGrid);
            end
            peakX = xGrid(idx);

        case "quadratic"
            X = [ones(size(x)), x, x.^2];
            coef = weighted_lm_epochaware(X, y, w);
            yhat = X * coef;
            yGrid = [ones(size(xGrid)), xGrid, xGrid.^2] * coef;

            if coef(3) < 0
                peakX = -coef(2) / (2*coef(3));
                peakX = min(max(peakX, min(xGrid)), max(xGrid));
                peakY = coef(1) + coef(2)*peakX + coef(3)*peakX^2;
            else
                [peakY, idx] = max(yGrid);
                peakX = xGrid(idx);
            end

        case "gaussian_hump"
            % y = baseline + amplitude * exp(-0.5*((x-mu)/sigma)^2)
            baseline0 = max(0, min(y));
            amp0 = max(y) - baseline0;
            if ~isfinite(amp0) || amp0 <= 0
                amp0 = max(y);
            end
            [~, idxMax] = max(y);
            mu0 = x(idxMax);
            sig0 = max(std(x), range(x)/4);
            if ~isfinite(sig0) || sig0 <= 0
                sig0 = 1;
            end

            beta0 = [baseline0, amp0, mu0, sig0];

            modelfun = @(b,xx) b(1) + abs(b(2)) .* exp(-0.5 .* ((xx - b(3)) ./ max(abs(b(4)), eps)).^2);

            opts = statset('nlinfit');
            opts.RobustWgtFun = [];
            coef = nlinfit(x, y, modelfun, beta0, opts, 'Weights', w);

            yhat = modelfun(coef, x);
            yGrid = modelfun(coef, xGrid);

            peakX = coef(3);
            peakX = min(max(peakX, min(xGrid)), max(xGrid));
            peakY = modelfun(coef, peakX);

        otherwise
            error('Unknown modelName: %s.', modelName);
    end

    fitStats = regression_fit_stats_epochaware(y, yhat, w, numel(coef));
end

function coef = weighted_lm_epochaware(X, y, w)
    sw = sqrt(w(:));
    Xw = X .* sw;
    yw = y(:) .* sw;
    coef = Xw \ yw;
end

function stats = regression_fit_stats_epochaware(y, yhat, w, k)
    y = y(:);
    yhat = yhat(:);
    w = w(:);

    good = isfinite(y) & isfinite(yhat) & isfinite(w) & w > 0;
    y = y(good);
    yhat = yhat(good);
    w = w(good);

    n = numel(y);
    resid = y - yhat;

    SSE = sum(w .* resid.^2, 'omitnan');
    RMSE = sqrt(mean(resid.^2, 'omitnan'));

    ybar = sum(w .* y, 'omitnan') ./ sum(w, 'omitnan');
    SST = sum(w .* (y - ybar).^2, 'omitnan');

    if SST > 0
        R2 = 1 - SSE/SST;
    else
        R2 = NaN;
    end

    if n > 0 && SSE > 0
        AIC = n*log(SSE/n) + 2*k;
        BIC = n*log(SSE/n) + k*log(n);
    else
        AIC = NaN;
        BIC = NaN;
    end

    stats.SSE = SSE;
    stats.RMSE = RMSE;
    stats.R2 = R2;
    stats.AIC = AIC;
    stats.BIC = BIC;
end

function c = get_coef_safe(coef, idx)
    if numel(coef) >= idx
        c = coef(idx);
    else
        c = NaN;
    end
end

function plot_speed_rate_with_nonlinear_fit(Tplot, Fplot, Pplot, preferModel)
    if isempty(Tplot)
        text(0.5, 0.5, 'No data', 'HorizontalAlignment','center');
        axis off;
        return;
    end

    good = isfinite(Tplot.TrendX) & isfinite(Tplot.SWRRate_events_s) & Tplot.Occupancy_s > 0;
    x = Tplot.TrendX(good);
    y = Tplot.SWRRate_events_s(good);
    w = Tplot.Occupancy_s(good);

    if isempty(x)
        text(0.5, 0.5, 'No valid bins', 'HorizontalAlignment','center');
        axis off;
        return;
    end

    scatter(x, y, max(35, 30 + 250*w./max(w)), 'filled', ...
        'MarkerFaceAlpha', 0.70, 'MarkerEdgeColor','k');
    hold on;

    modelToPlot = choose_model_to_plot(Fplot, preferModel);
    Pmodel = Pplot(strcmpi(string(Pplot.ModelName), modelToPlot), :);
    Fmodel = Fplot(strcmpi(string(Fplot.ModelName), modelToPlot), :);

    if ~isempty(Pmodel)
        plot(Pmodel.X, Pmodel.PredictedRate, 'k-', 'LineWidth', 2.5);
    end

    xlabel(string(Tplot.XAxisLabel(1)), 'Interpreter','tex');
    ylabel('SWR rate (events/s)');
    grid on;
    set(gca, 'FontSize', 12);

    if ~isempty(Fmodel)
        txt = sprintf('%s\nR^2=%.3f, RMSE=%.4f\npeak=%.3g', ...
            string(modelToPlot), Fmodel.R2(1), Fmodel.RMSE(1), Fmodel.PeakX(1));
        xl = xlim;
        yl = ylim;
        text(xl(1)+0.04*range(xl), yl(2)-0.12*range(yl), txt, ...
            'FontSize', 10, 'BackgroundColor','w', 'EdgeColor','k', 'Interpreter','none');
    end

    hold off;
end

function modelToPlot = choose_model_to_plot(Fplot, preferModel)
    modelToPlot = "";
    Fgood = Fplot(Fplot.FitSucceeded & isfinite(Fplot.AIC), :);

    if isempty(Fplot)
        return;
    end

    if strcmpi(preferModel, "best_aic")
        if ~isempty(Fgood)
            [~, idx] = min(Fgood.AIC);
            modelToPlot = string(Fgood.ModelName(idx));
            return;
        end
    else
        idx = find(strcmpi(string(Fplot.ModelName), preferModel) & Fplot.FitSucceeded, 1);
        if ~isempty(idx)
            modelToPlot = string(Fplot.ModelName(idx));
            return;
        end
    end

    if ~isempty(Fgood)
        [~, idx] = min(Fgood.AIC);
        modelToPlot = string(Fgood.ModelName(idx));
    else
        modelToPlot = string(Fplot.ModelName(1));
    end
end

function print_best_fit_summary(FitSummary)
    if isempty(FitSummary)
        return;
    end

    groups = unique(string(FitSummary.Group), 'stable');
    metrics = unique(string(FitSummary.SpeedMetric), 'stable');

    for g = 1:numel(groups)
        for m = 1:numel(metrics)
            rows = FitSummary(strcmpi(string(FitSummary.Group), groups(g)) & ...
                              strcmpi(string(FitSummary.SpeedMetric), metrics(m)) & ...
                              FitSummary.FitSucceeded & isfinite(FitSummary.AIC), :);
            if isempty(rows)
                fprintf('%s | %s: no successful fit\n', groups(g), metrics(m));
                continue;
            end
            [~, idx] = min(rows.AIC);
            r = rows(idx,:);
            fprintf('%s | %s: best AIC model=%s | R2=%.3f | RMSE=%.4f | peakX=%.4g | peakY=%.4g\n', ...
                r.Group, r.SpeedMetric, r.ModelName, r.R2, r.RMSE, r.PeakX, r.PeakY);
        end
    end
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
            warning('Could not read epoch split file: %s.', epochInfoPath);
        end
    else
        warning('Epoch split file not found: %s.', epochInfoPath);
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
            analysisUnits(end+1) = make_task_unit_epochsplit( ...
                swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                0, 'Foraging', 'ForagingFull', -inf, inf, false, s); %#ok<AGROW>

        else
            if inLateSplitZone && isfinite(forageStart) && isfinite(memoryStart) && (memoryStart > forageStart)
                analysisUnits(end+1) = make_task_unit_epochsplit( ...
                    swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                    0, 'Foraging', 'ForagingEpoch', forageStart, memoryStart, true, s); %#ok<AGROW>

                analysisUnits(end+1) = make_task_unit_epochsplit( ...
                    swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                    1, 'Memory Alternation', 'MemoryEpoch', memoryStart, inf, true, s); %#ok<AGROW>
            else
                analysisUnits(end+1) = make_task_unit_epochsplit( ...
                    swrName, swrDir, trackName, trackPath, sessionID, subject, ...
                    1, 'Memory Alternation', 'MemoryFull', -inf, inf, false, s); %#ok<AGROW>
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
