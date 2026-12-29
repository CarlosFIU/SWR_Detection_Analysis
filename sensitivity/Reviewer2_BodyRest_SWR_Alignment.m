%% Reviewer 2: classify already-detected SWRs by body rest or body movement
% Follows Figure1C_AHSvsTS_during_bodymovementepochs and
% Figure3D_BodyTrace_SWRRates conventions: movrestepoch -> neural_time ->
% SWR_results(ch).time/1000. No events are redetected.

clear; clc;
thisDir = fileparts(mfilename('fullpath'));
outDir = fullfile(thisDir, 'Reviewer2_body_state_SWR_alignment_output');
if ~exist(outDir, 'dir'); mkdir(outDir); end

[swrFiles, swrPath] = uigetfile({'*.mat','SWR result MAT files (*.mat)'}, ...
    'Select processed SWR result files', 'MultiSelect','on');
if isequal(swrFiles,0); return; end
[trackingFiles, trackingPath] = uigetfile({'*.mat','Tracking MAT files (*.mat)'}, ...
    'Select matching tracking files in the same order', 'MultiSelect','on');
if isequal(trackingFiles,0); return; end
if ischar(swrFiles); swrFiles = {swrFiles}; end
if ischar(trackingFiles); trackingFiles = {trackingFiles}; end
assert(numel(swrFiles)==numel(trackingFiles), ...
    'Select exactly one tracking file for every selected SWR file.');

allEvents = table(); allIntervals = table();
for s = 1:numel(swrFiles)
    [eventRows, intervalRows] = alignSession(fullfile(swrPath,swrFiles{s}), ...
        fullfile(trackingPath,trackingFiles{s}), swrFiles{s}, trackingFiles{s});
    allEvents = [allEvents; eventRows]; %#ok<AGROW>
    allIntervals = [allIntervals; intervalRows]; %#ok<AGROW>
end
stamp = datestr(now,'yyyymmdd_HHMMSS');
writetable(allEvents, fullfile(outDir, ['Reviewer2_SWR_body_state_alignment_' stamp '.csv']));
writetable(allIntervals, fullfile(outDir, ['Reviewer2_body_state_intervals_' stamp '.csv']));
save(fullfile(outDir, ['Reviewer2_SWR_body_state_alignment_' stamp '.mat']), ...
    'allEvents','allIntervals','swrFiles','swrPath','trackingFiles','trackingPath','-v7.3');
summary = groupsummary(allEvents, {'SourceSWRFile','BodyState'});
writetable(summary, fullfile(outDir, ['Reviewer2_SWR_body_state_summary_' stamp '.csv']));
disp(summary);

function [eventRows, intervalRows] = alignSession(swrFullPath, trackingFullPath, swrName, trackingName)
eventRows = table(); intervalRows = table();
S = load(swrFullPath, 'SWR_results'); T = load(trackingFullPath);
assert(isfield(S,'SWR_results'), '%s does not contain SWR_results.', swrName);
TrackingData = findTrackingData(T);
assert(~isempty(TrackingData) && isfield(TrackingData,'neural_time'), ...
    '%s has no TrackingData.neural_time.', trackingName);
neuralTime = double(TrackingData.neural_time(:));
assert(numel(neuralTime)>=2, '%s has insufficient neural_time samples.', trackingName);

[~,~,moveEpochs,~,restEpochs,~,~,~] = movrestepoch(TrackingData);
moveIntervals = epochIndicesToTime(moveEpochs, neuralTime);
restIntervals = epochIndicesToTime(restEpochs, neuralTime);
intervalRows = [intervalRows; intervalTable(swrName, trackingName, restIntervals, 'BodyRest')]; %#ok<AGROW>
intervalRows = [intervalRows; intervalTable(swrName, trackingName, moveIntervals, 'BodyMovement')]; %#ok<AGROW>

for ch = 1:numel(S.SWR_results)
    R = S.SWR_results(ch);
    if ~isfield(R,'Indices') || isempty(R.Indices) || ~isfield(R,'time') || isempty(R.time)
        warning('%s channel %d lacks Indices or time; skipped.', swrName, ch); continue;
    end
    lfpTimeS = double(R.time(:))/1000;
    idx = round(double(R.Indices));
    idx(:,1) = max(1,idx(:,1)); idx(:,2) = min(numel(lfpTimeS),idx(:,2));
    idx = idx(idx(:,2)>=idx(:,1),:);
    eventStartS = lfpTimeS(idx(:,1)); eventEndS = lfpTimeS(idx(:,2)); eventCentreS = mean([eventStartS eventEndS],2);
    state = repmat("Unclassified",numel(eventCentreS),1);
    state(inIntervals(eventCentreS, moveIntervals)) = "BodyMovement";
    state(inIntervals(eventCentreS, restIntervals)) = "BodyRest"; % rest wins at shared boundaries
    eventRows = [eventRows; table(repmat(string(swrName),numel(eventCentreS),1), ...
        repmat(string(trackingName),numel(eventCentreS),1),repmat(ch,numel(eventCentreS),1), ...
        (1:numel(eventCentreS))',idx(:,1),idx(:,2),eventStartS,eventEndS,eventCentreS,state, ...
        'VariableNames',{'SourceSWRFile','SourceTrackingFile','Channel','EventInChannel','StartIndex','EndIndex', ...
        'StartTime_s','EndTime_s','CentreTime_s','BodyState'})]; %#ok<AGROW>
end
end

function TrackingData = findTrackingData(T)
TrackingData = [];
if isfield(T,'TrackingData'); TrackingData = T.TrackingData; return; end
names = fieldnames(T);
for k = 1:numel(names)
    if isstruct(T.(names{k})) && isfield(T.(names{k}),'neural_time')
        TrackingData = T.(names{k}); return;
    end
end
end

function intervals = epochIndicesToTime(E, neuralTime)
intervals = zeros(0,2); if isempty(E); return; end
E = double(E);
if size(E,2) ~= 2 && size(E,1) == 2; E = E.'; end
assert(size(E,2)==2, 'movrestepoch intervals must be Nx2 or 2xN.');
E = E(all(isfinite(E),2),:); if isempty(E); return; end
n = numel(neuralTime); tmin = neuralTime(1); tmax = neuralTime(end);
isIntegerish = all(abs(E(:)-round(E(:))) < 1e-6);
inIndexRange = all(E(:)>=1) && all(E(:)<=n);
fractionInTimeRange = mean(E(:)>=tmin & E(:)<=tmax);
if isIntegerish && inIndexRange
    startIndex = max(1,min(n,round(E(:,1)))); endIndex = max(1,min(n,round(E(:,2))));
    intervals = [neuralTime(startIndex), neuralTime(endIndex)];
elseif fractionInTimeRange > 0.75
    intervals = E;
else
    intervals = E; % match the revision script's ambiguous-assumed-time handling
end
swap = intervals(:,2)<intervals(:,1); intervals(swap,:) = intervals(swap,[2 1]);
intervals(:,1) = max(tmin,min(tmax,intervals(:,1)));
intervals(:,2) = max(tmin,min(tmax,intervals(:,2)));
intervals = sortrows(intervals(intervals(:,2)>intervals(:,1),:),1);
end

function mask = inIntervals(t, intervals)
mask = false(size(t));
for k = 1:size(intervals,1); mask = mask | (t>=intervals(k,1) & t<=intervals(k,2)); end
end

function T = intervalTable(swrName, trackingName, intervals, label)
T = table(repmat(string(swrName),size(intervals,1),1),repmat(string(trackingName),size(intervals,1),1), ...
    repmat(string(label),size(intervals,1),1),intervals(:,1),intervals(:,2),diff(intervals,1,2), ...
    'VariableNames',{'SourceSWRFile','SourceTrackingFile','BodyState','StartTime_s','EndTime_s','Duration_s'});
end
