function summary = run_route_learning_swr(mode, dataRoot, outputRoot)
%RUN_ROUTE_LEARNING_SWR Batch SWR detection for the four route-learning files.
%   run_route_learning_swr                    Detect candidates for all four sessions.
%   run_route_learning_swr('preflight')       Check the files, clocks and electrode IDs.
%   run_route_learning_swr('review')          Manually classify candidates in the lab GUI.
%   run_route_learning_swr(mode,dataRoot,outputRoot) overrides either default path.
%
%   Default output: <dataRoot>/route_results
%   run_route_learning_swr('selftest') checks detector and time-mask logic without data.
%   Max has two independent probe outputs. Electrode IDs 1-32 map to the
%   right probe and IDs 65-96 (NS6 rows 33-64) to the left probe. The 260507
%   session notes establish that side order, carried to 260508 from its
%   matching header/connector layout. ConnectorPin is not anatomical depth.
%   See methodSettings, detector and readProbeLFP for the route-learning parameters.

arguments
    mode (1,1) string {mustBeMember(mode,["detect","preflight","review","selftest"])} = "detect"
    dataRoot (1,1) string = string(getenv("SWR_ROUTE_DATA"))
    outputRoot (1,1) string = ""
end

method = methodSettings();
if mode == "selftest"
    selfTest(method);
    summary = table();
    return
end
assert(strlength(dataRoot)>0 && isfolder(dataRoot),'Set SWR_ROUTE_DATA or pass the data directory.');
if outputRoot == ""
    outputRoot = fullfile(dataRoot, 'route_results');
end
toolbox = getenv('SWR_ROUTE_TOOLS');
originalPath = path;
restorePath = onCleanup(@() path(originalPath)); %#ok<NASGU>
if mode == "review"
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'paper','review'), '-begin');
    assert(exist('SWR_checker','file') == 2 && exist('cwt','file') == 2, ...
        'Manual review requires the original SWR_checker and Wavelet Toolbox.');
    reviewBatch(outputRoot);
    summary = table();
    return
end

assert(~isempty(toolbox) && isfolder(toolbox),'Set SWR_ROUTE_TOOLS to the external toolbox folder.');
npmk = fullfile(toolbox, 'NPMK');
assert(isfile(fullfile(npmk,'openNSx.m')), 'NPMK was not found at %s.', npmk);
addpath(genpath(npmk), '-begin');
if mode == "detect"
    eegRoot = fullfile(toolbox, 'EEGLab', 'eeglab2023.1');
    assert(isfile(fullfile(eegRoot,'eeglab.m')), 'EEGLAB was not found at %s.', eegRoot);
    addpath(eegRoot, '-begin');
    eeglab('nogui');
    assert(startsWith(string(which('clean_artifacts')), string(eegRoot)+filesep, 'IgnoreCase',true), ...
        'EEGLAB clean_rawdata must resolve to the configured 2023.1 copy.');
    assert(startsWith(string(which('openNSx')), string(npmk)+filesep, 'IgnoreCase',true), ...
        'openNSx must resolve to the configured NPMK copy.');
    assert(exist('filtfilt','file') == 2 && exist('hilbert','file') == 2, ...
        'Signal Processing Toolbox is required.');
    ensureFolder(outputRoot);
end

sessions = {
    'Leo','250826','Leo-unilateral','snt_route234.ns6','gap.mat','TrackingData.mat';
    'Leo','250827','Leo-unilateral','snt_route234 (1).ns6','gap (1).mat','TrackingData (1).mat';
    'Max','260507','Max- BilateralLinearArray','snt_route143.ns6','gap (2).mat','TrackingData (2).mat';
    'Max','260508','Max- BilateralLinearArray','snt_route143_8.ns6','gap.mat','TrackingData.mat'};
Animal = strings(0,1); Session = strings(0,1); Probe = strings(0,1);
InputContacts = zeros(0,1); RetainedContacts = zeros(0,1);
Candidates = zeros(0,1); Status = strings(0,1); Detail = strings(0,1);

for i = 1:size(sessions,1)
    animal = string(sessions{i,1}); session = string(sessions{i,2});
    sessionDir = fullfile(dataRoot, sessions{i,3}, session);
    ns6 = fullfile(sessionDir, sessions{i,4});
    gapFile = fullfile(sessionDir, sessions{i,5});
    trackingFile = fullfile(sessionDir, sessions{i,6});
    folder = fullfile(outputRoot, animal + "_" + session);
    probeNames = "Right_CA3_Brush";
    probeIDs = {1:32};
    if animal == "Max"
        probeNames = ["Right_Linear", "Left_Linear"];
        probeIDs = {1:32, 65:96};
    end
    for p = 1:numel(probeNames)
        Animal(end+1,1) = animal; Session(end+1,1) = session;
        Probe(end+1,1) = probeNames(p); InputContacts(end+1,1) = numel(probeIDs{p});
        RetainedContacts(end+1,1) = NaN; Candidates(end+1,1) = NaN;
        Status(end+1,1) = "pending"; Detail(end+1,1) = "";
    end
    rows = (numel(Status)-numel(probeNames)+1):numel(Status);
    fprintf('\n%s %s\n', animal, session);
    try
        [info, trackingTime, gapMask] = inspectInputs(ns6, gapFile, trackingFile, method);
        fingerprint = sourceFingerprint([ns6,gapFile,trackingFile]);
        fprintf('  %d raw samples at %d Hz, %d tracking frames, %d gap-masked LFP samples with buffer\n', ...
            info.nRaw, info.rawFs, numel(trackingTime), nnz(gapMask));
    catch problem
        Status(rows) = "failed"; Detail(rows) = string(problem.message);
        warning('RouteSWR:Input', '%s %s: %s', animal, session, problem.message);
        continue
    end
    for p = 1:numel(probeNames)
        row = rows(p);
        try
            map = channelMap(info.electrodes, probeIDs{p}, probeNames(p));
            excluded = setdiff(double([info.electrodes.ElectrodeID]), [probeIDs{:}]);
            assert(isequal(excluded,[129,130]), 'Unexpected auxiliary or unmapped NS6 electrodes.');
            resultDir = fullfile(folder,probeNames(p));
            fprintf('  %s: electrode IDs %d-%d, NS6 rows %d-%d\n', probeNames(p), ...
                map.ElectrodeID(1), map.ElectrodeID(end), map.NSxRow(1), map.NSxRow(end));
            if mode == "preflight"
                Status(row) = "ready";
                Detail(row) = sprintf('%.3f s, tracking %.3f to %.3f s', ...
                    info.nRaw/info.rawFs, trackingTime(1), trackingTime(end));
                continue
            end
            audit = detectProbe(resultDir, ns6, gapFile, trackingFile, info, trackingTime, ...
                gapMask, map, method, fingerprint);
            RetainedContacts(row) = nnz(audit.ChannelMap.KeptByEEGLAB);
            Candidates(row) = audit.CandidateCount;
            Status(row) = "ready for review";
            Detail(row) = string(resultDir);
        catch problem
            Status(row) = "failed"; Detail(row) = string(problem.message);
            warning('RouteSWR:Detection', '%s %s %s: %s', animal, session, probeNames(p), ...
                getReport(problem,'extended','hyperlinks','off'));
        end
    end
end
summary = table(Animal,Session,Probe,InputContacts,RetainedContacts,Candidates,Status,Detail);
disp(summary);
if mode == "detect"
    writeCsv(summary, fullfile(outputRoot,'BatchSummary.csv'));
end
if any(Status == "failed")
    error('RouteSWR:BatchIncomplete', '%d probe groups failed. See the summary above.', nnz(Status=="failed"));
end
end

function method = methodSettings()
% These are the archived 1 kHz implementation settings, including numeric
% voltages on the historical scale used by HcTask_ProcessLFPData_CO.m.
method = struct('revision',1,'fs',1000,'rawLowpassHz',300,'detectorLowpassHz',300, ...
    'lineNotchesHz',[60 120 180],'legacySecondVoltageScaling',true, ...
    'gapGuardSec',1,'blockSec',5,'rippleMinMs',30,'sharpWaveMinMs',50, ...
    'ripplePeakThreshold',5,'sharpWavePeakThreshold',10,'minPositivePeaks',4, ...
    'rippleMergeMs',20,'sharpWaveMergeMs',5,'pairWindowMs',50, ...
    'minPairMs',50,'maxPairMs',300,'pairMergeMs',50);
end

function [info, trackingTime, gapMask] = inspectInputs(ns6, gapFile, trackingFile, method)
assert(all(isfile([ns6,gapFile,trackingFile])), 'Missing NS6, gap MAT or tracking MAT.');
% The configured openNSx leaves zero padding off when no padding flag is passed.
hdr = openNSx(char(ns6), 't:1:2', 'uV');
assert(isstruct(hdr) && ~hdr.RawData.PausedFile && isscalar(hdr.MetaTags.DataPoints), ...
    'Expected one continuous NS6 packet.');
info.rawFs = double(hdr.MetaTags.SamplingFreq);
% Read the original length from the packet header, independent of the tiny read.
info.nRaw = double(typecast(hdr.RawData.DataHeader(6:9),'uint32'));
info.startSec = double(hdr.MetaTags.Timestamp)/double(hdr.MetaTags.TimeRes);
info.electrodes = hdr.ElectrodesInfo;
assert(strcmp(hdr.MetaTags.FileTypeID,'NEURALCD') && info.rawFs==30000 && ...
    isscalar(info.startSec) && info.startSec>=0, ...
    'Expected a 30 kHz NS6 recording with a scalar packet timestamp.');
step = info.rawFs/method.fs;
gap = load(gapFile,'gap');
assert(isfield(gap,'gap') && islogical(gap.gap) && isvector(gap.gap) && ...
    numel(gap.gap)==info.nRaw-1, ...
    'The expected gap format is a logical mask from diff(NS6.Data), with N-1 entries.');
gapMask = downsampleGapMask(gap.gap, info.nRaw, step, round(method.gapGuardSec*method.fs));
tracking = load(trackingFile,'TrackingData');
assert(isfield(tracking,'TrackingData') && isfield(tracking.TrackingData,'neural_time'), ...
    'TrackingData.neural_time was not found.');
trackingTime = double(tracking.TrackingData.neural_time(:));
assert(numel(trackingTime) > 1 && all(isfinite(trackingTime)) && all(diff(trackingTime)>0), ...
    'Tracking neural_time must be finite and strictly increasing in seconds.');
assert(trackingTime(1)>=info.startSec && trackingTime(end)<=info.startSec+info.nRaw/info.rawFs, ...
    'Tracking and NS6 do not share the expected neural-clock range.');
end

function mask = downsampleGapMask(gap, nRaw, step, guardSamples)
% gap(i) flags the difference of raw samples i and i+1. Mark both.
gap = reshape(gap,1,[]);
changes = find(gap(1:end-1)~=gap(2:end));
edges = [1,changes+1,numel(gap)+1];
flagged = find(gap(edges(1:end-1)));
first = floor((edges(flagged)-1)/step)+1;
last = floor((edges(flagged+1)-1)/step)+1;
mask = false(1,ceil(nRaw/step));
for i = 1:numel(first)
    low = max(1,first(i)-guardSamples);
    high = min(numel(mask),last(i)+guardSamples);
    mask(low:high) = true;
end
end

function map = channelMap(electrodes, ids, probeName)
[found, rows] = ismember(ids, double([electrodes.ElectrodeID]));
assert(all(found), 'At least one expected electrode ID is absent for %s.', probeName);
selected = electrodes(rows);
labels = strtrim(erase(string({selected.Label})',char(0)));
units = strtrim(erase(string({selected.AnalogUnits})',char(0)));
assert(isequal(labels,"chan"+string(ids(:))) && all(strcmpi(units,'uV')), ...
    'Unexpected NS6 labels or acquisition units for %s.', probeName);
map = table(ids(:), rows(:), labels, double([selected.ConnectorBank])', ...
    double([selected.ConnectorPin])', repmat(probeName,numel(ids),1), ...
    'VariableNames',{'ElectrodeID','NSxRow','Label','ConnectorBank','ConnectorPin','Probe'});
end

function fingerprint = sourceFingerprint(paths)
fingerprint = strings(numel(paths),1);
for i = 1:numel(paths)
    entry = dir(paths(i));
    fingerprint(i) = paths(i) + "|" + string(entry.bytes) + "|" + string(entry.date);
end
end

function audit = detectProbe(resultDir, ns6, gapFile, trackingFile, info, trackingTime, gapMask, map, method, fingerprint)
ensureFolder(resultDir);
resultFile = fullfile(resultDir,'SWR_results_preusercheck.mat');
candidateCsv = fullfile(resultDir,'Candidates.csv');
mapCsv = fullfile(resultDir,'ChannelMap.csv');
if isfile(resultFile)
    existing = load(resultFile,'audit');
    assert(isfield(existing,'audit') && isequal(existing.audit.Method,method) && ...
        isequal(existing.audit.SourceFingerprint,fingerprint), ...
        'Existing detection was built with different source files or settings. Use a new output directory.');
    audit = existing.audit;
    if ~isfile(candidateCsv)
        old = load(resultFile,'candidates');
        writeCsv(old.candidates,candidateCsv);
    end
    if ~isfile(mapCsv)
        writeCsv(audit.ChannelMap,mapCsv);
    end
    fprintf('    Already complete, reusing %d candidates.\n', audit.CandidateCount);
    return
end

cacheDir = fullfile(resultDir,'LFP_1kHz');
ensureFolder(cacheDir);
voltage = readProbeLFP(cacheDir, ns6, info, map, method, fingerprint(1));
fprintf('    EEGLAB channel and window cleaning\n');
[voltage, goodChannels, keptSamples] = cleanProbeLFP(voltage,method.fs);
map.KeptByEEGLAB = goodChannels(:);
rawGrid = find(keptSamples);
recordingTimeSec = info.startSec+(rawGrid-1)/method.fs;
timeMs = recordingTimeSec*1000;
gapCount = [0,cumsum(double(gapMask))];
channelRows = find(goodChannels);
channelResults = cell(1,numel(channelRows));
candidates = emptyCandidateTable();
removedForGap = zeros(height(map),1);
removedAtCut = zeros(height(map),1);
[b,a] = butter(4,method.detectorLowpassHz/(method.fs/2),'low');
for j = 1:numel(channelRows)
    channel = channelRows(j);
    fprintf('    Detecting %s (%d/%d)\n', map.Label(channel), j, numel(channelRows));
    signal = filtfilt(b,a,voltage(j,:));
    event = detector(signal,method);
    extent = candidateExtent(event);
    [keep, gapHit, cutHit] = filterContaminated(extent,rawGrid,gapCount);
    removedForGap(channel) = nnz(gapHit);
    removedAtCut(channel) = nnz(cutHit);
    event.Indices = event.Indices(keep,:);
    event.SWR_Ripple_Indices = event.SWR_Ripple_Indices(keep,:);
    event.SWR_SW_Indices = event.SWR_SW_Indices(keep,:);
    event.voltage = signal;
    event.time = timeMs;
    event.Samplingrate = method.fs;
    event.ChannelNum = map.ElectrodeID(channel);
    event.NSxRow = map.NSxRow(channel);
    event.ChannelLabel = map.Label(channel);
    event.Probe = map.Probe(channel);
    event = addWaveforms(event);
    channelResults{j} = event;
    candidates = [candidates; candidateRows(event,recordingTimeSec,trackingTime)]; %#ok<AGROW>
end
SWR_results = [channelResults{:}];

audit = struct('Method',method,'SourceFingerprint',fingerprint,'NS6File',ns6, ...
    'GapFile',gapFile,'TrackingFile',trackingFile,'RawFs',info.rawFs, ...
    'PacketStartSec',info.startSec,'ChannelMap',map,'CandidateCount',height(candidates), ...
    'RemovedForGap',removedForGap,'RemovedAtEEGLABCut',removedAtCut, ...
    'EEGLABKeptSampleMask',keptSamples,'GapsAndBufferMask',gapMask, ...
    'TrackingClock','TrackingData.neural_time in seconds; candidate times use the NS6 clock', ...
    'VoltageScale','Historical openNSx uV output multiplied again by the header conversion ratio', ...
    'Cleaning','Configured EEGLAB 2023.1 automateLFPProcessing settings including its location-free fallback');
payload = struct('SWR_results',SWR_results,'candidates',candidates,'audit',audit, ...
    'recordingTimeSec',recordingTimeSec);
writeMat(payload,resultFile);
writeCsv(candidates,candidateCsv);
writeCsv(map,mapCsv);
fprintf('    Saved %d automatic candidates.\n', height(candidates));
end

function voltage = readProbeLFP(cacheDir, ns6, info, map, method, source)
step = info.rawFs/method.fs;
voltage = zeros(height(map),ceil(info.nRaw/step),'double');
[z,p,k] = butter(4,method.rawLowpassHz/(info.rawFs/2),'low');
[lpSOS,lpGain] = zp2sos(z,p,k);
notch = cell(numel(method.lineNotchesHz),2);
for i = 1:numel(method.lineNotchesHz)
    f = method.lineNotchesHz(i);
    [z,p,k] = ellip(3,1,80,(f+[-2,2])/(info.rawFs/2),'stop');
    [notch{i,1},notch{i,2}] = zp2sos(z,p,k);
end
cacheKey = struct('Source',source,'Fs',method.fs,'RawLowpassHz',method.rawLowpassHz, ...
    'LineNotchesHz',method.lineNotchesHz,'LegacyScaling',method.legacySecondVoltageScaling);
for row = 1:height(map)
    number = map.NSxRow(row);
    file = fullfile(cacheDir,sprintf('chan%d.mat',map.ElectrodeID(row)));
    if isfile(file)
        cached = load(file,'lfp','key');
        if isfield(cached,'key') && isequal(cached.key,cacheKey) && ...
                isfield(cached,'lfp') && numel(cached.lfp)==size(voltage,2)
            voltage(row,:) = cached.lfp;
            continue
        end
    end
    fprintf('    Extracting %s (%d/%d)\n',map.Label(row),row,height(map));
    ns = openNSx(char(ns6),sprintf('c:%d',number),'uV');
    assert(isstruct(ns) && isnumeric(ns.Data) && numel(ns.Data)==info.nRaw && ...
        double(ns.ElectrodesInfo.ElectrodeID)==map.ElectrodeID(row), ...
        'NPMK returned an unexpected channel or sample count for NS6 row %d.',number);
    electrode = ns.ElectrodesInfo;
    raw = reshape(ns.Data,1,[]);
    clear ns
    if method.legacySecondVoltageScaling
        raw = raw*(double(electrode.MaxAnalogValue)/double(electrode.MaxDigiValue));
    end
    if electrode.HighFilterType
        nyquist = info.rawFs/2;
        [b,a] = butter(double(electrode.HighFreqOrder),double(electrode.HighFreqCorner)/1000/nyquist,'high');
        raw = filter(b,a,fliplr(raw));
        [b,a] = butter(double(electrode.LowFreqOrder),double(electrode.LowFreqCorner)/1000/nyquist,'low');
        raw = fliplr(filter(b,a,raw));
    end
    raw = filtfilt(lpSOS,lpGain,raw);
    for i = 1:size(notch,1)
        raw = filtfilt(notch{i,1},notch{i,2},raw);
    end
    lfp = raw(1:step:end);
    clear raw
    assert(all(isfinite(lfp)),'Nonfinite values in extracted LFP for %s.',map.Label(row));
    writeMat(struct('lfp',lfp,'key',cacheKey),file);
    voltage(row,:) = lfp;
end
end

function [voltage,goodChannels,keptSamples] = cleanProbeLFP(voltage,fs)
[nChan,nSamples] = size(voltage);
EEG = pop_importdata('dataformat','array','nbchan',nChan,'data',voltage, ...
    'srate',fs,'pnts',nSamples,'xmin',0);
EEG.chanlocs = [];
EEG = clean_artifacts(EEG,'FlatlineCriterion','off','Highpass','off', ...
    'ChannelCriterion','off','LineNoiseCriterion',5,'BurstCriterion','off', ...
    'WindowCriterion',0.25,'WindowCriterionTolerances',[-Inf,7]);
voltage = single(EEG.data);
goodChannels = true(1,nChan);
keptSamples = true(1,nSamples);
if isfield(EEG.etc,'clean_channel_mask')
    goodChannels = reshape(logical(EEG.etc.clean_channel_mask),1,[]);
end
if isfield(EEG.etc,'clean_sample_mask')
    keptSamples = reshape(logical(EEG.etc.clean_sample_mask),1,[]);
end
assert(numel(goodChannels)==nChan && nnz(goodChannels)==size(voltage,1) && ...
    numel(keptSamples)==nSamples && nnz(keptSamples)==size(voltage,2), ...
    'EEGLAB channel or time mask does not reconcile to cleaned data.');
assert(~isempty(voltage) && size(voltage,2)>384,'No usable LFP remained after EEGLAB cleaning.');
end

function interval = candidateExtent(event)
interval = [min([event.Indices(:,1),event.SWR_Ripple_Indices(:,1),event.SWR_SW_Indices(:,1)],[],2), ...
    max([event.Indices(:,2),event.SWR_Ripple_Indices(:,2),event.SWR_SW_Indices(:,2)],[],2)];
end

function [keep,gapHit,cutHit] = filterContaminated(interval,originalSample,gapCount)
startSample = originalSample(interval(:,1));
endSample = originalSample(interval(:,2));
gapHit = reshape(gapCount(endSample+1)-gapCount(startSample)>0,[],1);
cutHit = reshape(endSample-startSample,[],1) ~= interval(:,2)-interval(:,1);
keep = ~(gapHit|cutHit);
end

function event = addWaveforms(event)
n = size(event.Indices,1);
[event.SWRLFP,event.RippleBP,event.SWBP] = deal(cell(1,n));
event.Ripplecenters = zeros(1,n);
for j = 1:n
    fullWindow = event.Indices(j,1):event.Indices(j,2);
    rippleWindow = event.SWR_Ripple_Indices(j,1):event.SWR_Ripple_Indices(j,2);
    swWindow = event.SWR_SW_Indices(j,1):event.SWR_SW_Indices(j,2);
    env = abs(hilbert(event.Bandpass(fullWindow)));
    [peaks, locations] = findpeaks(env);
    if isempty(peaks)
        [~, peak] = max(env);
    else
        [~, largest] = max(peaks);
        peak = locations(largest);
    end
    event.Ripplecenters(j) = fullWindow(peak);
    event.SWRLFP{j} = event.voltage(fullWindow);
    event.RippleBP{j} = event.Bandpass(rippleWindow);
    event.SWBP{j} = event.SharpWavepass(swWindow);
end
end

function rows = emptyCandidateTable()
rows = table('Size',[0,14], ...
    'VariableTypes',{'double','string','double','double','double','double','double','double', ...
    'double','double','double','double','double','double'}, ...
    'VariableNames',{'ElectrodeID','Probe','EventNumber','StartSec','EndSec','RipplePeakSec', ...
    'RippleStartSec','RippleEndSec','SharpWaveStartSec','SharpWaveEndSec', ...
    'TrackingRow','TrackingTimeSec','TrackingAlignmentErrorSec','Classification'});
end

function rows = candidateRows(event,time,trackingTime)
rows = emptyCandidateTable();
n = numel(event.Ripplecenters);
if n == 0
    return
end
time = time(:);
peakTime = time(event.Ripplecenters(:));
trackingRow = interp1(trackingTime,(1:numel(trackingTime))',peakTime,'nearest',NaN);
matched = isfinite(trackingRow);
nearest = nan(n,1);
nearest(matched) = trackingTime(trackingRow(matched));
delta = peakTime-nearest;
matched = matched & abs(delta)<=median(diff(trackingTime))/2+1e-6;
trackingRow(~matched) = NaN;
nearest(~matched) = NaN;
delta(~matched) = NaN;
rows = table(repmat(event.ChannelNum,n,1),repmat(event.Probe,n,1),(1:n)', ...
    time(event.Indices(:,1)),time(event.Indices(:,2)),peakTime, ...
    time(event.SWR_Ripple_Indices(:,1)),time(event.SWR_Ripple_Indices(:,2)), ...
    time(event.SWR_SW_Indices(:,1)),time(event.SWR_SW_Indices(:,2)), ...
    trackingRow,nearest,delta,nan(n,1),'VariableNames',rows.Properties.VariableNames);
end

function event = detector(voltage,method)
% Reconstruct the archived 1 kHz detector from the lab implementations and
% archived pre-review results. The archived detector uses 5 s blocks and
% compares the squared, unsmoothed envelope to 3/2 times the SD of the
% clipped, smoothed power. The falling threshold is 1 times that same SD.
fs = method.fs;
[rb,ra] = butter(4,[100,250]/(fs/2),'bandpass');
[sb,sa] = butter(1,[1,10]/(fs/2),'bandpass');
% kaiser_beta(40,1000) in the archived implementation evaluates to zero.
smooth = ones(129,1)/129;
n = numel(voltage);
blockSize = method.blockSec*fs;
ripples = zeros(0,2);
sharpWaves = zeros(0,2);
for first = 1:blockSize:n
    last = min(n,first+blockSize-1);
    if last-first+1 <= 3*(numel(smooth)-1)
        continue
    end
    block = voltage(first:last);
    ripple = filtfilt(rb,ra,block);
    sw = filtfilt(sb,sa,block);
    rippleInBlock = componentIntervals(ripple,smooth,3,method.rippleMergeMs);
    swInBlock = componentIntervals(sw,smooth,2,method.sharpWaveMergeMs);
    ripples = [ripples; rippleInBlock+first-1]; %#ok<AGROW>
    sharpWaves = [sharpWaves; swInBlock+first-1]; %#ok<AGROW>
end
rippleTrace = filtfilt(rb,ra,voltage);
swTrace = filtfilt(sb,sa,voltage);
keepRipple = false(size(ripples,1),1);
for i = find(ripples(:,2)-ripples(:,1)>=method.rippleMinMs)'
    segment = rippleTrace(ripples(i,1):ripples(i,2));
    if max(abs(segment)) > method.ripplePeakThreshold
        peaks = findpeaks(segment);
        keepRipple(i) = nnz(peaks>method.ripplePeakThreshold)>=method.minPositivePeaks;
    end
end
keepSW = false(size(sharpWaves,1),1);
for i = find(sharpWaves(:,2)-sharpWaves(:,1)>=method.sharpWaveMinMs)'
    keepSW(i) = max(abs(swTrace(sharpWaves(i,1):sharpWaves(i,2)))) > method.sharpWavePeakThreshold;
end
ripples = ripples(keepRipple,:);
sharpWaves = sharpWaves(keepSW,:);
[indices, pairedRipples, pairedSW] = pairComponents(ripples,sharpWaves,method);
event = struct('Bandpass',rippleTrace,'SharpWavepass',swTrace,'RippleIndices',ripples, ...
    'SWIndices',sharpWaves,'Indices',indices, ...
    'SWR_Ripple_Indices',pairedRipples,'SWR_SW_Indices',pairedSW);
end

function intervals = componentIntervals(trace, smooth, upperMultiplier, mergeSamples)
envelope = abs(hilbert(trace));
midpoint = mean(envelope);
spread = std(envelope);
clipped = max(min(envelope,midpoint+5*spread),midpoint-5*spread);
referenceSD = std(filtfilt(smooth,1,clipped.^2));
power = envelope.^2;
openings = find(power>upperMultiplier*referenceSD);
closings = find(power<=referenceSD);
intervals = zeros(numel(openings),2);
nextOpen = 1;
nextClose = 1;
count = 0;
while nextOpen <= numel(openings)
    first = openings(nextOpen);
    while nextClose <= numel(closings) && closings(nextClose) <= first
        nextClose = nextClose+1;
    end
    if nextClose > numel(closings)
        break
    end
    last = closings(nextClose);
    if count > 0 && first-intervals(count,2) <= mergeSamples
        intervals(count,2) = last;
    else
        count = count+1;
        intervals(count,:) = [first,last];
    end
    while nextOpen <= numel(openings) && openings(nextOpen) <= last
        nextOpen = nextOpen+1;
    end
end
intervals = intervals(1:count,:);
end

function [indices, rippleIndices, swIndices] = pairComponents(ripples,sharpWaves,method)
indices = zeros(0,2);
rippleIndices = zeros(0,2);
swIndices = zeros(0,2);
for i = 1:size(ripples,1)
    ripple = ripples(i,:);
    left = ripple(1)-method.pairWindowMs;
    right = ripple(2)+method.pairWindowMs;
    near = find((sharpWaves(:,1)>=left & sharpWaves(:,1)<=right) | ...
                (sharpWaves(:,2)>=left & sharpWaves(:,2)<=right));
    for j = near'
        sw = sharpWaves(j,:);
        first = min(ripple(1),sw(1));
        last = max(ripple(2),sw(2));
        if last-first < method.minPairMs || last-first > method.maxPairMs
            continue
        end
        if ~isempty(indices) && first-indices(end,2) <= method.pairMergeMs
            % Preserve the archived endpoint update and component bounds.
            indices(end,2) = last;
            rippleIndices(end,:) = [min(rippleIndices(end,1),ripple(1)),max(rippleIndices(end,2),ripple(2))];
            swIndices(end,:) = [min(swIndices(end,1),sw(1)),max(swIndices(end,2),sw(2))];
        else
            indices(end+1,:) = [first,last]; %#ok<AGROW>
            rippleIndices(end+1,:) = ripple; %#ok<AGROW>
            swIndices(end+1,:) = sw; %#ok<AGROW>
        end
    end
end
end

function reviewBatch(outputRoot)
files = dir(fullfile(outputRoot,'*','*','SWR_results_preusercheck.mat'));
assert(~isempty(files),'No pre-review files were found in %s.',outputRoot);
for k = 1:numel(files)
    folder = string(files(k).folder);
    if ~reviewProbe(fullfile(folder,files(k).name),folder)
        fprintf('Review paused. Run the review command again to resume.\n');
        return
    end
end
end

function complete = reviewProbe(file,folder)
global isGuiClosed event_classification
classifiedFile = fullfile(folder,'SWR_results_classified.mat');
complete = true;
if isfile(classifiedFile)
    if ~isfile(fullfile(folder,'Candidates_Classified.csv')) || ...
            ~isfile(fullfile(folder,'Verified_ClassicalSWR.csv'))
        existing = load(classifiedFile,'candidates');
        exportReview(existing.candidates,folder);
    end
    return
end
loaded = load(file,'SWR_results','audit','recordingTimeSec','candidates');
SWR_results = loaded.SWR_results;
progressFile = fullfile(folder,'ReviewProgress.mat');
counts = arrayfun(@(s) size(s.Indices,1),SWR_results);
labels = arrayfun(@(n) zeros(n,1),counts,'UniformOutput',false);
sourceFingerprint = loaded.audit.SourceFingerprint;
if isfile(progressFile)
    saved = load(progressFile,'labels','sourceFingerprint');
    assert(isequal(saved.sourceFingerprint,sourceFingerprint) && ...
        isequal(cellfun(@numel,saved.labels),counts), 'Review progress does not match current candidates.');
    labels = saved.labels;
end

% SWR_checker saves a generic Classifications.mat in the working directory.
% Isolate that file in this probe's output rather than a shared MATLAB folder.
work = fullfile(folder,'ReviewGUI');
ensureFolder(work);
originalDir = pwd;
restoreDir = onCleanup(@() cd(originalDir)); %#ok<NASGU>
cd(work);
for i = 1:numel(SWR_results)
    if any(labels{i}==0)
        fprintf('Reviewing %s, channel %d. Close the figure to save progress.\n',folder,SWR_results(i).ChannelNum);
        isGuiClosed = false;
        SWR_checker(SWR_results(i));
        event_classification = labels{i};
        while ~isGuiClosed
            pause(0.2);
        end
        labels{i} = event_classification(:);
        assert(numel(labels{i})==counts(i) && all(ismember(labels{i},0:4)), ...
            'The review GUI returned invalid event labels.');
        writeMat(struct('labels',{labels},'sourceFingerprint',sourceFingerprint),progressFile);
        if any(labels{i}==0)
            complete = false;
            return
        end
    end
    SWR_results(i).Classifications = labels{i};
    rows = loaded.candidates.ElectrodeID==SWR_results(i).ChannelNum;
    loaded.candidates.Classification(rows) = labels{i};
end
loaded.SWR_results = SWR_results;
writeMat(loaded,classifiedFile);
exportReview(loaded.candidates,folder);
end

function exportReview(candidates,folder)
writeCsv(candidates,fullfile(folder,'Candidates_Classified.csv'));
writeCsv(candidates(candidates.Classification==1,:), ...
    fullfile(folder,'Verified_ClassicalSWR.csv'));
end

function selfTest(method)
gap = false(1,299);
gap(30) = true;
assert(isequal(find(downsampleGapMask(gap,300,30,0)),[1,2]));
assert(isequal(find(downsampleGapMask(gap,300,30,1)),[1,2,3]));
[keep,gapHit,cutHit] = filterContaminated([1 2; 2 3; 3 4; 4 5], ...
    [1 2 3 7 8],[0 cumsum([0 0 1 0 0 0 0 0])]);
assert(isequal(keep,[true;false;false;true]) && nnz(gapHit)==2 && nnz(cutHit)==1);
[i,r,s] = pairComponents([100 130;230 260;600 635], ...
    [115 168;217 275;585 650],method);
assert(isequal(i,[100 275;585 650]) && isequal(r,[100 260;600 635]) && ...
    isequal(s,[115 275;585 650]));
fs = method.fs;
t = (-1500:1499)/fs;
signal = 60*exp(-(t/0.027).^2).*sin(2*pi*160*t) + 30*exp(-(t/0.025).^2);
event = detector(signal,method);
assert(any(event.Indices(:,1)<=1501 & event.Indices(:,2)>=1501), ...
    'Synthetic sharp wave and ripple were not detected.');
event.voltage = signal;
event = addWaveforms(event);
assert(numel(event.Ripplecenters)==size(event.Indices,1));
fprintf('Detector, candidate pairing, and gap/time alignment checks passed.\n');
end

function ensureFolder(folder)
if ~isfolder(folder)
    [ok,msg] = mkdir(folder);
    assert(ok, 'Cannot create %s. %s',folder,msg);
end
end

function writeMat(payload,target)
temp = string(tempname(fileparts(target)))+".mat";
cleanup = onCleanup(@() removeTemp(temp)); %#ok<NASGU>
save(temp,'-struct','payload','-v7.3');
[ok,msg] = movefile(temp,target,'f');
assert(ok,'Cannot save %s. %s',target,msg);
end

function writeCsv(data,target)
temp = string(tempname(fileparts(target)))+".csv";
cleanup = onCleanup(@() removeTemp(temp)); %#ok<NASGU>
writetable(data,temp);
[ok,msg] = movefile(temp,target,'f');
assert(ok,'Cannot save %s. %s',target,msg);
end

function removeTemp(temp)
if isfile(temp)
    delete(temp);
end
end
