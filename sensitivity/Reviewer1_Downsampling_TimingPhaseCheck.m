%% Reviewer 1: same-channel timing and phase check (1 kHz versus 2.5 kHz)
% Reviewer comment: repeat at >=2.5 kHz or quantify the percentage of SWRs
% added, removed, or changed by re-detection at higher sampling rates.
% This script addresses sampling-related temporal distortion, not event-count
% agreement. It only evaluates old/new channels with the same channel-ID field
% and events whose FULL intervals overlap after +/-100 ms padding.
%
% For each matched Ripple and SharpWave interval it reports:
%   1) start, centre, and end timing differences (new minus old, ms)
%   2) filtered-signal peak timing difference (new minus old, ms)
%   3) waveform correlation after interpolation to a common 1-ms grid around
%      each component peak (a shape/phase-consistency check).
% No output files are written; compact tables remain in the workspace.

clc;
oldDir=swr_path('sampling','old_prechecked_1000Hz');
newDir=swr_path('sampling','New_prechecked_2500hz');
intervalPadding_ms=100;
minActualOverlapFraction=0.50;
% Optional final-curated recovery check: 0 = do not run; 1 = run after the
% same-channel overlap/timing analysis. The overlap counts above are always
% calculated and are not affected by this switch.
runCuratedRecovery=0;
plotAlignmentQC=true;     % raw-voltage and ripple-filtered visual alignment check
examplesPerChannel=1;     % evenly spaced strict candidate matches; use Inf to plot every match
waveformHalfWindow_ms=40;
commonGrid_ms=(-waveformHalfWindow_ms:1:waveformHalfWindow_ms)';

oldFiles=dir(fullfile(oldDir,'*.mat')); newFiles=dir(fullfile(newDir,'*.mat'));
oldNames=string({oldFiles.name}); newNames=string({newFiles.name});
oldKeys=strings(size(oldNames)); newKeys=strings(size(newNames));
for k=1:numel(oldNames); oldKeys(k)=sessionToken(oldNames(k)); end
for k=1:numel(newNames); newKeys(k)=sessionToken(newNames(k)); end
keys=intersect(oldKeys,newKeys,'stable'); keys=keys(keys~="");
assert(~isempty(keys),'No paired session tokens found.');

timingRows=timingTable(); phaseRows=phaseTable(); detectionRows=detectionTable(); channelPairs=channelPairTable();
% Exploratory detection-only analysis: all contacts pooled within each session.
% Do not use this channel-agnostic pool for waveform or phase comparisons.
pooledAnyChannelRows=pooledAnyChannelTable();
fprintf('Reviewer 1: same-channel timing / phase check\n');
fprintf('  Matched intervals: full overlap after +/- %g ms padding.\n',intervalPadding_ms);
fprintf('  Timing/phase subset: >= %.0f%% overlap of the shorter UNPADDED interval.\n',100*minActualOverlapFraction);
for f=1:numel(keys)
    oi=find(oldKeys==keys(f),1,'first'); ni=find(newKeys==keys(f),1,'first'); name="Session_"+keys(f);
    fprintf('  [Pair %d/%d] %s\n',f,numel(keys),name); drawnow;
    O=load(fullfile(oldDir,oldFiles(oi).name),'SWR_results'); N=load(fullfile(newDir,newFiles(ni).name),'SWR_results');
    [oldIDs,newIDs]=channelIDs(O.SWR_results,N.SWR_results,name);
    commonIDs=intersect(oldIDs,newIDs,'stable');
    fprintf('    same channel IDs: %d/%d old, %d new\n',numel(commonIDs),numel(oldIDs),numel(newIDs));
    for c=1:numel(commonIDs)
        oldCh=find(oldIDs==commonIDs(c),1,'first'); newCh=find(newIDs==commonIDs(c),1,'first');
        oldTime=relativeMs(O.SWR_results(oldCh).time,O.SWR_results(oldCh).Samplingrate);
        newTime=relativeMs(N.SWR_results(newCh).time,N.SWR_results(newCh).Samplingrate);
        oldDt=median(diff(oldTime),'omitnan'); newDt=median(diff(newTime),'omitnan');
        oldExpected=1000/double(O.SWR_results(oldCh).Samplingrate); newExpected=1000/double(N.SWR_results(newCh).Samplingrate);
        if abs(oldDt-oldExpected)>0.02*oldExpected || abs(newDt-newExpected)>0.02*newExpected
            warning('%s channel %s: timestamp increments do not agree with Samplingrate (old %.6g vs %.6g ms; new %.6g vs %.6g ms).', ...
                name,commonIDs(c),oldDt,oldExpected,newDt,newExpected);
        end
        channelPairs=[channelPairs;table(name,commonIDs(c),oldCh,newCh,double(O.SWR_results(oldCh).Samplingrate),double(N.SWR_results(newCh).Samplingrate), ...
            oldTime(end)/1000,newTime(end)/1000,(newTime(end)-oldTime(end)),oldDt,oldExpected,newDt,newExpected, ...
            'VariableNames',channelPairs.Properties.VariableNames)]; %#ok<AGROW>
        [T,P,D]=compareChannel(name,commonIDs(c),O.SWR_results(oldCh),N.SWR_results(newCh),intervalPadding_ms,minActualOverlapFraction,commonGrid_ms,plotAlignmentQC,examplesPerChannel);
        timingRows=[timingRows;T]; phaseRows=[phaseRows;P]; detectionRows=[detectionRows;D]; %#ok<AGROW>
    end
    pooledAnyChannelRows=[pooledAnyChannelRows;compareAllChannelsPooled(name,O.SWR_results,N.SWR_results,intervalPadding_ms,minActualOverlapFraction)]; %#ok<AGROW>
    clear O N T P
end

detectionSummary=summarizeDetection(detectionRows); detectionBySession=summarizeDetectionBySession(detectionRows); timingSummary=summarizeTiming(timingRows); phaseSummary=summarizePhase(phaseRows);
pooledAnyChannelSummary=summarizeAnyChannelPooled(pooledAnyChannelRows);
fprintf('\n============================================================\n');
fprintf('PASTEABLE REVIEWER 1 RESULTS: SAME-CHANNEL TIMING / PHASE\n');
fprintf('============================================================\n');
fprintf('Same event = full interval overlap after +/- %g ms padding; changed-boundary = same padded event but < %.0f%% unpadded overlap.\n',intervalPadding_ms,100*minActualOverlapFraction);
fprintf('\nSame-channel re-detection outcomes:\n'); disp(detectionSummary)
fprintf('\nSWR candidate outcomes by session:\n'); disp(detectionBySession)
fprintf('\nExploratory channel-agnostic candidate comparison (all contacts pooled within each session):\n');
fprintf('This is detection-count sensitivity only; it is not used for the timing/phase test.\n'); disp(pooledAnyChannelRows); fprintf('Pooled across sessions:\n'); disp(pooledAnyChannelSummary)
fprintf('Peak-time shifts are signed new 2.5-kHz minus old 1-kHz timing differences, in milliseconds (not phase angles).\n');
fprintf('Time vectors were independently converted to milliseconds and aligned to recording onset; indices were not compared between sampling rates.\n');
disp(timingSummary)
fprintf('\nFiltered waveform peak timing and common-grid correlation:\n'); disp(phaseSummary)
fprintf('`detectionRows`, `detectionSummary`, `detectionBySession`, `pooledAnyChannelRows`, `pooledAnyChannelSummary`, `timingRows`, `phaseRows`, `channelPairs`, `timingSummary`, and `phaseSummary` remain in the workspace.\n');

% The precheck structures above quantify re-detection and timing.  This linked
% comparison uses the final curated 1-kHz catalogue files for the identical
% session tokens, providing the event-recovery count requested by Reviewer 1.
if runCuratedRecovery==1
    % Fixed path also works when MATLAB runs a selected editor section.
    thisDir=fileparts(mfilename('fullpath'));
    curatedScript=fullfile(thisDir,'Reviewer1_Curated1kHz_vs_2500Hz_Recovery.m');
    assert(exist(curatedScript,'file')==2,'Curated recovery script is missing: %s',curatedScript);
    fprintf('\nRunning curated 1-kHz reference recovery for the same session set...\n');
    run(curatedScript);
end

function T=compareAllChannelsPooled(session,oldR,newR,pad,minFrac)
% Concatenate each channel's candidate times while retaining no channel label.
% One-to-one interval matching then asks whether the recordings contain a
% temporally corresponding candidate anywhere in either contact collection.
A=allChannelCandidateTimes(oldR); B=allChannelCandidateTimes(newR);
[ia,ib,fraction]=intervalPairs(A,B,pad,0);
strict=sum(fraction>=minFrac); shared=numel(ia); oldOnly=size(A,1)-shared; newOnly=size(B,1)-shared;
unionN=shared+oldOnly+newOnly;
template=pooledAnyChannelTable();
T=table(session,size(A,1),size(B,1),unionN,shared,oldOnly,newOnly,shared-strict,strict, ...
    100*shared/max(unionN,1),100*oldOnly/max(unionN,1),100*newOnly/max(unionN,1), ...
    100*shared/max(size(A,1),1),100*shared/max(size(B,1),1), ...
    'VariableNames',template.Properties.VariableNames);
end

function I=allChannelCandidateTimes(R)
I=zeros(0,2);
for c=1:numel(R)
    E=eventsWithTimes(R(c),'Indices');
    I=[I;E.interval]; %#ok<AGROW>
end
I=sortrows(I,1);
end

function T=summarizeAnyChannelPooled(R)
old=sum(R.Old_1kHz); new=sum(R.New_2p5kHz); same=sum(R.SharedPadded); oldOnly=sum(R.OldOnly); newOnly=sum(R.NewOnly); strict=sum(R.StrictSame); unionN=same+oldOnly+newOnly;
template=pooledAnyChannelTable();
T=table(old,new,unionN,same,oldOnly,newOnly,same-strict,strict, ...
    100*same/max(unionN,1),100*oldOnly/max(unionN,1),100*newOnly/max(unionN,1), ...
    100*same/max(old,1),100*same/max(new,1), ...
    'VariableNames',template.Properties.VariableNames(2:end));
end

function T=pooledAnyChannelTable()
T=table('Size',[0 14], ...
    'VariableTypes',{'string','double','double','double','double','double','double','double','double','double','double','double','double','double'}, ...
    'VariableNames',{'Session','Old_1kHz','New_2p5kHz','UnionEvents','SharedPadded','OldOnly','NewOnly','ChangedBoundary','StrictSame', ...
    'PctUnionShared','PctUnionOldOnly','PctUnionNewOnly','PctOldShared','PctNewShared'});
end

function [T,P,D]=compareChannel(session,channel,oldR,newR,pad,minFrac,grid,plotQC,nExamples)
T=timingTable(); P=phaseTable(); D=detectionTable(); defs={'SWRCandidate','Indices','','';'Ripple','SWR_Ripple_Indices','Bandpass','Ripple';'SharpWave','SWR_SW_Indices','SharpWavepass','SharpWave'};
for d=1:size(defs,1)
    A=eventsWithTimes(oldR,defs{d,2}); B=eventsWithTimes(newR,defs{d,2});
    [broadA,broadB,broadFraction]=intervalPairs(A.interval,B.interval,pad,0);
    % Strict pairs are a subset of the exact same broad pairs. Therefore a
    % changed boundary means the matched padded interval has <50% true overlap,
    % not an artifact of a second independent rematching pass.
    strictKeep=broadFraction>=minFrac; ia=broadA(strictKeep); ib=broadB(strictKeep);
    D=[D;table(session,channel,string(defs{d,1}),size(A.interval,1),size(B.interval,1),numel(broadA), ...
        size(A.interval,1)-numel(broadA),size(B.interval,1)-numel(broadB),numel(broadA)-numel(ia),numel(ia), ...
        'VariableNames',D.Properties.VariableNames)]; %#ok<AGROW>
    % Candidate plots retain each acquisition stream's recording-relative time;
    % no time shift is applied.  Thus horizontal separation would be visible.
    if d==1 && plotQC && ~isempty(ia)
        plotMatchedCandidateExamples(session,channel,oldR,newR,A,B,ia,ib,nExamples);
    end
    for k=1:numel(ia)
        a=A.interval(ia(k),:); b=B.interval(ib(k),:);
        T=[T;table(session,channel,string(defs{d,1}),b(1)-a(1),mean(b)-mean(a),b(2)-a(2), ...
            'VariableNames',T.Properties.VariableNames)]; %#ok<AGROW>
        if d==1; continue; end
        [oldPeak,oldWave]=peakAndWave(oldR,A.index(ia(k),:),defs{d,3},grid);
        [newPeak,newWave]=peakAndWave(newR,B.index(ib(k),:),defs{d,3},grid);
        r=waveCorrelation(oldWave,newWave);
        P=[P;table(session,channel,string(defs{d,4}),newPeak-oldPeak,r, ...
            'VariableNames',P.Properties.VariableNames)]; %#ok<AGROW>
    end
end
end

function plotMatchedCandidateExamples(session,channel,oldR,newR,oldEvents,newEvents,oldMatch,newMatch,nExamples)
% Plot only a small, representative set by default so the script remains
% usable. Set examplesPerChannel=Inf above to inspect every strict match.
n=min(numel(oldMatch),nExamples);
if n<1; return; end
pick=unique(round(linspace(1,numel(oldMatch),n)));
oldTime=relativeMs(oldR.time,oldR.Samplingrate);
newTime=relativeMs(newR.time,newR.Samplingrate);
for q=1:numel(pick)
    k=pick(q); oldIx=oldEvents.index(oldMatch(k),:); newIx=newEvents.index(newMatch(k),:);
    anchor=mean(oldEvents.interval(oldMatch(k),:)); window=[anchor-150 anchor+150];
    figure('Color','w','Name',sprintf('%s Ch %s candidate %d alignment',session,channel,k));
    subplot(2,1,1); hold on
    plotAlignedSignal(oldTime,oldR.voltage,oldIx,window,anchor,'k','1 kHz');
    plotAlignedSignal(newTime,newR.voltage,newIx,window,anchor,[0.75 0.12 0.12],'2.5 kHz');
    xline(0,'k:'); xlabel('Time relative to 1-kHz candidate centre (ms)'); ylabel('Raw voltage');
    title(sprintf('Raw LFP: %s | Channel %s | strict candidate match %d',session,channel,k)); legend('Location','best'); grid on
    subplot(2,1,2); hold on
    plotAlignedSignal(oldTime,oldR.Bandpass,oldIx,window,anchor,'k','1 kHz');
    plotAlignedSignal(newTime,newR.Bandpass,newIx,window,anchor,[0.75 0.12 0.12],'2.5 kHz');
    xline(0,'k:'); xlabel('Time relative to 1-kHz candidate centre (ms)'); ylabel('100-250 Hz filtered voltage');
    title('Ripple-band signal; black=1 kHz, red=2.5 kHz; dashed lines mark event bounds'); legend('Location','best'); grid on
end
end

function plotAlignedSignal(t,y,ix,window,anchor,color,label)
keep=t>=window(1) & t<=window(2);
plot(t(keep)-anchor,double(y(keep)),'Color',color,'LineWidth',1.0,'DisplayName',label);
yl=ylim;
xline(t(ix(1))-anchor,'Color',color,'LineStyle','--','HandleVisibility','off');
xline(t(ix(2))-anchor,'Color',color,'LineStyle','--','HandleVisibility','off');
ylim(yl);
end

function T=summarizeDetection(R)
T=table(); u=unique(R.Component);
for k=1:numel(u)
    z=R(R.Component==u(k),:); old=sum(z.OldEvents); new=sum(z.NewEvents); same=sum(z.SamePadded); removed=sum(z.Removed); added=sum(z.Added); changed=sum(z.ChangedBoundary); strict=sum(z.StrictSame);
    overall=same+removed+added;
    T=[T;table(u(k),old,new,overall,same,removed,added,changed,strict, ...
        100*same/max(overall,1),100*removed/max(overall,1),100*added/max(overall,1),100*changed/max(same,1),100*strict/max(same,1), ...
        'VariableNames',{'Component','Old_1kHz','New_2p5kHz','OverallUnique','SamePadded','Removed','Added','ChangedBoundary','StrictSameForPhase', ...
        'PctOverallSame','PctOverallRemoved','PctOverallAdded','PctPaddedChangedBoundary','PctPaddedStrictSame'})]; %#ok<AGROW>
end
end

function T=summarizeDetectionBySession(R)
% Detailed candidate accounting: each row partitions the union into shared,
% old-only (removed), and new-only (added) events.
T=table(); sessions=unique(R.Session);
for k=1:numel(sessions)
    z=R(R.Session==sessions(k) & R.Component=="SWRCandidate",:);
    old=sum(z.OldEvents); new=sum(z.NewEvents); same=sum(z.SamePadded); removed=sum(z.Removed); added=sum(z.Added); changed=sum(z.ChangedBoundary); strict=sum(z.StrictSame); unionN=same+removed+added;
    T=[T;table(sessions(k),old,new,unionN,same,removed,added,changed,strict, ...
        100*same/max(old,1),100*removed/max(old,1),100*same/max(new,1),100*added/max(new,1), ...
        100*same/max(unionN,1),100*removed/max(unionN,1),100*added/max(unionN,1),100*changed/max(same,1), ...
        'VariableNames',{'Session','Old_1kHz','New_2p5kHz','UnionEvents','SamePadded','OldOnlyRemoved','NewOnlyAdded','ChangedBoundary','StrictSame', ...
        'PctOldRetained','PctOldRemoved','PctNewShared','PctNewAdded','PctUnionShared','PctUnionOldOnly','PctUnionNewOnly','PctSharedChangedBoundary'})]; %#ok<AGROW>
end
end

function E=eventsWithTimes(R,field)
E=struct('interval',zeros(0,2),'index',zeros(0,2));
if ~isfield(R,field)||~isfield(R,'time')||isempty(R.(field)); return; end
ix=asNx2(R.(field)); t=relativeMs(R.time,R.Samplingrate); ix(:,1)=max(1,ix(:,1)); ix(:,2)=min(numel(t),ix(:,2)); ix=ix(ix(:,2)>=ix(:,1),:);
I=[t(ix(:,1)) t(ix(:,2))];
% Preserve index/time pairing after sorting by the interval start.
[I,ord]=sortrows(I,1); E.interval=I; E.index=ix(ord,:);
end

function [ia,ib,fraction]=intervalPairs(A,B,pad,minFrac)
ia=zeros(0,1); ib=zeros(0,1); fraction=zeros(0,1); used=false(size(B,1),1);
for i=1:size(A,1)
    overlapStart=max(A(i,1)-pad,B(:,1)-pad); overlapEnd=min(A(i,2)+pad,B(:,2)+pad);
    actualStart=max(A(i,1),B(:,1)); actualEnd=min(A(i,2),B(:,2));
    actualOverlap=max(0,actualEnd-actualStart);
    actualFraction=actualOverlap./max(eps,min(A(i,2)-A(i,1),B(:,2)-B(:,1)));
    ok=~used & overlapEnd>=overlapStart & actualFraction>=minFrac;
    if any(ok)
        score=actualOverlap; score(~ok)=-Inf; [~,j]=max(score);
        ia(end+1,1)=i; ib(end+1,1)=j; fraction(end+1,1)=actualFraction(j); used(j)=true; %#ok<AGROW>
    end
end
end

function [peakMs,wave]=peakAndWave(R,ix,signalField,grid)
t=relativeMs(R.time,R.Samplingrate); x=double(R.(signalField)(:)); ix(1)=max(1,ix(1)); ix(2)=min(numel(x),ix(2));
[~,relativePeak]=max(abs(x(ix(1):ix(2)))); peakIndex=ix(1)+relativePeak-1; peakMs=t(peakIndex);
query=peakMs+grid; wave=interp1(t,x,query,'linear',NaN);
end

function r=waveCorrelation(a,b)
keep=isfinite(a)&isfinite(b); if sum(keep)<10 || std(a(keep))==0 || std(b(keep))==0; r=NaN; return; end
q=corrcoef(a(keep),b(keep)); r=q(1,2);
end

function ms=relativeMs(time,fs)
t=double(time(:)); dt=median(diff(t),'omitnan');
% Decide whether the stored time vector is seconds or milliseconds from its
% increment, not its total duration. This preserves 1-kHz/2.5-kHz alignment.
if abs(dt-1/double(fs)) < abs(dt-1000/double(fs)); t=1000*t; end
ms=t-t(1);
end

function [oldIDs,newIDs]=channelIDs(oldR,newR,session)
oldIDs=strings(numel(oldR),1); newIDs=strings(numel(newR),1);
for k=1:numel(oldR); oldIDs(k)=channelID(oldR(k)); end
for k=1:numel(newR); newIDs(k)=channelID(newR(k)); end
if any(oldIDs=="") || any(newIDs=="")
    fields=strjoin(fieldnames(oldR),', ');
    error('%s: could not find a channel identifier in SWR_results. Available fields: %s',session,fields);
end
if numel(unique(oldIDs))~=numel(oldIDs) || numel(unique(newIDs))~=numel(newIDs)
    error('%s: channel-ID field contains duplicates; resolve channel identity before comparison.',session);
end
end

function id=channelID(R)
names={'ChannelNum','channelNum','Channel','channel','ChannelNumber','channelNumber','Channel_ID','ChannelID','ChannelName','channelName','Electrode','electrode','Tetrode','tetrode'};
id="";
for k=1:numel(names)
    if isfield(R,names{k}) && ~isempty(R.(names{k}))
        v=R.(names{k});
        if isnumeric(v) && isscalar(v); id=string(v); return; end
        if ischar(v) || (isstring(v)&&isscalar(v)); id=string(v); return; end
    end
end
end

function T=summarizeTiming(R)
T=table(); u=unique(R.Component);
for k=1:numel(u)
    z=R(R.Component==u(k),:);
    T=[T;table(u(k),height(z),median(z.StartShift_ms,'omitnan'),median(abs(z.StartShift_ms),'omitnan'), ...
        median(z.CentreShift_ms,'omitnan'),median(abs(z.CentreShift_ms),'omitnan'),median(z.EndShift_ms,'omitnan'),median(abs(z.EndShift_ms),'omitnan'), ...
        'VariableNames',{'Component','MatchedEvents','MedianStartShift_ms','MedianAbsStartShift_ms','MedianCentreShift_ms','MedianAbsCentreShift_ms','MedianEndShift_ms','MedianAbsEndShift_ms'})]; %#ok<AGROW>
end
end

function T=summarizePhase(R)
T=table(); u=unique(R.Component);
for k=1:numel(u)
    z=R(R.Component==u(k),:);
    corrValues=z.WaveformCorrelation(isfinite(z.WaveformCorrelation));
    T=[T;table(u(k),height(z),median(z.PeakShift_ms,'omitnan'),median(abs(z.PeakShift_ms),'omitnan'), ...
        median(corrValues,'omitnan'),prctile(corrValues,25),prctile(corrValues,75), ...
        'VariableNames',{'Component','MatchedEvents','MedianPeakShift_ms','MedianAbsPeakShift_ms','MedianWaveformCorrelation','CorrelationQ1','CorrelationQ3'})]; %#ok<AGROW>
end
end

function T=timingTable()
T=table(strings(0,1),strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'Session','Channel','Component','StartShift_ms','CentreShift_ms','EndShift_ms'});
end
function T=phaseTable()
T=table(strings(0,1),strings(0,1),strings(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'Session','Channel','Component','PeakShift_ms','WaveformCorrelation'});
end
function T=detectionTable()
T=table(strings(0,1),strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'Session','Channel','Component','OldEvents','NewEvents','SamePadded','Removed','Added','ChangedBoundary','StrictSame'});
end
function T=channelPairTable()
T=table(strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'Session','ChannelID','OldStructureIndex','NewStructureIndex','OldSamplingRate_Hz','NewSamplingRate_Hz','OldAlignedDuration_s','NewAlignedDuration_s','NewMinusOldDuration_ms', ...
    'OldObservedDt_ms','OldExpectedDt_ms','NewObservedDt_ms','NewExpectedDt_ms'});
end
function ix=asNx2(ix)
if isempty(ix); ix=zeros(0,2); return; end
ix=double(ix); if size(ix,2)==2; elseif size(ix,1)==2; ix=ix.'; else; ix=zeros(0,2); return; end
ix=round(ix(all(isfinite(ix),2),:));
end
function key=sessionToken(name)
hit=regexp(char(name),'(?<!\d)(?:250)?(606|609|610|611|612)(?!\d)','tokens');
if isempty(hit); key=""; else; key=string(hit{end}{1}); end
end
