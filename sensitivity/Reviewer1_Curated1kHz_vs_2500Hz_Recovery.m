%% Reviewer 1: recovery of curated 1-kHz SWRs by 2.5-kHz re-detection
% Reference events: finalized 1-kHz SWR_results loaded from the session
% catalogue (the curated Leopold L recordings, e.g., 250606--250612).
% Test events: independently re-detected 2.5-kHz candidates in the New folder.
% Channels are paired only by ChannelNum. Event matching uses recording-relative
% time and full interval overlap after +/-100 ms padding; indices are used only
% to retrieve each structure's own timestamps, never compared across rates.
%
% IMPORTANT: This assumes `Indices` in the catalogue file is the finalized
% curated-SWR set. The script prints every selected session reference file so
% this can be verified before reporting the result.

clc;
catalogueFile=swr_path('catalogue.mat');
newDir=swr_path('sampling','New_prechecked_2500hz');
intervalPadding_ms=100;
strictOverlapFraction=0.50;
commonGrid_ms=(-40:1:40)';

P=swr_catalogue(catalogueFile,'swrPath','swrFiles'); curatedDir=char(P.swrPath); curatedFiles=string(P.swrFiles(:));
newFiles=dir(fullfile(newDir,'*.mat')); newNames=string({newFiles.name}); newKeys=strings(size(newNames));
for k=1:numel(newNames); newKeys(k)=sessionToken(newNames(k)); end
keys=unique(newKeys(newKeys~=""),'stable'); assert(~isempty(keys),'No 2.5-kHz session tokens found.');

recoveryRows=recoveryTable(); phaseRows=phaseTable(); channelPairs=pairTable();
fprintf('Reviewer 1: recovery of curated 1-kHz SWRs by 2.5-kHz candidates\n');
fprintf('  Broad recovery: full interval overlap after +/- %g ms padding.\n',intervalPadding_ms);
fprintf('  Strict recovery: >= %.0f%% unpadded overlap of the shorter interval.\n',100*strictOverlapFraction);
for s=1:numel(keys)
    key=keys(s); newIndex=find(newKeys==key,1,'first');
    % Select the finalized Leopold recording from the catalogue by BOTH its
    % animal identifier (L_seq2) and recording token (e.g., 250606).
    curatedIndex=find(contains(curatedFiles,"L_seq2",'IgnoreCase',true) & contains(curatedFiles,"250"+key),1,'first');
    if isempty(curatedIndex)
        warning('No L_seq2 curated catalogue file found for session %s; skipped.',key); continue
    end
    fprintf('  [Session %d/%d] %s\n    curated reference: %s\n    2.5-kHz candidate: %s\n', ...
        s,numel(keys),key,curatedFiles(curatedIndex),newNames(newIndex)); drawnow;
    A=load(fullfile(curatedDir,char(curatedFiles(curatedIndex))),'SWR_results');
    B=load(fullfile(newDir,newFiles(newIndex).name),'SWR_results');
    [idsA,idsB]=channelIDs(A.SWR_results,B.SWR_results,"Session_"+key); common=intersect(idsA,idsB,'stable');
    for c=1:numel(common)
        ia=find(idsA==common(c),1,'first'); ib=find(idsB==common(c),1,'first');
        channelPairs=[channelPairs;table("Session_"+key,common(c),ia,ib,'VariableNames',channelPairs.Properties.VariableNames)]; %#ok<AGROW>
        ref=events(A.SWR_results(ia)); test=events(B.SWR_results(ib));
        [broadRef,broadTest]=intervalPairs(ref.interval,test.interval,intervalPadding_ms,0);
        [strictRef,strictTest]=intervalPairs(ref.interval,test.interval,intervalPadding_ms,strictOverlapFraction);
        recoveryRows=[recoveryRows;table("Session_"+key,common(c),size(ref.interval,1),size(test.interval,1), ...
            numel(broadRef),size(ref.interval,1)-numel(broadRef),size(test.interval,1)-numel(broadTest),numel(strictRef), ...
            'VariableNames',recoveryRows.Properties.VariableNames)]; %#ok<AGROW>
        % Phase/timing is evaluated only for strict recovered curated events.
        for m=1:numel(strictRef)
            for q=1:2
                if q==1; signalField='Bandpass'; component="Ripple"; else; signalField='SharpWavepass'; component="SharpWave"; end
                [oldPeak,oldWave]=peakAndWave(A.SWR_results(ia),ref.index(strictRef(m),:),signalField,commonGrid_ms);
                [newPeak,newWave]=peakAndWave(B.SWR_results(ib),test.index(strictTest(m),:),signalField,commonGrid_ms);
                phaseRows=[phaseRows;table("Session_"+key,common(c),component,newPeak-oldPeak,waveCorrelation(oldWave,newWave), ...
                    'VariableNames',phaseRows.Properties.VariableNames)]; %#ok<AGROW>
            end
        end
    end
    clear A B
end

recoverySummary=summarizeRecovery(recoveryRows); curatedPhaseSummary=summarizePhase(phaseRows);
fprintf('\n============================================================\n');
fprintf('PASTEABLE REVIEWER 1 RESULTS: CURATED 1-kHz SWR RECOVERY\n');
fprintf('============================================================\n');
fprintf('Curated reference = catalogue SWR_results.Indices; 2.5-kHz test = New-folder SWR_results.Indices.\n');
disp(recoverySummary)
fprintf('\nTiming/phase of strict recovered curated events (new 2.5-kHz minus curated 1-kHz peak time, ms):\n');
disp(curatedPhaseSummary)
fprintf('`recoveryRows`, `recoverySummary`, `phaseRows`, `curatedPhaseSummary`, and `channelPairs` remain in the workspace; no files were saved.\n');

function E=events(R)
E=struct('interval',zeros(0,2),'index',zeros(0,2)); if ~isfield(R,'Indices')||~isfield(R,'time')||isempty(R.Indices); return; end
ix=asNx2(R.Indices); t=relativeMs(R.time,R.Samplingrate); ix(:,1)=max(ix(:,1),1); ix(:,2)=min(ix(:,2),numel(t)); ix=ix(ix(:,2)>=ix(:,1),:);
I=[t(ix(:,1)) t(ix(:,2))]; [I,ord]=sortrows(I,1); E.interval=I; E.index=ix(ord,:);
end

function [peakMs,wave]=peakAndWave(R,ix,signalField,grid)
if ~isfield(R,signalField); peakMs=NaN; wave=nan(size(grid)); return; end
t=relativeMs(R.time,R.Samplingrate); x=double(R.(signalField)(:)); ix(1)=max(1,ix(1)); ix(2)=min(numel(x),ix(2));
[~,p]=max(abs(x(ix(1):ix(2)))); p=ix(1)+p-1; peakMs=t(p); wave=interp1(t,x,peakMs+grid,'linear',NaN);
end
function r=waveCorrelation(a,b)
keep=isfinite(a)&isfinite(b); if sum(keep)<10||std(a(keep))==0||std(b(keep))==0; r=NaN; return; end
Q=corrcoef(a(keep),b(keep)); r=Q(1,2);
end
function T=summarizePhase(R)
T=table(); u=unique(R.Component);
for k=1:numel(u)
    z=R(R.Component==u(k),:); corrValues=z.WaveformCorrelation(isfinite(z.WaveformCorrelation));
    T=[T;table(u(k),height(z),median(z.PeakTimeShift_ms,'omitnan'),median(abs(z.PeakTimeShift_ms),'omitnan'),median(corrValues,'omitnan'), ...
        prctile(corrValues,25),prctile(corrValues,75), ...
        'VariableNames',{'Component','StrictRecoveredEvents','MedianPeakTimeShift_ms','MedianAbsPeakTimeShift_ms','MedianWaveformCorrelation','CorrelationQ1','CorrelationQ3'})]; %#ok<AGROW>
end
end

function [ia,ib]=intervalPairs(A,B,pad,minFrac)
ia=zeros(0,1); ib=zeros(0,1); used=false(size(B,1),1);
for i=1:size(A,1)
    paddedStart=max(A(i,1)-pad,B(:,1)-pad); paddedEnd=min(A(i,2)+pad,B(:,2)+pad);
    rawStart=max(A(i,1),B(:,1)); rawEnd=min(A(i,2),B(:,2)); rawOverlap=max(0,rawEnd-rawStart);
    rawFraction=rawOverlap./max(eps,min(A(i,2)-A(i,1),B(:,2)-B(:,1)));
    ok=~used & paddedEnd>=paddedStart & rawFraction>=minFrac;
    if any(ok); score=rawOverlap; score(~ok)=-Inf; [~,j]=max(score); ia(end+1,1)=i; ib(end+1,1)=j; used(j)=true; end %#ok<AGROW>
end
end

function [a,b]=channelIDs(A,B,session)
a=strings(numel(A),1); b=strings(numel(B),1);
for k=1:numel(A); a(k)=channelID(A(k)); end
for k=1:numel(B); b(k)=channelID(B(k)); end
if any(a=="")||any(b==""); error('%s: ChannelNum is required in both structures.',session); end
end
function id=channelID(R)
id=""; if isfield(R,'ChannelNum') && ~isempty(R.ChannelNum); id=string(R.ChannelNum); end
end
function ms=relativeMs(time,fs)
t=double(time(:)); dt=median(diff(t),'omitnan'); if abs(dt-1/double(fs))<abs(dt-1000/double(fs)); t=1000*t; end; ms=t-t(1);
end
function T=summarizeRecovery(R)
curated=sum(R.Curated1kHz); candidates=sum(R.Candidates2p5kHz); broad=sum(R.BroadRecovered); strict=sum(R.StrictRecovered); notRecovered=curated-broad; extra=candidates-broad;
T=table(curated,candidates,broad,notRecovered,extra,strict, ...
    100*broad/max(curated,1),100*notRecovered/max(curated,1),100*extra/max(candidates,1),100*strict/max(curated,1), ...
    'VariableNames',{'Curated1kHzEvents','Candidates2p5kHz','BroadRecovered','CuratedNotRecovered','Extra2p5kHzCandidates','StrictRecovered', ...
    'PctCuratedRecoveredBroad','PctCuratedNotRecovered','Pct2p5kHzExtra','PctCuratedRecoveredStrict'});
end
function T=recoveryTable()
T=table(strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'Session','Channel','Curated1kHz','Candidates2p5kHz','BroadRecovered','CuratedNotRecovered','Extra2p5kHz','StrictRecovered'});
end
function T=pairTable()
T=table(strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),'VariableNames',{'Session','ChannelNum','CuratedChannelIndex','CandidateChannelIndex'});
end
function T=phaseTable()
T=table(strings(0,1),strings(0,1),strings(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'Session','Channel','Component','PeakTimeShift_ms','WaveformCorrelation'});
end
function ix=asNx2(ix)
if isempty(ix); ix=zeros(0,2); return; end; ix=double(ix); if size(ix,2)==2; elseif size(ix,1)==2; ix=ix.'; else; ix=zeros(0,2); return; end; ix=round(ix(all(isfinite(ix),2),:));
end
function key=sessionToken(name)
hit=regexp(char(name),'(?<!\d)(?:250)?(606|609|610|611|612)(?!\d)','tokens'); if isempty(hit); key=""; else; key=string(hit{end}{1}); end
end
