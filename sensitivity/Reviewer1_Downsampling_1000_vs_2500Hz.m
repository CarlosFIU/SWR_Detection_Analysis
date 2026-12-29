%% Reviewer 1: 1-kHz versus 2.5-kHz interval-overlap comparison
% Compares stored SWR candidate (Indices), ripple (SWR_Ripple_Indices), and
% sharp-wave (SWR_SW_Indices) intervals. Sample indices are converted to
% relative recording time, so recordings at different sampling rates can be
% compared directly.
%
% Matching rule: an old and new interval are considered the same if their full
% intervals overlap after each is extended by 100 ms on both sides. Matching is
% one-to-one; when more than one eligible interval exists, the pair with the
% greatest extended-interval overlap is selected. This avoids centre-time
% matching and ensures every event type is evaluated using its full interval.

clc;
oldDir = swr_path('sampling','old_prechecked_1000Hz');
newDir = swr_path('sampling','New_prechecked_2500hz');
intervalPadding_ms = 100;
deduplicateGap_ms = 50; % merge the same SWR detected on multiple contacts

assert(exist(oldDir,'dir')==7,'Missing 1-kHz folder: %s',oldDir);
assert(exist(newDir,'dir')==7,'Missing 2.5-kHz folder: %s',newDir);
oldFiles=dir(fullfile(oldDir,'*.mat')); newFiles=dir(fullfile(newDir,'*.mat'));
oldNames=string({oldFiles.name}); newNames=string({newFiles.name});
oldKeys=strings(size(oldNames)); newKeys=strings(size(newNames));
for k=1:numel(oldNames); oldKeys(k)=sessionToken(oldNames(k)); end
for k=1:numel(newNames); newKeys(k)=sessionToken(newNames(k)); end
commonKeys=intersect(oldKeys,newKeys,'stable'); commonKeys=commonKeys(commonKeys~="");
fprintf('Reviewer 1: 1-kHz versus 2.5-kHz re-detection comparison\n');
fprintf('  1-kHz files: %d | 2.5-kHz files: %d | session-token pairs: %d\n',numel(oldFiles),numel(newFiles),numel(commonKeys));
fprintf('  Interval rule: any overlap after +/- %g ms padding of both intervals.\n',intervalPadding_ms);
fprintf('  Within-session contacts are pooled; duplicate contact detections within %g ms are merged before comparison.\n',deduplicateGap_ms);
assert(~isempty(commonKeys),'No matching session tokens found in the two folders.');

fileSummary=summaryTable(); channelSummary=channelTable();
for f=1:numel(commonKeys)
    key=commonKeys(f); oi=find(oldKeys==key,1,'first'); ni=find(newKeys==key,1,'first'); pairName="Session_"+key;
    fprintf('  [Pair %d/%d] session %s\n      old: %s\n      new: %s\n',f,numel(commonKeys),key,oldNames(oi),newNames(ni)); drawnow;
    O=load(fullfile(oldDir,oldFiles(oi).name),'SWR_results'); N=load(fullfile(newDir,newFiles(ni).name),'SWR_results');
    if ~isfield(O,'SWR_results') || ~isfield(N,'SWR_results'); warning('%s lacks SWR_results; skipped.',pairName); clear O N; continue; end
    [F,C]=compareSession(pairName,O.SWR_results,N.SWR_results,intervalPadding_ms,deduplicateGap_ms);
    fileSummary=[fileSummary;F]; channelSummary=[channelSummary;C]; %#ok<AGROW>
    clear O N F C
end

pooledSummary=poolOutcomes(channelSummary);
fprintf('\n============================================================\n');
fprintf('PASTEABLE REVIEWER 1 RESULTS: 1-kHz VS 2.5-kHz RE-DETECTION\n');
fprintf('============================================================\n');
fprintf('Same = full intervals overlap after +/- %g ms padding; no centre-time matching was used.\n',intervalPadding_ms);
fprintf('Intervals were pooled across contacts and duplicate contact detections within %g ms were merged before matching.\n',deduplicateGap_ms);
disp(pooledSummary)
fprintf('\nPer-file/component summary:\n'); disp(fileSummary)
fprintf('`fileSummary`, `channelSummary`, and `pooledSummary` remain in the workspace; no large files were saved.\n');

function [F,C]=compareSession(name,oldR,newR,pad,dedupGap)
C=channelTable();
defs={'SWRCandidate','Indices';'Ripple','SWR_Ripple_Indices';'SharpWave','SWR_SW_Indices'};
for d=1:size(defs,1)
    oldI=pooledIntervalsMs(oldR,defs{d,2}); newI=pooledIntervalsMs(newR,defs{d,2});
    oldI=mergeDuplicateIntervals(oldI,dedupGap); newI=mergeDuplicateIntervals(newI,dedupGap);
    [oldMatch,newMatch]=oneToOneIntervalMatch(oldI,newI,pad);
    matched=numel(oldMatch); removed=size(oldI,1)-matched; added=size(newI,1)-matched;
    C=[C;table(name,0,string(defs{d,1}),size(oldI,1),size(newI,1),matched,removed,added, ...
        'VariableNames',C.Properties.VariableNames)]; %#ok<AGROW>
end
F=aggregateFileRows(C,name);
end

function I=pooledIntervalsMs(R,field)
I=zeros(0,2);
for ch=1:numel(R)
    I=[I;eventIntervalsMs(R(ch),field)]; %#ok<AGROW>
end
I=sortrows(I,1);
end

function I=mergeDuplicateIntervals(I,gap)
if isempty(I); return; end
I=sortrows(I,1); merged=I(1,:);
for k=2:size(I,1)
    if I(k,1)<=merged(end,2)+gap
        merged(end,2)=max(merged(end,2),I(k,2));
    else
        merged(end+1,:)=I(k,:); %#ok<AGROW>
    end
end
I=merged;
end

function I=eventIntervalsMs(R,field)
I=zeros(0,2);
if ~isfield(R,field) || ~isfield(R,'time') || isempty(R.(field)); return; end
ix=asNx2(R.(field)); t=double(R.time(:)); if isempty(ix)||isempty(t); return; end
ix(:,1)=max(ix(:,1),1); ix(:,2)=min(ix(:,2),numel(t)); ix=ix(ix(:,2)>=ix(:,1),:);
I=[t(ix(:,1)) t(ix(:,2))]-t(1); % recording-relative interval times
if max(t)<1e4; I=1000*I; end    % seconds-to-ms conversion when applicable
I=sortrows(I,1);
end

function [oldMatch,newMatch]=oneToOneIntervalMatch(oldI,newI,pad)
oldMatch=zeros(0,1); newMatch=zeros(0,1); if isempty(oldI)||isempty(newI); return; end
usedNew=false(size(newI,1),1);
for o=1:size(oldI,1)
    overlapStart=max(oldI(o,1)-pad,newI(:,1)-pad);
    overlapEnd=min(oldI(o,2)+pad,newI(:,2)+pad);
    eligible=~usedNew & overlapEnd>=overlapStart;
    if any(eligible)
        score=overlapEnd-overlapStart; score(~eligible)=-Inf;
        [~,n]=max(score); oldMatch(end+1,1)=o; newMatch(end+1,1)=n; usedNew(n)=true; %#ok<AGROW>
    end
end
end

function F=aggregateFileRows(C,name)
F=summaryTable();
for k=1:numel(unique(C.Component))
    u=unique(C.Component); z=C(C.Component==u(k),:);
    F=[F;table(name,u(k),sum(z.OldEvents),sum(z.NewEvents),sum(z.MatchedEvents),sum(z.RemovedFrom1kHz),sum(z.AddedAt2p5kHz), ...
        NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN, ...
        'VariableNames',F.Properties.VariableNames)]; %#ok<AGROW>
end
end

function P=poolOutcomes(C)
P=summaryTable(); if isempty(C); return; end
u=unique(C.Component);
for k=1:numel(u)
    z=C(C.Component==u(k),:); old=sum(z.OldEvents); new=sum(z.NewEvents); matched=sum(z.MatchedEvents); removed=sum(z.RemovedFrom1kHz); added=sum(z.AddedAt2p5kHz);
    overall=matched+removed+added;
    P=[P;table("AllSessions",u(k),old,new,matched,removed,added,overall, ...
        100*matched/max(overall,1),100*removed/max(overall,1),100*added/max(overall,1), ...
        100*matched/max(old,1),100*removed/max(old,1),100*matched/max(new,1),100*added/max(new,1), ...
        'VariableNames',P.Properties.VariableNames)]; %#ok<AGROW>
end
end

function T=summaryTable()
T=table(strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'File','Component','OldEvents','NewEvents','MatchedEvents','RemovedFrom1kHz','AddedAt2p5kHz','OverallUniqueEvents','PctOverallSame','PctOverallRemoved','PctOverallAdded','PctOldSame','PctOldRemoved','PctNewSame','PctNewAdded'});
end

function T=channelTable()
T=table(strings(0,1),zeros(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'File','Channel','Component','OldEvents','NewEvents','MatchedEvents','RemovedFrom1kHz','AddedAt2p5kHz'});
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
