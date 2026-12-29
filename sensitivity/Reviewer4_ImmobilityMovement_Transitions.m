%% Reviewer 4: SWR timing around body and head movement transitions
% This preliminary, response-only analysis uses the same behavioral definitions
% as the study: movrestepoch for body movement/rest and fixsacepoch for
% head-movement epochs. It aligns unique SWR centres to body-movement onsets and
% offsets, and to head-movement onsets/offsets that occur during body rest.
%
% Run LOAD ONCE only if `sessions` is not already in the workspace. Then run
% ANALYSE TRANSITIONS as often as needed. Nothing is saved automatically.

clc;

%% LOAD ONCE (skip if sessions from another revision script are already loaded)
if ~exist('sessions','var') || isempty(sessions) || ~isfield(sessions,'Tracking')
    pathCatalog = swr_path('catalogue.mat');
    P = swr_catalogue(pathCatalog,'swrPath','swrFiles','trackingFiles','trackingPaths');
    swrPath = char(P.swrPath); swrFiles = P.swrFiles(:);
    trackingFiles = P.trackingFiles(:); trackingPaths = P.trackingPaths(:);
    if isstring(swrFiles); swrFiles = cellstr(swrFiles); end
    if isstring(trackingFiles); trackingFiles = cellstr(trackingFiles); end
    if isstring(trackingPaths); trackingPaths = cellstr(trackingPaths); end
    assert(numel(swrFiles)==numel(trackingFiles) && numel(swrFiles)==numel(trackingPaths), ...
        'The session catalogue contains unequal SWR and tracking entries.');
    sessions = repmat(struct('name','','SWR',[],'Tracking',[]),numel(swrFiles),1);
    fprintf('Loading %d SWR and tracking sessions from the session catalogue...\n',numel(swrFiles));
    for s = 1:numel(swrFiles)
        fprintf('  [Load %d/%d] %s\n',s,numel(swrFiles),swrFiles{s}); drawnow;
        A = load(fullfile(swrPath,swrFiles{s}),'SWR_results');
        B = load(fullfile(trackingPaths{s},trackingFiles{s}));
        sessions(s).name = swrFiles{s};
        if isfield(A,'SWR_results'); sessions(s).SWR=A.SWR_results; end
        sessions(s).Tracking = getTrackingData(B);
    end
    clear A B P s swrPath swrFiles trackingFiles trackingPaths pathCatalog
else
    fprintf('Using %d sessions already loaded in the workspace; no files reloaded.\n',numel(sessions));
end

%% ANALYSE TRANSITIONS (safe to rerun without reloading)
repoRoot = swr_path();
addpath(fullfile(repoRoot,'3Dmarms-main','Low_level_functions'));
assert(exist('movrestepoch','file')==2 && exist('fixsacepoch','file')==2, ...
    'Could not locate movrestepoch.m and fixsacepoch.m.');

% Immediate-transition analysis requested by the reviewer: this avoids
% averaging across the much longer, heterogeneous immobility periods.
cfg.window_s = 0.5;
cfg.bin_s = 0.10;
cfg.displaySmooth_s = 0.15; % display only; statistical tests use unsmoothed rates
cfg.immediateWindow_s = 0.5;
% A head transition is included only when body rest continues on both sides of
% the anchor by this duration; this isolates head movement during immobility.
cfg.requiredBodyRestFlank_s = 0.50;
cfg.rewardFaces = [5 6 9 10 13 14 21 22 25 26 29 30]; % Figure 4 labels
transitionQuadFile = swr_path('maze','3Dpartionswithfloor.mat');
transitionFaceCentres = quadrantCentres(loadQuadrants(transitionQuadFile));

transitionRates = rateTable();
transitionAudit = auditTable();
fprintf('\nReviewer 4: aligning SWRs to movement transitions in %d sessions...\n',numel(sessions));
for s = 1:numel(sessions)
    if isempty(sessions(s).SWR) || isempty(sessions(s).Tracking); continue; end
    fprintf('  [Analysis %d/%d] %s\n',s,numel(sessions),sessions(s).name); drawnow;
    T = sessions(s).Tracking;
    if ~isfield(T,'neural_time') || numel(T.neural_time)<2; continue; end
    eventTimes = uniqueSWRcentres(sessions(s).SWR);
    [bodyMove, bodyRest, headMove] = movementIntervals(T);
    [anchors, labels] = transitionAnchors(bodyMove, bodyRest, headMove, cfg);
    anchors = keepRewardAssociatedAnchors(T,anchors,labels,transitionFaceCentres,cfg.rewardFaces);
    for k = 1:numel(labels)
        R = alignedSessionRates(sessions(s).name,eventTimes,anchors{k},labels(k),cfg);
        transitionRates = [transitionRates; R]; %#ok<AGROW>
        transitionAudit = [transitionAudit; table(string(sessions(s).name),labels(k),numel(anchors{k}),numel(eventTimes), ...
            'VariableNames',transitionAudit.Properties.VariableNames)]; %#ok<AGROW>
    end
end

% Standardize each session's transition-aligned trace across the complete
% requested window. Raw rates remain in the table for effect-size interpretation.
transitionRates = addSessionZScores(transitionRates);
transitionTests = immediatePrePostTests(transitionRates,cfg);
makeTransitionFigure(transitionRates,cfg);

fprintf('\n============================================================\n');
fprintf('PASTEABLE REVIEWER 4 RESULTS: SWR TIMING AROUND TRANSITIONS\n');
fprintf('============================================================\n');
fprintf('Rates are session-level means of %g-s bins around each eligible transition.\n',cfg.bin_s);
fprintf('Transition anchors were restricted to reward-associated body locations or reward-directed head locations.\n');
fprintf('The plotted traces use %g-ms moving-average smoothing for visualization only; tests use unsmoothed rates.\n',1000*cfg.displaySmooth_s);
fprintf('Z-scored rates are standardized within each session and transition type across the full -%g to +%g s trace.\n',cfg.window_s,cfg.window_s);
fprintf('Pre/post comparison: mean rate in -%g to 0 s versus 0 to +%g s; two-sided paired sign-rank test.\n', ...
    cfg.immediateWindow_s,cfg.immediateWindow_s);
disp(transitionTests)
fprintf('Head transitions were restricted to body-rest periods with %g-s rest on both sides.\n',cfg.requiredBodyRestFlank_s);
fprintf('`transitionRates`, `transitionAudit`, and `transitionTests` remain in the workspace; no files were saved.\n');

%% REWARD-COUPLING DURING BODY IMMOBILITY (safe to run after sessions are loaded)
% This repeats the Figure-4 reward-versus-other logic after restricting both
% occupancy and SWR counts to body-rest samples. Rates are counts divided by
% the corresponding rest occupancy, not by total session duration.
assert(exist('sessions','var')==1 && ~isempty(sessions), ...
    'Run LOAD ONCE first, or retain `sessions` from another revision script.');
addpath(fullfile(swr_path(),'3Dmarms-main','Low_level_functions'));
quadFile = swr_path('maze','3Dpartionswithfloor.mat');
allQuads = loadQuadrants(quadFile);
faceCentres = quadrantCentres(allQuads);
rewardFaces = [5 6 9 10 13 14 21 22 25 26 29 30]; % study Figure 4 labels
minOtherOccupancy_s = 1;                           % Figure 4D criterion

immobilityRewardRates = rewardRateTable();
fprintf('\nReviewer 4: reward-site coupling during body immobility...\n');
for s=1:numel(sessions)
    if isempty(sessions(s).SWR) || isempty(sessions(s).Tracking); continue; end
    fprintf('  [Reward/rest %d/%d] %s\n',s,numel(sessions),sessions(s).name); drawnow;
    immobilityRewardRates=[immobilityRewardRates; sessionRestRewardRates(sessions(s).name,sessions(s).SWR,sessions(s).Tracking, ...
        faceCentres,rewardFaces,minOtherOccupancy_s)]; %#ok<AGROW>
end
rewardTests = rewardCouplingTests(immobilityRewardRates);
makeRewardCouplingFigure(immobilityRewardRates);
fprintf('\n============================================================\n');
fprintf('PASTEABLE REVIEWER 4 RESULTS: REWARD COUPLING DURING BODY REST\n');
fprintf('============================================================\n');
fprintf('Rates use only body-rest occupancy and body-rest SWRs. Other faces require >= %g s rest occupancy.\n',minOtherOccupancy_s);
disp(rewardTests)
fprintf('`immobilityRewardRates` and `rewardTests` remain in the workspace; no files were saved.\n');

function T = getTrackingData(S)
T=[];
if isfield(S,'TrackingData'); T=S.TrackingData; return; end
f=fieldnames(S);
for k=1:numel(f)
    if isstruct(S.(f{k})) && isfield(S.(f{k}),'neural_time'); T=S.(f{k}); return; end
end
end

function R = sessionRestRewardRates(session,Rsw,T,centres,rewardFaces,minOtherOcc)
R=rewardRateTable();
if ~isfield(T,'neural_time'); return; end
t=double(T.neural_time(:)); n=numel(t); if n<2; return; end
[~,restI,~]=movementIntervals(T);
restMask=inIntervals(t,restI);
body=[double(T.XPosition(:)) double(T.YPosition(:)) double(T.ZPosition(:))];
view=double(Head_Orientation_No_floors(T));
n=min([n,size(body,1),size(view,1)]); t=t(1:n); restMask=restMask(1:n); body=body(1:n,:); view=view(1:n,:);
bodyLabel=nearestFaceLabels(body,centres); viewLabel=nearestFaceLabels(view,centres);
dt=[diff(t); median(diff(t),'omitnan')]; dt(~isfinite(dt)|dt<0)=0;
events=uniqueSWRcentres(Rsw); if isempty(events); events=zeros(0,1); end
eventIndex=round(interp1(t,1:n,events,'nearest','extrap')); eventIndex=max(1,min(n,eventIndex));
eventIndex=eventIndex(restMask(eventIndex));
bodyEventLabels=bodyLabel(eventIndex); viewEventLabels=viewLabel(eventIndex);
[bReward,bOther,bRewardOcc,bOtherOcc]=rewardOtherRate(bodyLabel,bodyEventLabels,restMask,dt,rewardFaces,minOtherOcc);
[hReward,hOther,hRewardOcc,hOtherOcc]=rewardOtherRate(viewLabel,viewEventLabels,restMask,dt,rewardFaces,minOtherOcc);
R=table(string(session),bReward,bOther,hReward,hOther,bRewardOcc,bOtherOcc,hRewardOcc,hOtherOcc, ...
    'VariableNames',R.Properties.VariableNames);
end

function [rewardRate,otherRate,rewardOcc,otherOcc] = rewardOtherRate(sampleLabels,eventLabels,restMask,dt,rewardFaces,minOtherOcc)
maxFace=max(sampleLabels);
if isempty(maxFace) || maxFace<1
    rewardRate=NaN; otherRate=NaN; rewardOcc=0; otherOcc=0; return
end
allFaces=1:maxFace; occ=zeros(allFaces(end),1); cnt=zeros(allFaces(end),1);
for f=allFaces
    occ(f)=sum(dt(restMask & sampleLabels==f),'omitnan');
    cnt(f)=sum(eventLabels==f);
end
otherFaces=setdiff(allFaces,rewardFaces);
validOther=otherFaces(occ(otherFaces)>=minOtherOcc);
rewardOcc=sum(occ(rewardFaces)); otherOcc=sum(occ(validOther));
if rewardOcc>0; rewardRate=sum(cnt(rewardFaces))/rewardOcc; else; rewardRate=NaN; end
if otherOcc>0; otherRate=sum(cnt(validOther))/otherOcc; else; otherRate=NaN; end
end

function labels = nearestFaceLabels(points,centres)
labels=zeros(size(points,1),1);
for k=1:size(points,1)
    if all(isfinite(points(k,:)))
        [~,labels(k)]=min(sum((centres-points(k,:)).^2,2));
    end
end
end

function C = loadQuadrants(file)
Q=load(file); if isfield(Q,'all_quads'); C=double(Q.all_quads); return; end
f=fieldnames(Q);
for k=1:numel(f)
    x=Q.(f{k}); if isnumeric(x) && size(x,2)==3 && mod(size(x,1),4)==0; C=double(x); return; end
end
error('Could not locate an N-by-3 quadrant array in %s.',file);
end

function C = quadrantCentres(Q)
n=size(Q,1)/4; C=zeros(n,3);
for k=1:n; C(k,:)=mean(Q((k-1)*4+(1:4),:),1); end
end

function T = rewardCouplingTests(R)
defs={"BodyPosition",'BodyRewardRate','BodyOtherRate';"HeadDirection",'HeadRewardRate','HeadOtherRate'};
T=table();
for k=1:size(defs,1)
    a=R.(defs{k,2}); b=R.(defs{k,3}); keep=isfinite(a)&isfinite(b);
    if sum(keep)>=2; p=signrank(a(keep),b(keep),'tail','right'); else; p=NaN; end
    T=[T;table(defs{k,1},sum(keep),mean(a(keep)),median(a(keep)),mean(b(keep)),median(b(keep)), ...
        median(a(keep)./b(keep)),p,'VariableNames',{'Mode','Sessions','MeanRewardRate','MedianRewardRate','MeanOtherRate','MedianOtherRate','MedianRewardOverOther','PairedSignrankP_RewardGreater'})]; %#ok<AGROW>
end
end

function makeRewardCouplingFigure(R)
if isempty(R); return; end
figure('Color','w','Position',[150 150 760 390]); tl=tiledlayout(1,2,'TileSpacing','compact');
defs={'Body position','BodyRewardRate','BodyOtherRate';'Head direction','HeadRewardRate','HeadOtherRate'};
for k=1:2
    nexttile; a=R.(defs{k,2}); b=R.(defs{k,3}); keep=isfinite(a)&isfinite(b); hold on;
    plot([1 2],[a(keep) b(keep)]','Color',[.75 .75 .75]); scatter(ones(sum(keep),1),a(keep),22,[.50 0 .13],'filled'); scatter(2*ones(sum(keep),1),b(keep),22,[.25 .25 .25],'filled');
    xlim([.5 2.5]); xticks([1 2]); xticklabels({'Reward','Other'}); ylabel('SWR rate during body rest (events/s)'); title(defs{k,1}); grid on;
end
title(tl,'Occupancy-normalized reward coupling during body immobility');
end

function m=inIntervals(t,I)
m=false(size(t)); for k=1:size(I,1); m=m|(t>=I(k,1)&t<=I(k,2)); end
end

function centres = uniqueSWRcentres(R)
% Pool channels but merge centres within 50 ms so the same SWR is not counted
% multiple times when it is detected on adjacent contacts.
centres=zeros(0,1);
for c=1:numel(R)
    if ~isfield(R(c),'Indices') || ~isfield(R(c),'time'); continue; end
    ix=asNx2(R(c).Indices); t=double(R(c).time(:))/1000;
    ix(:,1)=max(1,ix(:,1)); ix(:,2)=min(numel(t),ix(:,2));
    ix=ix(ix(:,2)>=ix(:,1),:);
    centres=[centres; mean([t(ix(:,1)) t(ix(:,2))],2)]; %#ok<AGROW>
end
centres=sort(centres);
if isempty(centres); return; end
keep=[true; diff(centres)>0.05]; centres=centres(keep);
end

function [bodyMove,bodyRest,headMove] = movementIntervals(T)
[~,~,bodyMove,~,bodyRest,~,~,~]=movrestepoch(T);
[~,headMove,~,~,~,~,~]=fixsacepoch(T);
time=double(T.neural_time(:));
bodyMove=epochToTime(bodyMove,time); bodyRest=epochToTime(bodyRest,time); headMove=epochToTime(headMove,time);
end

function [anchors,labels] = transitionAnchors(bodyMove,bodyRest,headMove,cfg)
bodyOn=bodyMove(:,1); bodyOff=bodyMove(:,2);
% Head starts/ends are retained only when the animal remains body-stationary
% before and after the head transition.
headOn=headMove(:,1); headOff=headMove(:,2);
headOn=headOn(hasRestFlanks(headOn,bodyRest,cfg.requiredBodyRestFlank_s));
headOff=headOff(hasRestFlanks(headOff,bodyRest,cfg.requiredBodyRestFlank_s));
anchors={bodyOn,bodyOff,headOn,headOff};
labels=["BodyMovementOnset";"BodyMovementOffset";"HeadMovementOnsetDuringBodyRest";"HeadMovementOffsetDuringBodyRest"];
end

function keep = hasRestFlanks(x,restI,flank)
keep=false(numel(x),1);
for k=1:numel(x)
    keep(k)=any(restI(:,1)<=x(k)-flank & restI(:,2)>=x(k)+flank);
end
end

function R = alignedSessionRates(session,events,anchors,label,cfg)
R=rateTable();
if isempty(anchors); return; end
edges=-cfg.window_s:cfg.bin_s:cfg.window_s; centres=edges(1:end-1)+cfg.bin_s/2;
for b=1:numel(centres)
    perAnchor=zeros(numel(anchors),1);
    for a=1:numel(anchors)
        perAnchor(a)=sum(events>=anchors(a)+edges(b) & events<anchors(a)+edges(b+1))/cfg.bin_s;
    end
    R=[R;table(string(session),label,centres(b),mean(perAnchor),numel(anchors),NaN, ...
        'VariableNames',R.Properties.VariableNames)]; %#ok<AGROW>
end
end

function tests = immediatePrePostTests(R,cfg)
tests=table(); if isempty(R); return; end
u=unique(R.Transition);
for k=1:numel(u)
    z=R(R.Transition==u(k),:); [g,session]=findgroups(z.Session);
    pre=splitapply(@(rate,t) mean(rate(t>=-cfg.immediateWindow_s & t<0),'omitnan'),z.Rate_eventsPer_s,z.TimeFromTransition_s,g);
    post=splitapply(@(rate,t) mean(rate(t>=0 & t<cfg.immediateWindow_s),'omitnan'),z.Rate_eventsPer_s,z.TimeFromTransition_s,g);
    preZ=splitapply(@(rate,t) mean(rate(t>=-cfg.immediateWindow_s & t<0),'omitnan'),z.ZRate,z.TimeFromTransition_s,g);
    postZ=splitapply(@(rate,t) mean(rate(t>=0 & t<cfg.immediateWindow_s),'omitnan'),z.ZRate,z.TimeFromTransition_s,g);
    nAnchors=splitapply(@max,z.NTransitions,g);
    keep=isfinite(pre)&isfinite(post);
    if sum(keep)>=2; p=signrank(pre(keep),post(keep),'tail','both'); else; p=NaN; end
    tests=[tests;table(string(u(k)),sum(keep),sum(nAnchors(keep)),mean(pre(keep)),mean(post(keep)), ...
        mean(post(keep)-pre(keep)),median(post(keep)-pre(keep)),mean(preZ(keep)),mean(postZ(keep)),p, ...
        'VariableNames',{'Transition','Sessions','Transitions','MeanPreRate','MeanPostRate','MeanPostMinusPre','MedianPostMinusPre','MeanPreZ','MeanPostZ','PairedSignrankP'})]; %#ok<AGROW>
end
end

function makeTransitionFigure(R,cfg)
if isempty(R); warning('No eligible movement transitions were found.'); return; end
figure('Color','w','Position',[80 100 1550 700]); tl=tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
u=unique(R.Transition);
for k=1:numel(u)
    z=R(R.Transition==u(k),:); [g,~]=findgroups(z.TimeFromTransition_s);
    m=splitapply(@mean,z.Rate_eventsPer_s,g); sem=splitapply(@(x) std(x)/sqrt(sum(isfinite(x))),z.Rate_eventsPer_s,g);
    t=splitapply(@mean,z.TimeFromTransition_s,g); hold on;
    smoothBins=max(1,round(cfg.displaySmooth_s/cfg.bin_s));
    m=movmean(m,smoothBins,'Endpoints','shrink'); sem=movmean(sem,smoothBins,'Endpoints','shrink');
    nexttile(k); hold on;
    fill([t;flipud(t)],[m-sem;flipud(m+sem)],[0.84 0.87 0.94],'EdgeColor','none');
    plot(t,m,'k','LineWidth',1.7); xline(0,'--','Color',[0.65 0 0]); yline(0,'k:');
    xlim([-cfg.window_s cfg.window_s]); xlabel('Time from transition (s)'); ylabel('SWR rate (events/s)');
    title(strrep(u(k),'_',' ')); grid on;
    mz=splitapply(@mean,z.ZRate,g); semz=splitapply(@(x) std(x)/sqrt(sum(isfinite(x))),z.ZRate,g);
    mz=movmean(mz,smoothBins,'Endpoints','shrink'); semz=movmean(semz,smoothBins,'Endpoints','shrink');
    nexttile(k+4); hold on;
    fill([t;flipud(t)],[mz-semz;flipud(mz+semz)],[0.94 0.84 0.84],'EdgeColor','none');
    plot(t,mz,'Color',[0.65 0 0],'LineWidth',1.7); xline(0,'--','Color',[0.65 0 0]); yline(0,'k:');
    xlim([-cfg.window_s cfg.window_s]); xlabel('Time from transition (s)'); ylabel('SWR rate (z)');
    title([strrep(u(k),'_',' ') ' — z-scored']); grid on;
end
% No figure-level title: some MATLAB graphics configurations reject a title on
% tiled layouts. Individual panels contain the transition and units.
end

function anchors = keepRewardAssociatedAnchors(T,anchors,labels,centres,rewardFaces)
% Body-transition anchors must occur at a reward body-location. Head-transition
% anchors must occur while the animal is oriented toward a reward face.
t=double(T.neural_time(:));
body=[double(T.XPosition(:)) double(T.YPosition(:)) double(T.ZPosition(:))];
view=double(Head_Orientation_No_floors(T));
n=min([numel(t),size(body,1),size(view,1)]);
t=t(1:n); bodyLabel=nearestFaceLabels(body(1:n,:),centres); viewLabel=nearestFaceLabels(view(1:n,:),centres);
for k=1:numel(anchors)
    if isempty(anchors{k}); continue; end
    ix=round(interp1(t,1:n,anchors{k},'nearest','extrap')); ix=max(1,min(n,ix));
    if contains(labels(k),'BodyMovement')
        anchors{k}=anchors{k}(ismember(bodyLabel(ix),rewardFaces));
    else
        anchors{k}=anchors{k}(ismember(viewLabel(ix),rewardFaces));
    end
end
end

function R = addSessionZScores(R)
R.ZRate = nan(height(R),1);
if isempty(R); return; end
[g,~] = findgroups(R.Session,R.Transition);
for k=1:max(g)
    ix=(g==k); x=R.Rate_eventsPer_s(ix); s=std(x,'omitnan');
    if isfinite(s) && s>0
        R.ZRate(ix)=(x-mean(x,'omitnan'))./s;
    else
        R.ZRate(ix)=0;
    end
end
end

function I = epochToTime(E,t)
I=zeros(0,2); if isempty(E); return; end
E=double(E); if size(E,2)~=2 && size(E,1)==2; E=E.'; end
if size(E,2)~=2; return; end
n=numel(t); isIndex=all(abs(E(:)-round(E(:)))<1e-6) && all(E(:)>=1) && all(E(:)<=n);
if isIndex; I=[t(round(E(:,1))) t(round(E(:,2)))]; else; I=E; end
I=sortrows(I(isfinite(I(:,1)) & isfinite(I(:,2)) & I(:,2)>I(:,1),:));
end

function ix = asNx2(ix)
if isempty(ix); ix=zeros(0,2); return; end
ix=double(ix); if size(ix,2)==2; elseif size(ix,1)==2; ix=ix.'; else; ix=zeros(0,2); return; end
ix=round(ix(all(isfinite(ix),2),:));
end

function T = rateTable()
T=table(strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'Session','Transition','TimeFromTransition_s','Rate_eventsPer_s','NTransitions','ZRate'});
end

function T = auditTable()
T=table(strings(0,1),strings(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'Session','Transition','EligibleTransitions','UniqueSWRs'});
end

function T = rewardRateTable()
T=table(strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'Session','BodyRewardRate','BodyOtherRate','HeadRewardRate','HeadOtherRate', ...
    'BodyRewardOccupancy_s','BodyOtherOccupancy_s','HeadRewardOccupancy_s','HeadOtherOccupancy_s'});
end
