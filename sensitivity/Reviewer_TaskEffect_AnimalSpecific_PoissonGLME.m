%% Reviewer response: task effect, animal-specific and within-session controls
% Addresses the concern that task differences could reflect animal, subfield,
% recording period, behavior, task order, or unequal epoch duration.
%
% Outputs:
%   1) PB is retained descriptively but excluded from Foraging-vs-Memory tests.
%   2) Separate C and L Poisson GLMEs: SWRcount ~ Task + BodySpeedZ +
%      HeadSpeedZ + (1|Session), with log(occupancy) as an offset.
%   3) A paired, within-recording L analysis for sessions containing both
%      Foraging and Memory epochs.
%
% No log-rate transform and no epsilon are used.  The offset controls unequal
% bin/epoch duration directly.  This script loads the catalogue itself and
% never saves raw SWR or TrackingData structures.

%% Settings
codeRoot = swr_path();
catalogPath = swr_path('catalogue.mat');
epochInfoPath = swr_path('recording_notes.xlsx');
outDir = fullfile(fileparts(mfilename('fullpath')),'All_reviewer_response_output');
binSeconds = 1;              % fixed exposure bin for behavior-adjusted count model
mergeChannels = false;       % false matches prior channel-level event counting
mergeGap_s = 0.010;          % used only if mergeChannels is true

assert(exist(catalogPath,'file')==2,'Catalogue not found: %s',catalogPath);
assert(exist(epochInfoPath,'file')==2,'Recording notes not found: %s',epochInfoPath);
if ~exist(outDir,'dir'); mkdir(outDir); end
addpath(fullfile(codeRoot,'3Dmarms-main','Low_level_functions'));
assert(exist('TracVelocity','file')==2 && exist('HeadSpeed','file')==2, ...
    'Required tracking functions were not found on the MATLAB path.');

P = swr_catalogue(catalogPath,'swrPath','swrFiles','trackingFiles','trackingPaths');
swrFiles = cellstr(string(P.swrFiles(:))); trackingFiles = cellstr(string(P.trackingFiles(:)));
trackingPaths = cellstr(string(P.trackingPaths(:))); swrPath = char(P.swrPath);
assert(numel(swrFiles)==numel(trackingFiles) && numel(swrFiles)==numel(trackingPaths), ...
    'Catalogue SWR and Tracking lists are not aligned.');

notes = readtable(epochInfoPath,'VariableNamingRule','preserve');
units = buildTaskUnits(swrFiles,swrPath,trackingFiles,trackingPaths,notes);
fprintf('\nReviewer task-effect analysis: %d epoch-aware analysis units from %d catalogue sessions.\n',numel(units),numel(swrFiles));
fprintf('PB is loaded only for descriptive accounting and is excluded from task GLMEs.\n');

BinTable = emptyBinTable(); EpochTable = emptyEpochTable();
for u = 1:numel(units)
    U = units(u);
    fprintf('  [Unit %d/%d] %s | %s | %s\n',u,numel(units),U.Subject,U.Session,U.Task); drawnow;
    try
        A = load(U.SWRPath,'SWR_results'); B = load(U.TrackingPath);
        T = extractTracking(B); assert(~isempty(T),'TrackingData not found.');
        [bins,epochRow] = makeUnitBins(A.SWR_results,T,U,binSeconds,mergeChannels,mergeGap_s);
        BinTable = [BinTable; bins]; %#ok<AGROW>
        EpochTable = [EpochTable; epochRow]; %#ok<AGROW>
    catch ME
        warning('Skipping unit %d (%s): %s',u,U.Session,ME.message);
    end
end
assert(~isempty(BinTable),'No usable bins were created.');

% Global speed z-scoring is performed only over C/L rows used in task models.
useCL = ismember(string(BinTable.Subject),["C","L"]);
BinTable.BodySpeedZ = nan(height(BinTable),1); BinTable.HeadSpeedZ = nan(height(BinTable),1);
BinTable.BodySpeedZ(useCL) = zscoreSafe(BinTable.BodySpeed_cm_s(useCL));
BinTable.HeadSpeedZ(useCL) = zscoreSafe(BinTable.HeadSpeed_deg_s(useCL));

%% Animal-specific behavior-adjusted task GLMEs
GLMEResults = emptyGLMEResultTable();
for animal = ["C","L"]
    D = BinTable(BinTable.Subject==animal & BinTable.Occupancy_s>0 & ...
        isfinite(BinTable.BodySpeedZ) & isfinite(BinTable.HeadSpeedZ),:);
    D.Task = categorical(D.Task,{'Foraging','Memory'}); D.Session = categorical(D.Session);
    fprintf('\n%s: %d bins, %d sessions, %d Foraging / %d Memory bins\n',animal,height(D),numel(categories(D.Session)),sum(D.Task=='Foraging'),sum(D.Task=='Memory'));
    if numel(unique(D.Task))<2 || height(D)<10
        warning('%s lacks usable data in both task conditions; model skipped.',animal); continue;
    end
    mdl = fitglme(D,'SWRcount ~ Task + BodySpeedZ + HeadSpeedZ + (1|Session)', ...
        'Distribution','Poisson','Link','log','Offset',log(D.Occupancy_s),'FitMethod','Laplace');
    GLMEResults = [GLMEResults; summarizeGLME(mdl,animal,'Animal-specific behavior-adjusted task GLME')]; %#ok<AGROW>
    disp(mdl.Coefficients)
end

%% Formal test of whether the task association differs between C and L
Dint = BinTable(useCL & BinTable.Occupancy_s>0 & isfinite(BinTable.BodySpeedZ) & isfinite(BinTable.HeadSpeedZ),:);
Dint.Subject = categorical(Dint.Subject,{'C','L'}); Dint.Task = categorical(Dint.Task,{'Foraging','Memory'}); Dint.Session = categorical(Dint.Session);
mdlAnimalByTask = fitglme(Dint,'SWRcount ~ Subject*Task + BodySpeedZ + HeadSpeedZ + (1|Session)', ...
    'Distribution','Poisson','Link','log','Offset',log(Dint.Occupancy_s),'FitMethod','Laplace');
AnimalTaskInteraction = summarizeGLME(mdlAnimalByTask,'C_and_L','Animal-by-Task interaction GLME');

%% L within-session paired Foraging vs Memory rate comparison
L = EpochTable(EpochTable.Subject=="L" & EpochTable.Valid,:);
pairedSessions = intersect(unique(L.Session(L.Task=="Foraging")),unique(L.Session(L.Task=="Memory")));
PairedL = emptyPairedTable();
for k=1:numel(pairedSessions)
    S = pairedSessions(k); f=L(L.Session==S & L.Task=="Foraging",:); m=L(L.Session==S & L.Task=="Memory",:);
    if height(f)==1 && height(m)==1 && f.Occupancy_s>0 && m.Occupancy_s>0
        PairedL = [PairedL; table(S,f.SWRcount/f.Occupancy_s,m.SWRcount/m.Occupancy_s, ...
            f.SWRcount,f.Occupancy_s,m.SWRcount,m.Occupancy_s, ...
            'VariableNames',PairedL.Properties.VariableNames)]; %#ok<AGROW>
    end
end
if height(PairedL)>=2
    [pLgreater,~,statsL] = signrank(PairedL.MemoryRate_events_s,PairedL.ForagingRate_events_s,'Tail','right');
    pLtwo = signrank(PairedL.MemoryRate_events_s,PairedL.ForagingRate_events_s,'Tail','both');
    pLlower = signrank(PairedL.MemoryRate_events_s,PairedL.ForagingRate_events_s,'Tail','left');
else
    pLgreater=NaN; pLlower=NaN; pLtwo=NaN; statsL=struct('signedrank',NaN);
end

%% Pasteable results
fprintf('\n============================================================\n');
fprintf('PASTEABLE REVIEWER RESPONSE RESULTS: TASK-EFFECT CONTROLS\n');
fprintf('============================================================\n');
fprintf('Usable epoch units: C=%d, L=%d, PB=%d (PB excluded from task contrasts).\n', ...
    sum(EpochTable.Subject=="C" & EpochTable.Valid),sum(EpochTable.Subject=="L" & EpochTable.Valid),sum(EpochTable.Subject=="PB" & EpochTable.Valid));
fprintf('Poisson GLME formula within each animal: SWRcount ~ Task + BodySpeedZ + HeadSpeedZ + (1|Session), Offset=log(Occupancy_s).\n');
disp(GLMEResults)
fprintf('Formal C-versus-L task-heterogeneity model: SWRcount ~ Subject*Task + BodySpeedZ + HeadSpeedZ + (1|Session).\n');
disp(AnimalTaskInteraction)
fprintf('L within-session paired Foraging-to-Memory comparison: N=%d paired sessions; Memory median=%.4g, Foraging median=%.4g events/s; p(Memory>Foraging)=%.3g, p(Memory<Foraging)=%.3g, two-sided p=%.3g.\n', ...
    height(PairedL),median(PairedL.MemoryRate_events_s,'omitnan'),median(PairedL.ForagingRate_events_s,'omitnan'),pLgreater,pLlower,pLtwo);
fprintf('The Poisson offset accounts for unequal epoch duration; no epsilon is used.\n');
fprintf('============================================================\n\n');
printResponseReadyText(EpochTable,GLMEResults,AnimalTaskInteraction,PairedL,pLgreater,pLlower,pLtwo);

stamp=datestr(now,'yyyymmdd_HHMMSS');
writetable(EpochTable,fullfile(outDir,['ReviewerTask_EpochRates_' stamp '.csv']));
writetable(GLMEResults,fullfile(outDir,['ReviewerTask_AnimalSpecific_GLMEs_' stamp '.csv']));
writetable(AnimalTaskInteraction,fullfile(outDir,['ReviewerTask_AnimalByTask_InteractionGLME_' stamp '.csv']));
writetable(PairedL,fullfile(outDir,['ReviewerTask_L_WithinSessionPairs_' stamp '.csv']));
fprintf('Saved compact result tables to:\n  %s\n',outDir);

function U=buildTaskUnits(sf,sp,tf,tp,notes)
% Matches the study epoch rules: rows 11-16 Memory; rows 25-49 split
% when a valid transition exists, otherwise Memory; all remaining rows Foraging.
U=struct([]);
for s=1:numel(sf)
    subject=inferSubject(sf{s},tf{s}); session=erase(sf{s},'_SWR_results_classical_with_features.mat');
    if s>=11 && s<=16
        U=appendU(U,s,subject,session,'Memory',NaN,NaN,false,sf{s},sp,tf{s},tp{s});
    elseif s>=25 && s<=49
        [ok,split]=findSplit(notes,s);
        if ok
            U=appendU(U,s,subject,session,'Foraging',NaN,split,true,sf{s},sp,tf{s},tp{s});
            U=appendU(U,s,subject,session,'Memory',split,NaN,true,sf{s},sp,tf{s},tp{s});
        else
            U=appendU(U,s,subject,session,'Memory',NaN,NaN,false,sf{s},sp,tf{s},tp{s});
        end
    else
        U=appendU(U,s,subject,session,'Foraging',NaN,NaN,false,sf{s},sp,tf{s},tp{s});
    end
end
end
function U=appendU(U,row,subj,sess,task,a,b,split,sf,sp,tf,tp)
x=struct('OriginalRow',row,'Subject',string(subj),'Session',string(sess),'Task',string(task),'Start_s',a,'End_s',b,'IsSplit',split,'SWRPath',fullfile(sp,sf),'TrackingPath',fullfile(tp,tf));
if isempty(U); U=x; else; U(end+1)=x; end
end
function [ok,split]=findSplit(T,row)
ok=false; split=NaN; if row>height(T); return; end; names=string(T.Properties.VariableNames);
for token=["split","transition","switch","taskchange"]
    j=find(contains(lower(regexprep(names,'[^a-zA-Z0-9]','')),token),1,'first');
    if ~isempty(j); split=parseTime(T{row,j}); if isfinite(split); ok=true; return; end; end
end
fEnd=findNamedTime(T,row,'forag',["end","stop","offset","finish"]); mStart=findNamedTime(T,row,'mem',["start","begin","onset"]);
if isfinite(fEnd); split=fEnd; ok=true; elseif isfinite(mStart); split=mStart; ok=true; end
end
function x=findNamedTime(T,row,first,second)
x=NaN; names=string(T.Properties.VariableNames); clean=lower(regexprep(names,'[^a-zA-Z0-9]',''));
for j=1:numel(clean)
    if contains(clean(j),first) && any(contains(clean(j),second)); x=parseTime(T{row,j}); if isfinite(x); return; end; end
end
end
function x=parseTime(v)
x=NaN; if iscell(v); v=v{1}; end; if isnumeric(v) && ~isempty(v); x=double(v(1)); if x>0&&x<1; x=x*86400; end; if x>1e5;x=x/1000;end; return; end
s=string(v); z=regexp(s,'[-+]?\d*\.?\d+','match','once'); if ~isempty(z); x=str2double(z); if x>1e5;x=x/1000;end; end
end
function subj=inferSubject(a,b)
s=lower(string(a)+" "+string(b)); if contains(s,'pb')||contains(s,'pablo'); subj='PB'; elseif contains(s,'celestine')||contains(s,'_c_')||startsWith(s,'c'); subj='C'; elseif contains(s,'leopold')||contains(s,'_l_')||startsWith(s,'l'); subj='L'; else; subj='Unknown'; end
end
function T=extractTracking(S)
T=[]; if isfield(S,'TrackingData'); T=S.TrackingData; return; end; f=fieldnames(S); for k=1:numel(f); if isstruct(S.(f{k}))&&isfield(S.(f{k}),'neural_time');T=S.(f{k});return;end;end
end
function [B,E]=makeUnitBins(R,T,U,binS,merge,gap)
tFull=double(T.neural_time(:)); assert(numel(tFull)>3,'Too few tracking samples.');
fs=double(R(1).Samplingrate); [body,~,~,~]=TracVelocity(T,median(diff(tFull)),1); head=HeadSpeed(T,1/fs,[]); body=double(body(:)); head=abs(double(head(:)));
n0=min([numel(tFull),numel(body),numel(head)]); tFull=tFull(1:n0); body=body(1:n0); head=head(1:n0);
a=ifnan(U.Start_s,tFull(1)); z=ifnan(U.End_s,tFull(end)); keep=tFull>=a&tFull<=z; t=tFull(keep); body=body(keep); head=head(keep);
dt=[diff(t);median(diff(t))]; dt(~isfinite(dt)|dt<=0)=median(dt(dt>0));
edges=a:binS:z; if edges(end)<z;edges(end+1)=z;end; [~,~,ib]=histcounts(t,edges); good=ib>0 & isfinite(body)&isfinite(head)&isfinite(dt); occ=accumarray(ib(good),dt(good),[numel(edges)-1 1],@sum,0); bm=accumarray(ib(good),body(good),[numel(edges)-1 1],@mean,NaN); hm=accumarray(ib(good),head(good),[numel(edges)-1 1],@mean,NaN);
ev=eventCenters(R,a,z); if merge;ev=mergeEvents(ev,gap);end; cnt=histcounts(ev,edges)'; binTemplate=emptyBinTable(); B=table(repmat(U.Subject,numel(cnt),1),repmat(U.Session,numel(cnt),1),repmat(U.Task,numel(cnt),1),cnt,occ,bm,hm,'VariableNames',binTemplate.Properties.VariableNames);
epochTemplate=emptyEpochTable(); E=table(U.OriginalRow,U.Subject,U.Session,U.Task,sum(cnt),sum(occ),U.IsSplit,sum(occ)>0,'VariableNames',epochTemplate.Properties.VariableNames);
end
function e=eventCenters(R,a,z)
e=[]; for c=1:numel(R); if ~isfield(R(c),'Indices')||isempty(R(c).Indices)||~isfield(R(c),'time');continue;end; ix=nx2(R(c).Indices); tt=double(R(c).time(:))/1000; ix(:,1)=max(ix(:,1),1);ix(:,2)=min(ix(:,2),numel(tt));ix=ix(ix(:,2)>=ix(:,1),:); q=mean([tt(ix(:,1)) tt(ix(:,2))],2);e=[e;q(q>=a&q<=z)];end; e=sort(e);
end
function e=mergeEvents(e,g);if isempty(e);return;end; e=e([true;diff(e)>g]);end
function x=nx2(x);x=round(double(x));if isempty(x);x=zeros(0,2);elseif size(x,2)==2;elseif size(x,1)==2;x=x.';else;error('Indices must be Nx2 or 2xN');end;end
function x=ifnan(x,d);if ~isfinite(x);x=d;end;end
function z=zscoreSafe(x);s=std(x,'omitnan');if s==0||~isfinite(s);z=zeros(size(x));else;z=(x-mean(x,'omitnan'))./s;end;end
function T=emptyBinTable();T=table(strings(0,1),strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),'VariableNames',{'Subject','Session','Task','SWRcount','Occupancy_s','BodySpeed_cm_s','HeadSpeed_deg_s'});end
function T=emptyEpochTable();T=table(zeros(0,1),strings(0,1),strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),false(0,1),false(0,1),'VariableNames',{'OriginalRow','Subject','Session','Task','SWRcount','Occupancy_s','IsSplit','Valid'});end
function T=emptyGLMEResultTable();T=table(strings(0,1),strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),'VariableNames',{'Animal','Model','Term','Beta_logIRR','IRR','PValue','N'});end
function T=summarizeGLME(mdl,animal,modelName);C=mdl.Coefficients; template=emptyGLMEResultTable(); T=table(repmat(string(animal),height(C),1),repmat(string(modelName),height(C),1),string(C.Name),C.Estimate,exp(C.Estimate),C.pValue,repmat(mdl.NumObservations,height(C),1),'VariableNames',template.Properties.VariableNames);end
function T=emptyPairedTable();T=table(strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),'VariableNames',{'Session','ForagingRate_events_s','MemoryRate_events_s','ForagingCount','ForagingOccupancy_s','MemoryCount','MemoryOccupancy_s'});end
function printResponseReadyText(Epochs,Results,Interaction,Pairs,pGreater,pLower,pTwo)
% Prints a conservative, data-driven paragraph for the reviewer rebuttal.
c = Results(Results.Animal=="C" & Results.Term=="Task_Memory",:);
l = Results(Results.Animal=="L" & Results.Term=="Task_Memory",:);
fprintf('\n============================================================\n');
fprintf('RESPONSE-READY TEXT FOR REVIEWER COMMENT 3\n');
fprintf('============================================================\n');
fprintf('We thank the reviewer for raising this important concern. We agree that pooling all Foraging and Memory recordings can introduce confounds related to subject identity, hippocampal subfield, recording period, session duration, task order, and training history. We therefore excluded PB from direct task comparisons because PB contributed only Foraging data, and restricted task analyses to C and L.\n\n');
fprintf('We analyzed C and L separately because subject identity and subfield are not independently crossed in this dataset (C: CA1; L: CA3). SWR event counts were modeled with a Poisson mixed-effects model, SWRcount ~ Task + BodySpeedZ + HeadSpeedZ + (1|Session), with log epoch/bin occupancy as an offset; thus, unequal exposure duration is directly accounted for without a pseudocount or epsilon.\n');
if ~isempty(c); fprintf('For C, the adjusted Memory-versus-Foraging incidence-rate ratio was %.3f (p = %.3g).\n',c.IRR,c.PValue); end
if ~isempty(l); fprintf('For L, the adjusted Memory-versus-Foraging incidence-rate ratio was %.3f (p = %.3g).\n',l.IRR,l.PValue); end
fprintf('The separate subject-specific estimates should therefore not be interpreted as evidence for a common task effect across animals.\n\n');
if ~isempty(Pairs)
    fm=median(Pairs.ForagingRate_events_s,'omitnan'); mm=median(Pairs.MemoryRate_events_s,'omitnan');
    if mm>fm; direction='higher'; pDirection=pGreater; else; direction='lower'; pDirection=pLower; end
    fprintf('For L sessions containing both epochs, the paired within-session analysis included %d recordings. The median SWR rate was %s during Memory (Memory: %.4g; Foraging: %.4g events/s; two-sided Wilcoxon signed-rank p = %.3g; directional p = %.3g). This within-session result controls animal identity, subfield, recording year, electrode configuration, and session-specific recording quality, but does not eliminate the potential influence of fixed task order or training history.\n\n',height(Pairs),direction,mm,fm,pTwo,pDirection);
end
fprintf('Accordingly, we have moderated the study interpretation. Rather than attributing a pooled Foraging-versus-Memory difference exclusively to mnemonic demand, we describe the association as heterogeneous across subjects and acknowledge that counterbalanced within-subject experiments will be required to dissociate mnemonic demand from task order, training history, and other design factors.\n');
if ~isempty(Interaction)
    term=Interaction(contains(Interaction.Term,'Subject') & contains(Interaction.Term,'Task'),:);
    if ~isempty(term); fprintf('The formal Subject-by-Task interaction estimate is available in the exported interaction table (IRR = %.3f, p = %.3g).\n',term.IRR(1),term.PValue(1)); end
end
fprintf('============================================================\n\n');
end
