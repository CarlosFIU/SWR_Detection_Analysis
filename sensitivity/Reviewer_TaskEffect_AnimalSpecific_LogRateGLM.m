%% Task-effect reviewer analysis using the study-style log-rate GLM
% Run Reviewer_TaskEffect_AnimalSpecific_PoissonGLME.m once first.  This
% script reuses its BinTable and EpochTable in the workspace: no reload occurs.
% It uses the same form as the study complementary GLM:
%   LogRate ~ predictors, where LogRate = log(SWRcount/Occupancy_s + epsilon)

assert(exist('BinTable','var')==1 && exist('EpochTable','var')==1, ...
    'Run Reviewer_TaskEffect_AnimalSpecific_PoissonGLME.m once first.');
outDir=fullfile(fileparts(mfilename('fullpath')),'All_reviewer_response_output'); if ~exist(outDir,'dir');mkdir(outDir);end

% One behavior-adjusted rate observation per epoch-aware session/task unit.
[G,subject,session,task]=findgroups(BinTable.Subject,BinTable.Session,BinTable.Task);
count=splitapply(@sum,BinTable.SWRcount,G);
occ=splitapply(@sum,BinTable.Occupancy_s,G);
body=splitapply(@weightedMean,BinTable.BodySpeed_cm_s,BinTable.Occupancy_s,G);
head=splitapply(@weightedMean,BinTable.HeadSpeed_deg_s,BinTable.Occupancy_s,G);
T=table(string(subject),string(session),string(task),count,occ,body,head, ...
    'VariableNames',{'Subject','Session','Task','SWRcount','Occupancy_s','BodySpeed_cm_s','HeadSpeed_deg_s'});
T=T(ismember(T.Subject,["C","L"]) & T.Occupancy_s>0 & isfinite(T.BodySpeed_cm_s) & isfinite(T.HeadSpeed_deg_s),:);
T.Rate_events_s=T.SWRcount./T.Occupancy_s;
minNonzeroRate=min(T.Rate_events_s(T.Rate_events_s>0));
epsilon=minNonzeroRate/2;
T.LogRate=log(T.Rate_events_s+epsilon);
T.BodySpeedZ=zscoreSafeLocal(T.BodySpeed_cm_s); T.HeadSpeedZ=zscoreSafeLocal(T.HeadSpeed_deg_s);

Results=table(strings(0,1),strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'Animal','Formula','Term','Beta_logRate','FoldChange','PValue'});
for animal=["C","L"]
    D=T(T.Subject==animal,:); D.Task=categorical(D.Task,{'Foraging','Memory'}); D.Session=categorical(D.Session);
    % Include Session only when it contains both tasks; for C, task and
    % session are completely confounded, so a Session factor would absorb Task.
    hasWithinSessionTask=any(arrayfun(@(s)numel(unique(D.Task(D.Session==s)))>1,categories(D.Session)));
    if hasWithinSessionTask
        formula='LogRate ~ Session + Task + BodySpeedZ + HeadSpeedZ';
    else
        formula='LogRate ~ Task + BodySpeedZ + HeadSpeedZ';
    end
    mdl=fitglm(D,formula,'Distribution','normal','Link','identity'); C=mdl.Coefficients;
    Results=[Results;table(repmat(animal,height(C),1),repmat(string(formula),height(C),1),string(C.Properties.RowNames),C.Estimate,exp(C.Estimate),C.pValue, ...
        'VariableNames',Results.Properties.VariableNames)]; %#ok<AGROW>
end

% Formal animal-by-task interaction, analogous to the interaction in Eq. 4.
D=T; D.Subject=categorical(D.Subject,{'C','L'}); D.Task=categorical(D.Task,{'Foraging','Memory'});
mdlInteraction=fitglm(D,'LogRate ~ Subject*Task + BodySpeedZ + HeadSpeedZ','Distribution','normal','Link','identity');
CI=mdlInteraction.Coefficients;

% Within-session L comparison remains the strongest task-order-aware control.
L=T(T.Subject=="L",:); pairs=table(strings(0,1),zeros(0,1),zeros(0,1),'VariableNames',{'Session','ForagingRate','MemoryRate'}); ss=intersect(unique(L.Session(L.Task=="Foraging")),unique(L.Session(L.Task=="Memory")));
for k=1:numel(ss); f=L(L.Session==ss(k)&L.Task=="Foraging",:); m=L(L.Session==ss(k)&L.Task=="Memory",:); if height(f)==1&&height(m)==1; pairs=[pairs;table(ss(k),f.Rate_events_s,m.Rate_events_s,'VariableNames',{'Session','ForagingRate','MemoryRate'})]; end; end %#ok<AGROW>
if height(pairs)>=2; pTwo=signrank(pairs.MemoryRate,pairs.ForagingRate,'Tail','both'); else;pTwo=NaN;end

fprintf('\n============================================================\n');
fprintf('PASTEABLE study-STYLE LOG-RATE GLM RESULTS\n');
fprintf('epsilon = %.12g events/s (half the minimum non-zero epoch rate, %.12g).\n',epsilon,minNonzeroRate);
disp(Results)
disp(CI)
fprintf('L within-session comparison: N=%d; Memory median %.4g vs Foraging %.4g events/s; two-sided sign-rank p=%.3g.\n',height(pairs),median(pairs.MemoryRate,'omitnan'),median(pairs.ForagingRate,'omitnan'),pTwo);
fprintf('Note: C has no sessions containing both tasks, so Session cannot be included with Task in its separate model.\n');
fprintf('============================================================\n\n');
stamp=datestr(now,'yyyymmdd_HHMMSS'); writetable(T,fullfile(outDir,['ReviewerTask_LogRate_epochTable_' stamp '.csv'])); writetable(Results,fullfile(outDir,['ReviewerTask_LogRate_animalModels_' stamp '.csv'])); writetable(pairs,fullfile(outDir,['ReviewerTask_LogRate_Lpairs_' stamp '.csv']));

function y=weightedMean(x,w); good=isfinite(x)&isfinite(w)&w>0; y=sum(x(good).*w(good))/sum(w(good)); end
function z=zscoreSafeLocal(x); s=std(x,'omitnan'); z=(x-mean(x,'omitnan'))./s; end
