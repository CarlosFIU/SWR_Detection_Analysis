%% Recreate Figure 4 log-rate GLM directly from the saved rate-vector MAT file
% This script does NOT load raw SWR or tracking sessions.  It uses the stored
% per-session/subregion rate table to reproduce Eq. 4:
%
%       LogRate ~ Session + Mode * RewardType
%
% epsilon is recalculated as one half of the smallest non-zero stored SWR rate.
% The script prints the mode-specific Reward-vs-Other fold changes and one-tailed
% p-values suitable for the study/reviewer response.

%% Settings
codeRoot = swr_path();
matPath = swr_path( ...
    'GLM_RateVector_LogRate_InteractionVerification.mat');
outDir = fullfile(fileparts(mfilename('fullpath')),'All_reviewer_response_output');
writeSmallOutputs = true;  % only small CSV/MAT model outputs; never saves sessions
epsilonOverride = [];      % [] = study definition: min(non-zero Rate)/2
                            % set a positive scalar here to test another epsilon
epsilonSensitivityFractions = [1/2, 1/10, 1/100]; % reviewer sensitivity analysis

assert(exist(matPath,'file')==2, 'Saved rate-vector GLM MAT file was not found:\n%s',matPath);
if ~exist(outDir,'dir'); mkdir(outDir); end

fprintf('\nLoading saved rate-vector GLM structure (no raw-session reload):\n  %s\n',matPath);
D = load(matPath, 'rateTable', 'rateVectors');
assert(isfield(D,'rateTable') && istable(D.rateTable), ...
    'The MAT file must contain a MATLAB table named rateTable.');

% Convert the saved table to a clean, explicit Eq. 4 analysis table.
[glmTable, rateColumn] = prepareEq4Table(D.rateTable);
positiveRates = glmTable.Rate(glmTable.Rate > 0 & isfinite(glmTable.Rate));
assert(~isempty(positiveRates),'No positive finite rates were available to define epsilon.');
minNonzeroRate = min(positiveRates);
if isempty(epsilonOverride)
    epsilon = minNonzeroRate / 2;
else
    validateattributes(epsilonOverride,{'numeric'},{'scalar','real','finite','positive'});
    epsilon = epsilonOverride;
end
glmTable.LogRate = log(glmTable.Rate + epsilon);

fprintf('Stored rate column: %s\n', rateColumn);
fprintf('Included rows: %d | sessions: %d\n',height(glmTable),numel(categories(glmTable.Session)));
fprintf('Smallest non-zero rate: %.12g events/s | epsilon used: %.12g\n',minNonzeroRate,epsilon);

%% Eq. 4: session-adjusted log-rate GLM
eq4Formula = 'LogRate ~ Session + Mode*RewardType';
mdl_log_session = fitglm(glmTable, eq4Formula, 'Distribution','normal', 'Link','identity');
coef_log_session = mdl_log_session.Coefficients;

%% Mode-specific Reward-vs-Other contrasts from the ONE Eq. 4 interaction model
% These are linear contrasts of the fitted interaction model, not separately
% refitted models.  Thus Both is exactly the RewardType coefficient and the
% HeadDirectionOnly/BodyOnly effects include their interaction coefficient.
modeNames = categories(glmTable.Mode);
withinModeLog_session = modeContrastsFromEq4(mdl_log_session,coef_log_session,glmTable,epsilon);

%% Reviewer 6: epsilon sensitivity, using the identical stored bins/model
epsilonSensitivity = table();
for q = 1:numel(epsilonSensitivityFractions)
    fraction = epsilonSensitivityFractions(q);
    epsilonTest = minNonzeroRate * fraction;
    Ttest = glmTable;
    Ttest.LogRate = log(Ttest.Rate + epsilonTest);
    mdlTest = fitglm(Ttest,eq4Formula,'Distribution','normal','Link','identity');
    Ctest = modeContrastsFromEq4(mdlTest,mdlTest.Coefficients,Ttest,epsilonTest);
    Ctest.EpsilonFractionOfMinimumNonzeroRate = repmat(fraction,height(Ctest),1);
    if isempty(epsilonSensitivity)
        epsilonSensitivity = Ctest;
    else
        epsilonSensitivity = [epsilonSensitivity; Ctest]; %#ok<AGROW>
    end
end

%% Pasteable output
fprintf('\n============================================================\n');
fprintf('EQ. 4 LOG-RATE GLM (RECREATED FROM SAVED MAT STRUCTURE)\n');
fprintf('Formula: %s\n',eq4Formula);
fprintf('epsilon = %.12g events/s (half the smallest non-zero stored rate)\n',epsilon);
fprintf('============================================================\n');
disp(coef_log_session)
fprintf('\nMode-specific, session-adjusted Reward-vs-Other contrasts:\n');
for k = 1:height(withinModeLog_session)
    fprintf('%s: fold change = %.3f; one-tailed p = %.3g (N = %d)\n', ...
        withinModeLog_session.Mode(k), ...
        withinModeLog_session.FoldChange_RewardOverOther(k), ...
        withinModeLog_session.PValue_OneTailed_RewardIncrease(k), ...
        withinModeLog_session.N(k));
end
fprintf('============================================================\n\n');

fprintf('REVIEWER 6: epsilon sensitivity (same bins and Eq. 4 model)\n');
for q = 1:numel(epsilonSensitivityFractions)
    z = epsilonSensitivity(epsilonSensitivity.EpsilonFractionOfMinimumNonzeroRate == epsilonSensitivityFractions(q),:);
    fprintf('epsilon = min(non-zero rate)/%g (%.12g events/s):\n',1/epsilonSensitivityFractions(q),z.Epsilon(1));
    for k = 1:height(z)
        fprintf('  %s: fold change = %.3f; one-tailed p = %.3g\n',z.Mode(k),z.FoldChange_RewardOverOther(k),z.PValue_OneTailed_RewardIncrease(k));
    end
end
fprintf('============================================================\n\n');

%% Small reproducible outputs only
if writeSmallOutputs
    stamp = datestr(now,'yyyymmdd_HHMMSS');
    writetable(glmTable,fullfile(outDir,['Figure4_Eq4_rateTable_recomputed_' stamp '.csv']));
    writetable(coef_log_session,fullfile(outDir,['Figure4_Eq4_coefficients_' stamp '.csv']), ...
        'WriteRowNames',true);
    writetable(withinModeLog_session,fullfile(outDir,['Figure4_Eq4_withinMode_reward_contrasts_' stamp '.csv']));
    writetable(epsilonSensitivity,fullfile(outDir,['Figure4_Eq4_epsilon_sensitivity_' stamp '.csv']));
    save(fullfile(outDir,['Figure4_Eq4_LogRateGLM_' stamp '.mat']), ...
        'epsilon','rateColumn','eq4Formula','mdl_log_session','coef_log_session', ...
        'withinModeLog_session','epsilonSensitivity','epsilonSensitivityFractions', ...
        'minNonzeroRate','-v7.3');
    fprintf('Saved compact model outputs to:\n  %s\n',outDir);
end

function [T, rateColumn] = prepareEq4Table(sourceTable)
% Accept common historical variable names, then expose one fixed Eq. 4 schema.
v = string(sourceTable.Properties.VariableNames);
sessionCol = requireColumn(v,{'Session','SessionID','AnalysisUnit','OriginalSessionRow'},'Session');
modeCol = requireColumn(v,{'Mode','Condition','ConditionMode'},'Mode');
rewardCol = requireColumn(v,{'RewardType','Reward','RewardStatus','SiteType'},'RewardType');
rateColumn = findColumn(v,{'Rate','SWRRate','SWRRate_events_s','Rate_events_s','SWR_rate'});

if isempty(rateColumn)
    countCol = findColumn(v,{'SWRCount','RippleCount','Count','SWRcounts'});
    occupancyCol = findColumn(v,{'Occupancy_s','Duration_s','Duration','Occupancy','Time_s'});
    assert(~isempty(countCol) && ~isempty(occupancyCol), ...
        ['Could not find a raw rate column or a count-plus-occupancy pair. Available columns: %s'], ...
        strjoin(cellstr(v),', '));
    rate = double(sourceTable.(countCol)) ./ double(sourceTable.(occupancyCol));
    rateColumn = sprintf('%s/%s',countCol,occupancyCol);
else
    rate = double(sourceTable.(rateColumn));
end

keep = isfinite(rate) & rate >= 0 & ~ismissing(string(sourceTable.(sessionCol))) & ...
       ~ismissing(string(sourceTable.(modeCol))) & ~ismissing(string(sourceTable.(rewardCol)));
T = table(categorical(string(sourceTable.(sessionCol))), ...
          categorical(normalizeMode(string(sourceTable.(modeCol))), ...
              {'Both','HeadDirectionOnly','BodyOnly'}), ...
          categorical(normalizeReward(string(sourceTable.(rewardCol))),{'Other','Reward'}), ...
          rate, 'VariableNames',{'Session','Mode','RewardType','Rate'});
T = T(keep,:);
T.Mode = removecats(T.Mode); T.RewardType = removecats(T.RewardType); T.Session = removecats(T.Session);
assert(all(ismember(categories(T.Mode),{'Both','HeadDirectionOnly','BodyOnly'})), ...
    'Unsupported mode labels remain after normalization: %s',strjoin(categories(T.Mode),', '));
assert(all(ismember(categories(T.RewardType),{'Other','Reward'})), ...
    'Unsupported reward labels remain after normalization: %s',strjoin(categories(T.RewardType),', '));
end

function c = requireColumn(names,candidates,label)
c = findColumn(names,candidates);
assert(~isempty(c),'rateTable is missing %s. Available columns: %s',label,strjoin(cellstr(names),', '));
end

function c = findColumn(names,candidates)
c = '';
for k=1:numel(candidates)
    hit = find(strcmpi(names,candidates{k}),1,'first');
    if ~isempty(hit); c = char(names(hit)); return; end
end
end

function out = normalizeMode(x)
x = lower(strtrim(x)); out = strings(size(x));
out(contains(x,'both')) = 'Both';
out(contains(x,'view') | contains(x,'head')) = 'HeadDirectionOnly';
out(contains(x,'body')) = 'BodyOnly';
end

function out = normalizeReward(x)
x = lower(strtrim(x)); out = strings(size(x));
out(contains(x,'reward')) = 'Reward';
out(contains(x,'other') | contains(x,'nonreward') | contains(x,'non-reward')) = 'Other';
end

function contrasts = modeContrastsFromEq4(mdl,coefTable,T,epsilon)
modeNames = categories(T.Mode);
contrasts = table(strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'Mode','N','RewardCoefficient_log','FoldChange_RewardOverOther', ...
    'PValue_TwoTailed','PValue_OneTailed_RewardIncrease','Epsilon'});
coefNames = string(coefTable.Properties.RowNames);
rewardRow = find(coefNames == 'RewardType_Reward',1,'first');
assert(~isempty(rewardRow),'Expected RewardType_Reward coefficient was not found.');
for k = 1:numel(modeNames)
    thisMode = string(modeNames{k}); nRows = sum(T.Mode == thisMode);
    contrast = zeros(height(coefTable),1); contrast(rewardRow) = 1;
    if thisMode ~= "Both"
        interactionName = "Mode_" + thisMode + ":RewardType_Reward";
        interactionRow = find(coefNames == interactionName,1,'first');
        assert(~isempty(interactionRow),'Expected interaction coefficient was not found: %s',interactionName);
        contrast(interactionRow) = 1;
    end
    beta = contrast' * coefTable.Estimate;
    se = sqrt(contrast' * mdl.CoefficientCovariance * contrast);
    tStat = beta / se; pTwo = 2 * tcdf(-abs(tStat),mdl.DFE);
    if beta >= 0; pOne = pTwo/2; else; pOne = 1-pTwo/2; end
    contrasts = [contrasts; table(thisMode,nRows,beta,exp(beta),pTwo,pOne,epsilon, ...
        'VariableNames',contrasts.Properties.VariableNames)]; %#ok<AGROW>
end
end
