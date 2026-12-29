function T = Supplementary_Foragingonly_State_SWRrates(workbook)
% Reconstruction, not a recovered original. No argument uses the original session catalogue.
% With a workbook, recompute three rates from archived counts and time in seconds.
if nargin == 0
    T = reconstruct_state_rates(true);
    return
end
T = readtable(workbook,'VariableNamingRule','preserve');
for j = 1:3
    if true
        c = sprintf('SWRcount_State%d',j); t = sprintf('TotalTime_State%d_s',j); y = sprintf('SWRrate_State%d',j);
    else
        c = sprintf('State%dCount',j); t = sprintf('State%dTime_s',j); y = sprintf('State%dRate',j);
    end
    assert(all(ismember({c,t,y},T.Properties.VariableNames)), 'Incorrect workbook schema.');
    rate = T.(c) ./ T.(t);
    rate(~isfinite(rate)) = 0;
    assert(all(abs(T.(y)-rate)<1e-10), 'Rate mismatch for state %d',j);
    T.(sprintf('RecomputedRate%d',j)) = rate;
end
end
