%% ===== Extract top-8 correlated channels to ch9 + segment them =====
clear; clc;

in_path = swr_path('sessions','Seq_C_20190521_SWR_results_with_features.mat');
load(in_path);  % expects SWR_results (1x24 struct)

% ---- Settings ----
refCh   = 9;
chList  = 1:24;

segStart = 1087928;
segEnd   = 2371260;
segLen   = segEnd - segStart + 1;   % should be 1283333

assert(exist('SWR_results','var')==1, 'SWR_results not found in loaded file.');
assert(numel(SWR_results) >= max(chList), 'SWR_results has fewer than 24 entries.');

% ---- Pull reference voltage ----
vref = SWR_results(refCh).voltage(:);
assert(numel(vref) >= segEnd, 'Reference channel voltage shorter than segEnd.');
assert(segLen == 1283333, 'Segment length mismatch (expected 1283333).');

% ---- Compute correlations to reference (robust to NaNs) ----
r = nan(numel(chList), 1);

for ii = 1:numel(chList)
    ch = chList(ii);
    v  = SWR_results(ch).voltage(:);

    assert(numel(v) >= segEnd, sprintf('Channel %d voltage shorter than segEnd.', ch));

    % Use overlap only if lengths differ (shouldn't, but safe)
    n = min(numel(v), numel(vref));
    a = v(1:n);
    b = vref(1:n);

    % Remove NaNs pairwise
    good = isfinite(a) & isfinite(b);
    if nnz(good) >= 3
        rr = corr(a(good), b(good));  % Pearson
        r(ii) = rr;
    else
        r(ii) = NaN;
    end
end

% ---- Rank channels by correlation (exclude ref from the "other 7") ----
[~, sortIdx] = sort(r, 'descend', 'MissingPlacement','last');
rankedCh = chList(sortIdx);

otherCh = rankedCh(rankedCh ~= refCh);
topOther7 = otherCh(1:7);          % 7 channels besides ref
top8ch = [topOther7(:); refCh];    % 8 total including ref

% ---- Build the 8xsegLen matrix, placing refCh as row 4 ----
finalChOrder = zeros(8,1);

% Put 3 of the others first, then ref, then remaining 4
finalChOrder(1:3) = topOther7(1:3);
finalChOrder(4)   = refCh;
finalChOrder(5:8) = topOther7(4:7);

X = zeros(8, segLen, 'like', SWR_results(refCh).voltage);

for k = 1:8
    ch = finalChOrder(k);
    v  = SWR_results(ch).voltage(:);
    X(k,:) = v(segStart:segEnd).';
end

% ---- Save outputs ----
out_path = swr_path('sessions','Seq_C_20190521_top8corr_toCh9_segment_1087928_2371260.mat');

corrTable = table(chList(:), r, 'VariableNames', {'Channel','CorrToCh9'});
selectedCorr = corrTable(ismember(corrTable.Channel, finalChOrder), :);

save(out_path, 'X', 'finalChOrder', 'refCh', 'segStart', 'segEnd', 'segLen', ...
              'corrTable', 'selectedCorr', '-v7.3');

fprintf('Saved: %s\n', out_path);
fprintf('Final channel order (row 4 is ch%d):\n', refCh);
disp(finalChOrder.');
fprintf('Matrix size: %d x %d\n', size(X,1), size(X,2));
