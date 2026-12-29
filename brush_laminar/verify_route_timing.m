function verify_route_timing(folder)
% Verify native MATLAB loading and all event timing relationships.
base = fileparts(mfilename('fullpath'));
if nargin == 0, folder = fullfile(base, 'processed'); end
files = dir(fullfile(folder, '*_SWR_results_processed.mat'));
assert(numel(files) == 6);
expected = [14 28 676 507 290 237];
byProbe = zeros(1,6);
inAverage = 0;
crossContact = 0;
for i = 1:numel(files)
    data = load(fullfile(files(i).folder, files(i).name), 'SWR_results');
    assert(isrow(data.SWR_results));
    for r = data.SWR_results
        assert(isrow(r.time) && r.Samplingrate == 1000);
        for pair = {'Indices','SWR_Times'; ...
                    'SWR_Ripple_Indices','SWR_Ripple_Times'; ...
                    'SWR_SW_Indices','SWR_SW_Times'}'
            indices = r.(pair{1});
            assert(size(indices,2) == 2);
            assert(isequal(reshape(r.time(indices), size(indices)), r.(pair{2})));
        end
        assert(isequal(r.RipplePeakTime(:), reshape(r.time(r.Ripplecenters), [], 1)));
        assert(isequal(r.SWPeakTime(:), reshape(r.time(r.SWcenters), [], 1)));
        assert(all(r.Ripplecenters(:) >= r.SWR_Ripple_Indices(:,1)));
        assert(all(r.Ripplecenters(:) <= r.SWR_Ripple_Indices(:,2)));
        assert(all(r.SWcenters(:) >= r.SWR_SW_Indices(:,1)));
        assert(all(r.SWcenters(:) <= r.SWR_SW_Indices(:,2)));
        assert(isequal(r.Indices, ...
            [min(r.SWR_Ripple_Indices(:,1),r.SWR_SW_Indices(:,1)), ...
             max(r.SWR_Ripple_Indices(:,2),r.SWR_SW_Indices(:,2))]));
        assert(all(ismember(r.SWR_Ripple_Indices, r.RippleIndices, 'rows')));
        for j = 1:numel(r.SWR_SW_ChannelNum)
            sw = data.SWR_results([data.SWR_results.ChannelNum] == r.SWR_SW_ChannelNum(j));
            assert(isscalar(sw) && ismember(r.SWR_SW_Indices(j,:), sw.SWIndices, 'rows'));
        end
        byProbe(i) = byProbe(i) + size(r.Indices, 1);
        inAverage = inAverage + sum(r.IncludedInAnimalAverage);
        crossContact = crossContact + nnz(r.SWR_SW_ChannelNum ~= r.ChannelNum);
    end
    fprintf('%s %d events\n', files(i).name, byProbe(i));
end
assert(isequal(byProbe, expected) && inAverage == 1618 && crossContact == 1634);
fprintf('Verified all %d events.\n', sum(byProbe));

end
