function setup_swr(dataRoot)
% Use an absolute external data directory, or default to data/ in this checkout.
base = fileparts(mfilename('fullpath'));
if nargin
    [ok, info] = fileattrib(char(dataRoot));
    assert(ok && isscalar(info) && info.directory, 'Select one existing data folder.');
    setenv('SWR_DATA_ROOT', info.Name);
end
addpath(base);
for folder = {'detection','review','tracking'}
    addpath(fullfile(base,folder{1}));
end
fprintf('SWR data folder: %s\n',swr_path());
end
