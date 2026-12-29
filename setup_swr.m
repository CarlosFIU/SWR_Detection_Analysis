function setup_swr(dataRoot)
% Use an absolute external data directory, or default to data/ in this checkout.
base = fileparts(mfilename('fullpath'));
if nargin
    [ok, info] = fileattrib(char(dataRoot));
    assert(ok && isscalar(info) && info.directory, 'Select one existing data folder.');
    setenv('SWR_DATA_ROOT', info.Name);
end
addpath(base);
for folder = {'detection','features','analysis','sensitivity','review','validation','comparison_2500Hz'}
    addpath(fullfile(base,folder{1}));
end
for folder = {fullfile('3Dmarms-main','Low_level_functions'),fullfile('3Dmarms-main','Plot_Gym'),'PAC','Gym_Functions'}
    p = swr_path(folder{1});
    if isfolder(p), addpath(p); end
end
fprintf('SWR data folder: %s\n',swr_path());
end
