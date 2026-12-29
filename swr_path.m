function p = swr_path(varargin)
% Resolve paths independently of the working directory and clearvars.
root = getenv('SWR_DATA_ROOT');
if isempty(root)
    root = fullfile(fileparts(mfilename('fullpath')), 'data');
end
p = fullfile(root, varargin{:});
end
