function C = swr_catalogue(file, varargin)
% Resolve relative folders in an existing session catalogue. Preserve row order.
if nargin==0, file=swr_path('catalogue.mat'); end
C = load(file,varargin{:});
if isfield(C,'swrPath'), C.swrPath = resolveDir(C.swrPath); end
if isfield(C,'swrFiles'), C.swrFiles = cellstr(string(C.swrFiles)); end
if isfield(C,'trackingPaths')
    C.trackingPaths = cellfun(@resolveDir,cellstr(string(C.trackingPaths)),'UniformOutput',false);
end
if isfield(C,'trackingFiles'), C.trackingFiles = cellstr(string(C.trackingFiles)); end
if all(isfield(C,{'swrFiles','trackingPaths','trackingFiles'}))
    assert(numel(C.swrFiles)==numel(C.trackingFiles) && numel(C.swrFiles)==numel(C.trackingPaths), ...
        'Catalogue must contain one matching tracking file and folder per session.');
end
end
function p=resolveDir(p)
p=char(p);
assert(~isempty(p),'Missing folder in catalogue.');
if ~isempty(regexp(p,'^([A-Za-z]:[\\/]|[\\/])','once'))
    assert(isfolder(p),'Unavailable folder %s. Use a relative path in catalogue.mat.',p);
else
    p=swr_path(strrep(strrep(p,'\',filesep),'/',filesep));
end
end
