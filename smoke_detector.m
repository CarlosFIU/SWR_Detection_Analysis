function smoke_detector()
% Exercise the detector without experimental data.
addpath(fullfile(fileparts(mfilename('fullpath')), 'detection'));
state = rng;
cleanup = onCleanup(@() rng(state));
rng(12);
t = 0:0.001:19.999;
v = randn(size(t));
centers = [2 7 12 17];
for c = centers
    v = v + exp(-((t-c)/0.04).^2).*(100*sin(2*pi*150*t)-100*cos(2*pi*7*t));
end
[~,~,events] = zbandpass_withWindowing_SW_Ripple_Both(v,t*1000,1000);
assert(size(events,1)==4 && all(abs(mean(events,2)/1000-centers(:))<0.1));
disp('Four synthetic SWR events detected.');
end
