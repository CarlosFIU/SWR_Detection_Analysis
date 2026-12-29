%% Reviewer 2 only: 50-350 Hz raw-LFP spectrum during body immobility
% Loads five reproducibly selected catalogue sessions for a response-letter
% visualization. No files are saved and no 49-session workspace is required.
% This is an illustrative spectrum; use all sessions for population inference.

codeRoot=swr_path();
addpath(fullfile(codeRoot,'3Dmarms-main','Low_level_functions'));
assert(exist('movrestepoch','file')==2,'movrestepoch is unavailable.');

%% LOAD ONCE: five sessions for the response-letter visualization
% After this completes, `analysisSessions` remains in the workspace.  If the
% spectrum section errors, run only the next %% section; do not reload.
catalogPath=swr_path('catalogue.mat');
nVisualSessions=5; randomSeed=20260810;
P=swr_catalogue(catalogPath,'swrPath','swrFiles','trackingFiles','trackingPaths');
swrFiles=cellstr(string(P.swrFiles(:))); trackingFiles=cellstr(string(P.trackingFiles(:))); trackingPaths=cellstr(string(P.trackingPaths(:))); swrPath=char(P.swrPath);
assert(numel(swrFiles)==numel(trackingFiles) && numel(swrFiles)==numel(trackingPaths),'Catalogue lists are not aligned.');
rng(randomSeed,'twister'); selected=sort(randperm(numel(swrFiles),min(nVisualSessions,numel(swrFiles))));
analysisSessions=repmat(struct('name','','SWR',[],'Tracking',[]),numel(selected),1);
fprintf('\nLoading %d reproducibly selected sessions for the Reviewer 2 visualization:\n',numel(selected));
for k=1:numel(selected)
    s=selected(k); fprintf('  [Load %d/%d] catalogue row %d: %s\n',k,numel(selected),s,swrFiles{s});
    A=load(fullfile(swrPath,swrFiles{s}),'SWR_results'); B=load(fullfile(trackingPaths{s},trackingFiles{s}));
    assert(isfield(A,'SWR_results'),'Missing SWR_results: %s',swrFiles{s});
    analysisSessions(k).name=swrFiles{s}; analysisSessions(k).SWR=A.SWR_results; analysisSessions(k).Tracking=getTrackingLite(B);
    assert(~isempty(analysisSessions(k).Tracking),'TrackingData not found: %s',trackingFiles{s});
end

%% RUN AFTER LOADING: compute/display spectrum (safe to rerun)
assert(exist('analysisSessions','var')==1 && ~isempty(analysisSessions), ...
    'Run the LOAD ONCE section first.');
freqHz=50:1:350;         % 1-Hz grid: sufficient for broad-band identification and fast
minimumBout_s=2;         % do not concatenate separate immobility bouts
nSessions=numel(analysisSessions);
sessionLogPSD=nan(nSessions,numel(freqHz));

fprintf('\nReviewer 2: raw-voltage 50-350 Hz spectra during body immobility\n');
for s=1:nSessions
    fprintf('  [Spectrum %d/%d] %s\n',s,nSessions,analysisSessions(s).name); drawnow;
    [~,~,~,~,restEpochs]=movrestepoch(analysisSessions(s).Tracking);
    restTimes=epochsToTimesLite(restEpochs,double(analysisSessions(s).Tracking.neural_time(:)));
    runningMean=[]; nChannel=0;
    for c=1:numel(analysisSessions(s).SWR)
        R=analysisSessions(s).SWR(c);
        if ~all(isfield(R,{'voltage','time','Samplingrate'})), continue, end
        fs=double(R.Samplingrate); if fs<=700, continue, end
        n=min(numel(R.voltage),numel(R.time)); x=double(R.voltage(1:n)); x=x(:); t=double(R.time(1:n))/1000; t=t(:);
        rest=inIntervalsLite(t,restTimes); starts=find(diff([false;rest])==1); ends=find(diff([rest;false])==-1);
        channelMean=[]; nBout=0;
        for b=1:numel(starts)
            ix=starts(b):ends(b); if numel(ix)<round(minimumBout_s*fs), continue, end
            y=x(ix); y=y-mean(y,'omitnan'); win=min(round(2*fs),numel(y));
            [P,~]=pwelch(y,hamming(win),floor(win/2),freqHz,fs);
            if isempty(channelMean), channelMean=log10(P(:)'); else, channelMean=channelMean+(log10(P(:)')-channelMean)/(nBout+1); end
            nBout=nBout+1;
        end
        if ~isempty(channelMean)
            if isempty(runningMean), runningMean=channelMean; else, runningMean=runningMean+(channelMean-runningMean)/(nChannel+1); end
            nChannel=nChannel+1;
        end
    end
    if ~isempty(runningMean), sessionLogPSD(s,:)=runningMean; end
end

valid=all(isfinite(sessionLogPSD),2); S=sessionLogPSD(valid,:);
assert(size(S,1)>=2,'Fewer than two sessions had usable immobility bouts.');
% Per-session 1/f removal makes the test unbiased toward broad spectral slope.
resid=nan(size(S)); for s=1:size(S,1), p=polyfit(log10(freqHz),S(s,:),1); resid(s,:)=S(s,:)-polyval(p,log10(freqHz)); end
[~,p]=ttest(resid,0,'Tail','right'); q=bhLite(p); q=q(:)'; sig=q<.05 & mean(resid,1)>0;
meanPSD=mean(S,1); semPSD=std(S,[],1)/sqrt(size(S,1)); meanResid=mean(resid,1); semResid=std(resid,[],1)/sqrt(size(S,1));

%% DISPLAY AFTER SPECTRAL ANALYSIS: safe to rerun without recomputing spectra
assert(exist('S','var')==1 && ~isempty(S), ...
    'Run the preceding spectrum-analysis section once first.');
freqHz=freqHz(:)';
% Retain all frequencies, including 60-Hz harmonics, in the spectrum and
% aperiodic fit. Smoothing below is display-only and does not alter statistics.
lineMask=false(size(freqHz));
fitMask=true(size(freqHz));
residClean=nan(size(S));
for s=1:size(S,1)
    p=polyfit(log10(freqHz(fitMask)),S(s,fitMask),1);
    residClean(s,:)=S(s,:)-polyval(p,log10(freqHz));
end
[~,p]=ttest(residClean(:,fitMask),0,'Tail','right'); q=nan(size(freqHz)); q(fitMask)=bhLite(p)';
meanPSD=mean(S,1); semPSD=std(S,[],1)/sqrt(size(S,1)); meanResid=mean(residClean,1); semResid=std(residClean,[],1)/sqrt(size(S,1));
sig=(q<.05) & (meanResid>0) & fitMask;
% Smooth only the displayed across-session curves (5 Hz moving mean); FDR is
% calculated from the unsmoothed session-level spectra above.
showPSD=movmean(meanPSD,5,'omitnan'); showPSDSEM=movmean(semPSD,5,'omitnan');
showResid=movmean(meanResid,5,'omitnan'); showResidSEM=movmean(semResid,5,'omitnan');
showPSD(lineMask)=NaN; showPSDSEM(lineMask)=NaN; showResid(lineMask)=NaN; showResidSEM(lineMask)=NaN;
figure('Color','w','Position',[80 80 1000 680]); tiledlayout(2,1,'TileSpacing','compact');
nexttile; hold on;
hSEM1=fill([freqHz fliplr(freqHz)],[showPSD-showPSDSEM fliplr(showPSD+showPSDSEM)],[.78 .83 .92],'EdgeColor','none','DisplayName','Session SEM');
hMean1=plot(freqHz,showPSD,'k','LineWidth',1.8,'DisplayName','Mean log_{10} PSD');
xlim([50 350]); ylabel('log_{10} PSD'); title(sprintf('Raw LFP during body immobility (%d sessions)',size(S,1))); grid on;
nexttile; hold on;
hSEM2=fill([freqHz fliplr(freqHz)],[showResid-showResidSEM fliplr(showResid+showResidSEM)],[.9 .82 .82],'EdgeColor','none','DisplayName','Session SEM');
hMean2=plot(freqHz,showResid,'k','LineWidth',1.8,'DisplayName','Mean residual'); hZero=yline(0,'k:','DisplayName','Aperiodic baseline');
bands=contiguousBandsLite(freqHz,sig); hSig=gobjects(1,1); for k=1:size(bands,1),ix=freqHz>=bands(k,1)&freqHz<=bands(k,2); h=plot(freqHz(ix),showResid(ix),'Color',[.75 0 .1],'LineWidth',3); if k==1,hSig=h;h.DisplayName='FDR-positive residual';end,end
xlim([50 350]); xlabel('Frequency (Hz)'); ylabel('Residual log power'); title('Aperiodic trend removed'); grid on;

[~,ix]=max(meanResid); bands=contiguousBandsLite(freqHz,sig);
fprintf('\nREVIEWER 2 RESULTS: %d/%d sessions contributed. Peak residual power %.0f Hz (q=%.3g).\n',sum(valid),nSessions,freqHz(ix),q(ix));
if isempty(bands), fprintf('No positive residual-power band survived FDR.\n'); else, fprintf('FDR-positive residual bands (Hz): '); for k=1:size(bands,1), fprintf('%.0f-%.0f',bands(k,1),bands(k,2)); if k<size(bands,1),fprintf(', ');end,end; fprintf('.\n'); end

function I=epochsToTimesLite(E,t)
I=zeros(0,2); if isempty(E),return,end; E=double(E); if size(E,2)~=2,E=E.';end
if all(E(:)>=1&E(:)<=numel(t)&abs(E(:)-round(E(:)))<1e-8), I=[t(round(E(:,1))) t(round(E(:,2)))]; else, I=E; end
I=I(I(:,2)>I(:,1),:);
end
function T=getTrackingLite(S)
T=[]; if isfield(S,'TrackingData'),T=S.TrackingData;return,end
f=fieldnames(S); for k=1:numel(f), if isstruct(S.(f{k}))&&isfield(S.(f{k}),'neural_time'),T=S.(f{k});return,end,end
end
function m=inIntervalsLite(t,I)
m=false(size(t)); for k=1:size(I,1),m=m|(t>=I(k,1)&t<=I(k,2));end
end
function q=bhLite(p)
[v,ix]=sort(p(:)); n=numel(v); z=min(1,v.*n./(1:n)'); z=flipud(cummin(flipud(z))); q=zeros(size(v)); q(ix)=z;
end
function B=contiguousBandsLite(f,m)
d=diff([false;m(:);false]); a=find(d==1); b=find(d==-1)-1; B=[f(a)' f(b)'];
end
