%% ============================================================
% AUTO-FIND WINDOWS:
% MANY SWRs WITH LOW HEAD ANGULAR SPEED
% MANY SWRs WITH HIGH HEAD ANGULAR SPEED
%
% Same as before, but head angular speed is plotted and scored as Z-SCORE.
%
% This script:
% 1) Loads SWR_results and TrackingData
% 2) Computes head angular speed
% 3) Smooths head angular speed
% 4) Converts head angular speed to z-score
% 5) Pools SWR centers across channels
% 6) Searches sliding windows for:
%       A) high SWR count + low z-scored head speed
%       B) high SWR count + high z-scored head speed
% 7) Plots both windows with:
%       - Z-scored head angular speed
%       - SWR raster ticks
%       - Smoothed SWR rate
%
% Required helper functions:
%   HeadSpeed
%% ============================================================

clearvars -except SWR_results TrackingData

%% ================== USER SETTINGS ==================

% -------- Load files --------
swrFile = swr_path('sessions','L_seq2_250611_SWR_results_classical_with_features.mat');
trkFile = swr_path('sessions','TrackingData.mat');

% -------- Search settings --------
searchWindowSec = 10;     % window duration to search for SWR-rich periods
searchStepSec   = 1;      % sliding step size
minSWRsInWindow = 3;      % minimum SWRs required in candidate window

% -------- Head-speed threshold --------
% Original threshold in deg/s.
% This will be converted to z-score after smoothing.
headThreshDegPerSec = 200;

% -------- Behavior smoothing --------
% Shorter smoother because head movements are rapid.
% Try 0.10, 0.15, 0.20, or 0.25 sec.
smoothHeadSec = 0.2;

% -------- SWR-rate settings --------
binSec = .5;                 % smaller bins for rapid behavioral changes
smoothRateMovAvgSec = 1;    % short smoothing for dashed SWR-rate line

% -------- Interpolation --------
doInterpTrack = true;
interpDtSec   = [];         % [] = use median tracking dt
interpMethod  = 'pchip';

% -------- Plot settings --------
headZLim = [-2.5 5];         % z-score axis limits; adjust if needed
rateYLim = [0 2.0];          % events/s; adjust if needed

tickSize = 260;
tickLW   = 2.4;

headColor = [0.10 0.35 0.85];   % blue
rateColor = [0 0 0];            % black dashed line
swrTickColor = [0 0 0];         % black SWR ticks
threshColor = [0.75 0.75 0.75];

lowWindowColor  = [1 0.4 0.7];  % pink label color
highWindowColor = [0 0 0];      % black label color

outputDir = fullfile(pwd, 'HeadSpeed_SWR_windows');
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

%% ================== LOAD DATA ==================

if ~exist('SWR_results', 'var')
    load(swrFile, 'SWR_results');
end

if ~exist('TrackingData', 'var')
    load(trkFile, 'TrackingData');
end

%% ================== BASIC INFO ==================

nCh = length(SWR_results);
if nCh == 0
    error('SWR_results is empty.');
end

chRef = find(arrayfun(@(s) isfield(s,'Samplingrate') && ~isempty(s.Samplingrate), SWR_results), 1, 'first');
if isempty(chRef)
    error('No Samplingrate found in SWR_results.');
end

fs = SWR_results(chRef).Samplingrate;

%% ================== HEAD SPEED ==================

t_track_raw = TrackingData.neural_time(:);
dt_raw = median(diff(t_track_raw));

headSpeed_raw = HeadSpeed(TrackingData, dt_raw, true);   % deg/s
headSpeed_raw = abs(headSpeed_raw(:));

%% ================== OPTIONAL INTERPOLATION ==================

t_track = t_track_raw;
headSpeed = headSpeed_raw;
dt = dt_raw;

if doInterpTrack

    if isempty(interpDtSec)
        interpDtSec = dt_raw;
    end

    nT = numel(t_track_raw);
    nH = numel(headSpeed_raw);

    if nH == nT - 1
        t_head = t_track_raw(2:end);
        h_head = headSpeed_raw;
    else
        nMin = min(nT, nH);
        t_head = t_track_raw(1:nMin);
        h_head = headSpeed_raw(1:nMin);
    end

    goodH = isfinite(t_head) & isfinite(h_head);
    t_head = t_head(goodH);
    h_head = h_head(goodH);

    [t_head, iaH] = unique(t_head, 'stable');
    h_head = h_head(iaH);

    t0 = t_head(1);
    t1 = t_head(end);

    if t1 <= t0
        error('Interpolation window invalid after alignment.');
    end

    t_uniform = (t0:interpDtSec:t1).';

    headSpeed = interp1(t_head, h_head, t_uniform, interpMethod, 'extrap');

    t_track = t_uniform;
    dt = interpDtSec;
end

%% ================== SMOOTH HEAD SPEED ==================

if smoothHeadSec > 0
    sigmaSampH = smoothHeadSec / dt;
    halfwH = max(1, ceil(4 * sigmaSampH));
    xH = (-halfwH:halfwH);
    gH = exp(-(xH.^2) / (2 * sigmaSampH^2));
    gH = gH / sum(gH);

    headSpeed = conv(headSpeed(:), gH(:), 'same');
end

%% ================== Z-SCORE HEAD SPEED ==================
% Z-score is computed after interpolation and smoothing.
% This means the plotted head speed and the window scoring are both z-scored.

headMeanDegPerSec = mean(headSpeed, 'omitnan');
headStdDegPerSec  = std(headSpeed, 'omitnan');

if ~isfinite(headStdDegPerSec) || headStdDegPerSec == 0
    error('Head speed standard deviation is zero or invalid; cannot z-score.');
end

headSpeedZ = (headSpeed - headMeanDegPerSec) ./ headStdDegPerSec;

% Convert the original 200 deg/s threshold into z-score units
headThreshZ = (headThreshDegPerSec - headMeanDegPerSec) ./ headStdDegPerSec;

fprintf('\n===== Head-speed z-score info =====\n');
fprintf('Head speed mean after smoothing: %.3f deg/s\n', headMeanDegPerSec);
fprintf('Head speed std after smoothing: %.3f deg/s\n', headStdDegPerSec);
fprintf('Original threshold: %.1f deg/s\n', headThreshDegPerSec);
fprintf('Equivalent z-score threshold: %.3f z\n', headThreshZ);
fprintf('===================================\n\n');

%% ================== DEFINE VALID TIME RANGE ==================

vLens = nan(nCh,1);

for ch = 1:nCh
    if isfield(SWR_results(ch),'voltage') && ~isempty(SWR_results(ch).voltage)
        vLens(ch) = numel(SWR_results(ch).voltage);
    end
end

vLens = vLens(~isnan(vLens));

if isempty(vLens)
    error('No voltage vectors found in SWR_results.');
end

tLFPmin = 0;
tLFPmax = min(vLens) / fs;

tBehMin = t_track(1);
tBehMax = t_track(end);

tMin = max(tLFPmin, tBehMin);
tMax = min(tLFPmax, tBehMax);

if tMax <= tMin
    error('Invalid valid time range.');
end

%% ================== ALL SWR EVENT TIMES ==================

allEvt = [];

for ch = 1:nCh
    if isfield(SWR_results(ch),'Ripplecenters') && ~isempty(SWR_results(ch).Ripplecenters)
        rc = double(SWR_results(ch).Ripplecenters(:));
        rc = rc(~isnan(rc) & rc > 0);

        if ~isempty(rc)
            allEvt = [allEvt; rc / fs]; %#ok<AGROW>
        end
    end
end

if isempty(allEvt)
    error('No Ripplecenters found across any channels.');
end

allEvt = sort(allEvt);
allEvt = allEvt(allEvt >= tMin & allEvt <= tMax);

%% ================== SLIDING WINDOW SEARCH ==================

winStarts = tMin:searchStepSec:(tMax - searchWindowSec);
nWins = numel(winStarts);

winEnds = winStarts + searchWindowSec;

winSWRcount = nan(nWins,1);
winSWRrate  = nan(nWins,1);
winHeadMeanZ = nan(nWins,1);
winHeadMedZ  = nan(nWins,1);
winHeadP75Z  = nan(nWins,1);

for i = 1:nWins

    w0 = winStarts(i);
    w1 = winEnds(i);

    evtMask = allEvt >= w0 & allEvt < w1;
    winSWRcount(i) = sum(evtMask);
    winSWRrate(i)  = winSWRcount(i) / searchWindowSec;

    hMask = t_track >= w0 & t_track < w1;

    if any(hMask)
        hNowZ = headSpeedZ(hMask);
        winHeadMeanZ(i) = mean(hNowZ, 'omitnan');
        winHeadMedZ(i)  = median(hNowZ, 'omitnan');
        winHeadP75Z(i)  = prctile(hNowZ, 75);
    end
end

validWin = isfinite(winHeadMedZ) & winSWRcount >= minSWRsInWindow;

lowCandidate  = validWin & winHeadMedZ < headThreshZ;
highCandidate = validWin & winHeadMedZ >= headThreshZ;

if ~any(lowCandidate)
    warning('No low-head-speed candidate found with >= %d SWRs. Relaxing minimum SWR count.', minSWRsInWindow);
    lowCandidate = isfinite(winHeadMedZ) & winHeadMedZ < headThreshZ;
end

if ~any(highCandidate)
    warning('No high-head-speed candidate found with >= %d SWRs. Relaxing minimum SWR count.', minSWRsInWindow);
    highCandidate = isfinite(winHeadMedZ) & winHeadMedZ >= headThreshZ;
end

% Score:
% prioritize many SWRs, then make low-head window as low as possible
% and high-head window as high as possible.
lowScore = -inf(nWins,1);
lowScore(lowCandidate) = zscore_safe(winSWRcount(lowCandidate)) - 0.5*zscore_safe(winHeadMedZ(lowCandidate));

highScore = -inf(nWins,1);
highScore(highCandidate) = zscore_safe(winSWRcount(highCandidate)) + 0.5*zscore_safe(winHeadMedZ(highCandidate));

[~, lowIdx] = max(lowScore);
[~, highIdx] = max(highScore);

lowWin = [winStarts(lowIdx), winEnds(lowIdx)];
highWin = [winStarts(highIdx), winEnds(highIdx)];

fprintf('\n===== Selected windows =====\n');
fprintf('LOW HEAD SPEED WINDOW:\n');
fprintf('  Time: %.2f to %.2f s\n', lowWin(1), lowWin(2));
fprintf('  SWR count: %d\n', winSWRcount(lowIdx));
fprintf('  SWR rate: %.3f events/s\n', winSWRrate(lowIdx));
fprintf('  Median head speed: %.3f z\n', winHeadMedZ(lowIdx));
fprintf('  Mean head speed: %.3f z\n', winHeadMeanZ(lowIdx));
fprintf('  75th percentile head speed: %.3f z\n\n', winHeadP75Z(lowIdx));

fprintf('HIGH HEAD SPEED WINDOW:\n');
fprintf('  Time: %.2f to %.2f s\n', highWin(1), highWin(2));
fprintf('  SWR count: %d\n', winSWRcount(highIdx));
fprintf('  SWR rate: %.3f events/s\n', winSWRrate(highIdx));
fprintf('  Median head speed: %.3f z\n', winHeadMedZ(highIdx));
fprintf('  Mean head speed: %.3f z\n', winHeadMeanZ(highIdx));
fprintf('  75th percentile head speed: %.3f z\n', winHeadP75Z(highIdx));
fprintf('============================\n\n');

%% ================== PLOT LOW HEAD ANGULAR SPEED WINDOW ONLY ==================

fig1 = figure('Position',[250 80 1250 420], 'Color','w');

tl = tiledlayout(fig1, 1, 1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

plot_head_swr_window( ...
    tl, 1, lowWin, t_track, headSpeedZ, allEvt, ...
    binSec, smoothRateMovAvgSec, headThreshZ, ...
    headZLim, rateYLim, tickSize, tickLW, ...
    headColor, rateColor, swrTickColor, threshColor, ...
    sprintf('Low head angular speed window | SWRs = %d | Median AHS = %.2f z', ...
        winSWRcount(lowIdx), winHeadMedZ(lowIdx)));

exportgraphics(fig1, fullfile(outputDir, 'Low_HeadSpeedZ_SWR_windows.png'), 'Resolution', 600);

fprintf('Saved low-head-speed figure to:\n%s\n', ...
    fullfile(outputDir, 'Low_HeadSpeedZ_SWR_windows.png'));

%% ================== OPTIONAL: SUMMARY SCATTER OF WINDOWS ==================

fig2 = figure('Position',[300 100 760 520], 'Color','w');
hold on;
grid on;

scatter(winHeadMedZ(validWin), winSWRcount(validWin), 55, 'k', 'filled', ...
    'MarkerFaceAlpha', 0.25, 'MarkerEdgeAlpha', 0.25);

scatter(winHeadMedZ(lowIdx), winSWRcount(lowIdx), 180, lowWindowColor, 'filled', ...
    'MarkerEdgeColor','k', 'LineWidth',1.5);

scatter(winHeadMedZ(highIdx), winSWRcount(highIdx), 180, highWindowColor, 'filled', ...
    'MarkerEdgeColor','k', 'LineWidth',1.5);

xline(headThreshZ, ':', 'Color', threshColor, 'LineWidth', 2);

xlabel('Median z-scored head angular speed in window');
ylabel(sprintf('SWR count per %.1f-s window', searchWindowSec));
title('Sliding-window search: SWR-rich low-AHS-z vs high-AHS-z periods');

legend({'Candidate windows', 'Selected low-AHS-z window', 'Selected high-AHS-z window', 'AHS threshold'}, ...
    'Location','best', 'Box','off');

set(gca,'FontSize',15,'LineWidth',1.2,'Box','off');

exportgraphics(fig2, fullfile(outputDir, 'SlidingWindow_Search_Summary_HeadSpeedZ.png'), 'Resolution', 600);

%% ============================================================
% LOCAL FUNCTIONS
%% ============================================================

function z = zscore_safe(x)
    x = double(x(:));
    if numel(x) < 2 || std(x, 'omitnan') == 0 || all(~isfinite(x))
        z = zeros(size(x));
    else
        z = (x - mean(x, 'omitnan')) ./ std(x, 'omitnan');
        z(~isfinite(z)) = 0;
    end
end

function plot_head_swr_window( ...
    tl, tileNum, win, t_track, headSpeedZ, allEvt, ...
    binSec, smoothRateMovAvgSec, headThreshZ, ...
    headZLim, rateYLim, tickSize, tickLW, ...
    headColor, rateColor, swrTickColor, threshColor, plotTitle)

    tMinPlot = win(1);
    tMaxPlot = win(2);

    idxPlot = t_track >= tMinPlot & t_track <= tMaxPlot;
    allEvtPlot = allEvt(allEvt >= tMinPlot & allEvt <= tMaxPlot);

    % SWR rate
    edgesPlot = tMinPlot:binSec:tMaxPlot;

    if edgesPlot(end) < tMaxPlot
        edgesPlot = [edgesPlot tMaxPlot];
    end

    centersPlot = edgesPlot(1:end-1) + diff(edgesPlot) / 2;
    countsPlot = histcounts(allEvt, edgesPlot);
    rateHzPlot = countsPlot ./ diff(edgesPlot);

    if smoothRateMovAvgSec > 0
        winBins = max(1, round(smoothRateMovAvgSec / binSec));
        rateHzPlot = movmean(rateHzPlot, winBins, 'Endpoints','shrink');
    end

    if numel(centersPlot) >= 4
        fineT = linspace(centersPlot(1), centersPlot(end), 500);
        fineRate = interp1(centersPlot, rateHzPlot, fineT, 'pchip');
    else
        fineT = centersPlot;
        fineRate = rateHzPlot;
    end

    fineRate(fineRate < 0) = 0;

    ax = nexttile(tl, tileNum);
    hold(ax,'on');
    grid(ax,'on');

    yyaxis(ax,'left');

    plot(ax, t_track(idxPlot), headSpeedZ(idxPlot), ...
        'LineWidth', 1.8, ...
        'Color', headColor);

    ylabel(ax,'Head angular speed z-score');
    ylim(ax, headZLim);
    ax.YAxis(1).Color = headColor;

    if ~isempty(headThreshZ)
        yline(ax, headThreshZ, ':', ...
            'Color', threshColor, ...
            'LineWidth', 1.5);
    end

    % SWR ticks near top of head-speed z-score axis
    yMark = headZLim(2) - 0.06 * diff(headZLim);

    sc = scatter(ax, allEvtPlot, yMark * ones(size(allEvtPlot)), ...
        tickSize, swrTickColor, '|', ...
        'LineWidth', tickLW);

    uistack(sc, 'top');

    yyaxis(ax,'right');

    plot(ax, fineT, fineRate, '--', ...
        'Color', rateColor, ...
        'LineWidth', 2.4);

    ylabel(ax,'SWR rate (events/s)');
    ylim(ax, rateYLim);
    ax.YAxis(2).Color = rateColor;

    xlim(ax,[tMinPlot tMaxPlot]);
    xlabel(ax,'Time (s)');
    title(ax, plotTitle);

    set(ax, ...
        'FontSize', 15, ...
        'LineWidth', 1.3, ...
        'Box', 'off');

    yyaxis(ax,'left');
end