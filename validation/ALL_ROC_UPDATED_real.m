%% ===== Merge ROC plots: Our method + Kay + Karlsson + Liset AI (SVM) =====
%  - Concave fitted ROC curves
%  - AUC computed from concave fit
%  - Liset AI (rippl-AI SVM) evaluated vs Human GT using:
%       Sensitivity: event-based (GT start within detection interval ±tol)
%       Specificity: sample-based (negative samples outside ±tol windows)

clear; clc; %close all;

% --- Base directory for Validation ---
out_dir   = string(swr_path('Validation'));

% --- Session names ---
session   = "Segment_ripplefiltered";   % Kay/Karlsson (Python) metrics on ripple-filtered segment
session1  = "HumanGT_Overlap";          % Our MATLAB sweep using Human_GT_Overlap

% --- Input MAT paths ---
ek_mat_path     = fullfile(out_dir, session  + "_EK_threshold_sens_spec_idxGT.mat");
method_mat_path = fullfile(out_dir, session1 + "_50ms_ROC_AUC_SWsweep.mat");

% --- Liset AI (rippl-AI SVM) Python sweep outputs ---
svm_out_dir  = fullfile(out_dir, "rippl-AI", "outputs");  % <- where python saved
svm_mat_path = fullfile(svm_out_dir, "Seq_C_20190521_X8ch_thr0p05_to_1p00_LisetAI_SVM_probSweep_idxGT.mat");

% --- Time base + GT for evaluating Liset AI ---
lfp_mat_path = fullfile(out_dir, "Segment_Voltage_Time_Window.mat"); % contains Segment.time (ms)
gt_mat_path  = fullfile(out_dir, "Human_GT_Overlap.mat");            % contains S_overlap.intervals_idx

tol_ms       = 25;               % ± for matching GT start times (ms)
tol_s        = tol_ms/1000;      % seconds

% --- Figure outputs (tagged with idxGT / 50ms) ---
fig1_path = fullfile(out_dir, session + "_FIG1_AllROC_Method_Kay_Karlsson_LisetAI_idxGT.png");
fig2_path = fullfile(out_dir, session + "_FIG2_AllROC_MethodOnly_Fitted_idxGT.png");
fig3_path = fullfile(out_dir, session + "_FIG3_ROC_SWzTarget_vs_KayKarlsson_LisetAI_Fitted_idxGT.png");
fig4_path = fullfile(out_dir, session + "_FIG4_AUCfit_vs_SWz_idxGT.png");

% Which SW z to use for Fig 3 (nearest will be used if exact not present)
SW_Z_TARGET = 2.0;

%% --- Palette ---
COL.ours = [0.0 0.0 0.35];          % dark blue
COL.kay  = [0.8500 0.3250 0.0980];  % orange
COL.karl = [0.4660 0.6740 0.1880];  % green
COL.svm  = [0.4940 0.1840 0.5560];  % purple (Liset AI / rippl-AI SVM)

%% --- Load Kay/Karlsson (Python .mat) ---
E = load(ek_mat_path);
if isfield(E, 'kay_fpr'),      kay_fpr  = E.kay_fpr(:);             else, kay_fpr  = 1 - E.kay_specificity(:);       end
if isfield(E, 'karl_fpr'),     karl_fpr = E.karlsson_fpr(:);        else, karl_fpr = 1 - E.karlsson_specificity(:); end
kay_tpr  = E.kay_sensitivity(:);
karl_tpr = E.karlsson_sensitivity(:);
[kay_fpr,   kidx]  = sort(kay_fpr,  'ascend');  kay_tpr  = kay_tpr(kidx);
[karl_fpr, kridx]  = sort(karl_fpr, 'ascend');  karl_tpr = karl_tpr(kridx);

%% --- Load OUR method sweep (MATLAB .mat) ---
M = load(method_mat_path);
SW_ZS = M.SW_ZS(:);
TPR   = M.TPR;           % n_sw x n_rip
FPR   = M.FPR;           % n_sw x n_rip
if isfield(M,'RIPPLE_ZS'), RIPPLE_ZS = M.RIPPLE_ZS(:); else, RIPPLE_ZS = []; end %#ok<NASGU>
n_sw  = numel(SW_ZS);
assert(size(TPR,1)==n_sw && size(FPR,1)==n_sw, 'Mismatch in SW dimension.');

%% --- Load Liset AI (rippl-AI SVM) sweep outputs (Python MAT) ---
SVM = load(svm_mat_path);

% time base from python output (guaranteed to match detections)
if ~isfield(SVM,"time_s")
    error("Python SVM MAT must contain time_s. Path: %s", svm_mat_path);
end
time_s = double(SVM.time_s(:));
T      = numel(time_s);

% thresholds + detections
if ~isfield(SVM,"thresholds_prob") || ~isfield(SVM,"det_intervals_s_cell")
    error("Python SVM MAT missing thresholds_prob or det_intervals_s_cell. Path: %s", svm_mat_path);
end

svm_thr_in  = double(SVM.thresholds_prob(:));
det_s_cell  = SVM.det_intervals_s_cell;

% MATLAB sometimes loads as 1xN cell; normalize to Nx1
det_s_cell = det_s_cell(:);

if numel(det_s_cell) ~= numel(svm_thr_in)
    error("Mismatch: num thresholds (%d) vs num det cells (%d).", numel(svm_thr_in), numel(det_s_cell));
end

%% --- Load Human GT (interval indices) and convert to start times (seconds) ---
Ld = load(gt_mat_path);

if isfield(Ld, "S_overlap")
    GT = Ld.S_overlap;
elseif isfield(Ld, "Human_GT_Overlap")
    GT = Ld.Human_GT_Overlap;
else
    fns = fieldnames(Ld);
    if isempty(fns), error("Human_GT_Overlap.mat appears empty."); end
    GT = Ld.(fns{1});
    warning("Using GT struct '%s' from Human_GT_Overlap.mat.", fns{1});
end

if ~isfield(GT, "intervals_idx")
    error("GT struct must contain field 'intervals_idx' [Nx2] sample indices.");
end

gt_idx = double(GT.intervals_idx);
gt_idx(:,1) = max(1, min(T, gt_idx(:,1)));
gt_idx(:,2) = max(1, min(T, gt_idx(:,2)));

gt_real_s = time_s(gt_idx(:,1));   % GT START times (seconds)

fprintf("[INFO] GT events: %d, tol=±%d ms\n", numel(gt_real_s), tol_ms);

%% --- Compute SVM ROC vectors (TPR/FPR) across thresholds ---
svm_tpr = zeros(numel(svm_thr_in),1);
svm_fpr = zeros(numel(svm_thr_in),1);

for ii = 1:numel(svm_thr_in)

    det_intervals_s = det_s_cell{ii};
    if isempty(det_intervals_s)
        det_intervals_s = zeros(0,2);
    else
        det_intervals_s = double(det_intervals_s);
        if size(det_intervals_s,2) ~= 2
            error("det_intervals_s_cell{%d} must be Nx2 [start end] seconds.", ii);
        end
    end

    [sens, spec] = eval_sens_spec_from_intervals(det_intervals_s, gt_real_s, time_s, tol_s);
    svm_tpr(ii) = sens;
    svm_fpr(ii) = 1 - spec;
end

% sort by FPR for ROC polyline
[svm_fpr, sidx] = sort(svm_fpr, "ascend");
svm_tpr = svm_tpr(sidx);
svm_thr = svm_thr_in(sidx);

save(fullfile(out_dir, "LisetAI_SVM_TPR_FPR_idxGT.mat"), ...
    "svm_thr", "svm_tpr", "svm_fpr", "tol_ms", "-v7");
fprintf("[INFO] Saved Liset AI ROC vectors to LisetAI_SVM_TPR_FPR_idxGT.mat\n");

%% --- Precompute FIT-based AUCs (concave, force (1,1), free intercept at x=0) ---
AUC_fit     = zeros(n_sw,1);
Xgrid_cell  = cell(n_sw,1);
Yfit_cell   = cell(n_sw,1);

for i = 1:n_sw
    [x_i, y_i] = roc_polyline(FPR(i,:), TPR(i,:));      % unique FPR, max TPR (upper envelope of raw)
    [xg, yf, auc] = roc_concave_fit_auc(x_i, y_i);      % concave-down, monotone, force (1,1), extrapolate to x=0
    AUC_fit(i)    = auc;
    Xgrid_cell{i} = xg;
    Yfit_cell{i}  = yf;
end

%% ========== FIGURE 1: Our method + Kay + Karlsson + Liset AI (concave fitted curves) ==========
figure('Color','w','Position',[100 100 720 720]); hold on; grid on; box on;

% our family (many SW curves)
for i = 1:n_sw
    plot(Xgrid_cell{i}, Yfit_cell{i}, 'Color', COL.ours, 'LineWidth', 1.8);
end
h_ours = plot(NaN,NaN,'-','Color',COL.ours,'LineWidth', 2.2,...
    'DisplayName','Our method (concave fit, free at x=0)');

% Kay / Karlsson fits
[x_kay_raw,  y_kay_raw]  = roc_polyline(kay_fpr,  kay_tpr);
[x_karl_raw, y_karl_raw] = roc_polyline(karl_fpr, karl_tpr);
[xg_kay,  yf_kay,  auc_kay ]  = roc_concave_fit_auc(x_kay_raw,  y_kay_raw);
[xg_karl, yf_karl, auc_karl]  = roc_concave_fit_auc(x_karl_raw, y_karl_raw);

h_kay  = plot(xg_kay,  yf_kay,  'Color', COL.kay,  'LineWidth', 2.2, ...
    'DisplayName', sprintf('Kay (AUC=%.3f)',  auc_kay));
h_karl = plot(xg_karl, yf_karl, 'Color', COL.karl, 'LineWidth', 2.2, ...
    'DisplayName', sprintf('Karlsson (AUC=%.3f)', auc_karl));

% Liset AI (SVM)
[x_svm_raw, y_svm_raw] = roc_polyline(svm_fpr, svm_tpr);
[xg_svm, yf_svm, auc_svm] = roc_concave_fit_auc(x_svm_raw, y_svm_raw);

h_svm = plot(xg_svm, yf_svm, 'Color', COL.svm, 'LineWidth', 2.2, ...
    'DisplayName', sprintf('Liset AI (SVM) (AUC=%.3f)', auc_svm));

plot([0 1],[0 1],'k--','LineWidth',1,'HandleVisibility','off');
xlabel('False Positive Rate (1 - Specificity)');
ylabel('True Positive Rate (Sensitivity)');
title('All ROC Curves (Concave fits, forced (1,1), free at x=0)');
legend([h_ours h_kay h_karl h_svm], 'Location','southeast');
xlim([0 1]); ylim([0 1]);
exportgraphics(gcf, fig1_path, 'Resolution', 200);

%% ========== FIGURE 2: Our method only (each SW z colored), AUC from concave fit ==========
figure('Color','w','Position',[860 100 720 720]); hold on; grid on; box on;
if exist('turbo','file'), cmap = turbo(n_sw); else, cmap = parula(n_sw); end
legend_entries = strings(0);

for i = 1:n_sw
    plot(Xgrid_cell{i}, Yfit_cell{i}, 'LineWidth', 2, 'Color', cmap(i,:));
    legend_entries(end+1) = sprintf('SW z=%.2f, AUC_{fit}=%.3f', SW_ZS(i), AUC_fit(i)); %#ok<SAGROW>
end

plot([0 1],[0 1],'k--','LineWidth',1);
xlabel('False Positive Rate (1 - Specificity)');
ylabel('True Positive Rate (Sensitivity)');
title('Our Method: ROC vs Ripple z (Concave fit, forced (1,1), free at x=0)');
legend(legend_entries, 'Location','southeast', 'NumColumns', 1, 'Interpreter','none');
xlim([0 1]); ylim([0 1]);
colormap(cmap); cb = colorbar;
cb.Label.String = 'SW z-threshold';
cb.Ticks = linspace(0,1,numel(SW_ZS));
cb.TickLabels = arrayfun(@(z) sprintf('%.1f', z), SW_ZS, 'UniformOutput', false);
exportgraphics(gcf, fig2_path, 'Resolution', 200);

%% ========== FIGURE 3: Chosen SW z vs Kay/Karlsson/LisetAI (concave fits) ==========
[~, i_near] = min(abs(SW_ZS - SW_Z_TARGET));
sw_chosen = SW_ZS(i_near);

[x_ours_raw, y_ours_raw] = roc_polyline(FPR(i_near,:), TPR(i_near,:));
[xg_ours,  yf_ours,  auc_ours] = roc_concave_fit_auc(x_ours_raw,  y_ours_raw);

[x_kay_raw,  y_kay_raw]  = roc_polyline(kay_fpr,  kay_tpr);
[x_karl_raw, y_karl_raw] = roc_polyline(karl_fpr, karl_tpr);
[xg_kay,  yf_kay,  auc_kay ]  = roc_concave_fit_auc(x_kay_raw,  y_kay_raw);
[xg_karl, yf_karl, auc_karl]  = roc_concave_fit_auc(x_karl_raw, y_karl_raw);

[x_svm_raw, y_svm_raw] = roc_polyline(svm_fpr, svm_tpr);
[xg_svm, yf_svm, auc_svm] = roc_concave_fit_auc(x_svm_raw, y_svm_raw);

fig3 = figure('Color','w','Position',[100 860 950 760]);
ax   = axes('Parent', fig3); hold(ax,'on'); grid(ax,'on'); box(ax,'on');

h_ours = plot(ax, xg_ours,  yf_ours,  'LineWidth', 2.6, 'Color', COL.ours, ...
    'DisplayName', sprintf('Our (AUC=%.3f, SW z=%.2f)', auc_ours, sw_chosen));
h_kay  = plot(ax, xg_kay,   yf_kay,   'LineWidth', 2.6, 'Color', COL.kay, ...
    'DisplayName', sprintf('Kay (AUC=%.3f)',  auc_kay));
h_karl = plot(ax, xg_karl,  yf_karl,  'LineWidth', 2.6, 'Color', COL.karl, ...
    'DisplayName', sprintf('Karlsson (AUC=%.3f)', auc_karl));
h_svm  = plot(ax, xg_svm,   yf_svm,   'LineWidth', 2.6, 'Color', COL.svm, ...
    'DisplayName', sprintf('Liset AI (SVM) (AUC=%.3f)', auc_svm));

% plot raw points
plot(ax, x_ours_raw,  y_ours_raw,  'o', 'MarkerSize', 7, 'MarkerFaceColor', COL.ours, 'MarkerEdgeColor','w', 'HandleVisibility','off');
plot(ax, x_kay_raw,   y_kay_raw,   'o', 'MarkerSize', 7, 'MarkerFaceColor', COL.kay,  'MarkerEdgeColor','w', 'HandleVisibility','off');
plot(ax, x_karl_raw,  y_karl_raw,  'o', 'MarkerSize', 7, 'MarkerFaceColor', COL.karl, 'MarkerEdgeColor','w', 'HandleVisibility','off');
plot(ax, x_svm_raw,   y_svm_raw,   'o', 'MarkerSize', 7, 'MarkerFaceColor', COL.svm,  'MarkerEdgeColor','w', 'HandleVisibility','off');

plot(ax, [0 1],[0 1],'k--','LineWidth',1,'HandleVisibility','off');
xlabel(ax, 'False Positive Rate (1 - Specificity)');
ylabel(ax, 'True Positive Rate (Sensitivity)');
title(ax, 'ROC (Concave fitted curves, forced (1,1), free at x=0)');
ylim(ax, [0 1]); xlim(ax, [0 1]);
legend(ax, [h_ours h_kay h_karl h_svm], 'Location','southeast');

exportgraphics(fig3, fig3_path, 'Resolution', 220);

%% ========== FIGURE 4: AUC (concave fit) vs SW z ==========
figure('Color','w','Position',[860 860 720 520]); hold on; grid on; box on;
plot(SW_ZS, AUC_fit, 'o-', 'LineWidth', 2, 'MarkerSize', 6, 'Color', COL.ours);
xlabel('SW z-threshold');
ylabel('AUC (concave fit, forced (1,1))');
title('AUC vs SW z (Concave fits with forced (1,1), free at x=0)');
xlim([min(SW_ZS) max(SW_ZS)]); ylim([0 1]);
exportgraphics(gcf, fig4_path, 'Resolution', 200);

fprintf("Saved:\n  %s\n  %s\n  %s\n  %s\n", fig1_path, fig2_path, fig3_path, fig4_path);

%% ================== Helpers ==================
function [x, y] = roc_polyline(fpr_row, tpr_row)
% Collapse duplicate FPRs by taking the max TPR (upper envelope), sorted by FPR.
    f = fpr_row(:);
    t = tpr_row(:);
    valid = isfinite(f) & isfinite(t);
    f = f(valid);
    t = t(valid);
    if isempty(f), x = []; y = []; return; end
    [f, s] = sort(f, 'ascend');
    t = t(s);
    [fu, ~, ic] = unique(f, 'stable');
    tu = accumarray(ic, t, [], @max);
    x = fu;
    y = tu;
    x = max(min(x,1),0);
    y = max(min(y,1),0);
end
function [xg, yfit, auc] = roc_concave_fit_auc(x, y)
% Smooth, concave-ish ROC fit:
% 1) Build upper concave envelope (piecewise-linear)
% 2) Smooth it with PCHIP (curved, shape-preserving)
% 3) Enforce monotone nondecreasing + clip + compute AUC

    x = x(:); y = y(:);
    valid = isfinite(x) & isfinite(y);
    x = x(valid); y = y(valid);

    x = max(min(x,1),0);
    y = max(min(y,1),0);

    if isempty(x)
        xg   = linspace(0,1,1001).';
        yfit = zeros(size(xg));
        auc  = 0;
        return;
    end

    % ---- force endpoint (1,1) ----
    x = [x; 1];
    y = [y; 1];

    % ---- sort + unique x (upper envelope over duplicates) ----
    [xs, s] = sort(x, 'ascend');
    ys      = y(s);
    [xu, ~, ic] = unique(xs);
    yu = accumarray(ic, ys, [], @max);
    x = xu; y = yu;

    % Force exact (1,1)
    if x(end) < 1
        x = [x; 1];
        y = [y; 1];
    else
        x(end) = 1; y(end) = 1;
    end

    % ---- build upper concave envelope (slopes non-increasing) ----
    X = []; Y = [];
    for k = 1:numel(x)
        X(end+1,1) = x(k); %#ok<AGROW>
        Y(end+1,1) = y(k); %#ok<AGROW>
        while numel(X) >= 3
            n = numel(X);
            s1 = (Y(n-1) - Y(n-2)) / max(X(n-1) - X(n-2), eps);
            s2 = (Y(n)   - Y(n-1)) / max(X(n)   - X(n-1), eps);
            % concave-down requires slopes non-increasing: s2 <= s1
            if s2 <= s1 + 1e-12
                break;
            else
                X(n-1) = [];
                Y(n-1) = [];
            end
        end
    end

    % Enforce nondecreasing at knots
    for k = 2:numel(Y)
        Y(k) = max(Y(k), Y(k-1));
    end
    Y = max(min(Y,1),0);

    % ---- evaluate on grid ----
    xg = linspace(0,1,1001).';

    % Curved smoothing: PCHIP through concave-envelope knots
    % (shape-preserving; avoids overshoot of spline)
    yfit = pchip(X, Y, xg);

    % safety: clip + enforce monotone nondecreasing
    yfit = max(min(yfit,1),0);
    yfit = cummax(yfit);

    auc = trapz(xg, yfit);
end


function [sens, spec, counts] = eval_sens_spec_from_intervals(det_intervals_s, gt_real_s, time_s, tol_s)
% Sensitivity (event-based):
%   GT start is a hit if any detection interval (expanded by ±tol_s) contains it.
%
% Specificity (sample-based):
%   positive samples: within ±tol_s of any GT start
%   negative samples: everything else
%   FP_samples: negative samples flagged by detector
%   TN_samples: negative samples not flagged

    % Event-based sensitivity
    hit_real = match_times_to_intervals(gt_real_s, det_intervals_s, tol_s);
    TP = sum(hit_real);
    FN = numel(hit_real) - TP;
    sens = TP / max(TP + FN, 1);

    % Sample-based specificity
    T = numel(time_s);

    pos_mask = false(T,1);
    for k = 1:numel(gt_real_s)
        t0 = gt_real_s(k);
        pos_mask = pos_mask | (time_s >= t0 - tol_s & time_s <= t0 + tol_s);
    end
    neg_mask = ~pos_mask;

    det_mask = false(T,1);
    if ~isempty(det_intervals_s)
        for k = 1:size(det_intervals_s,1)
            ds = det_intervals_s(k,1);
            de = det_intervals_s(k,2);
            det_mask = det_mask | (time_s >= ds & time_s <= de);
        end
    end

    FP_samples = sum(det_mask & neg_mask);
    TN_samples = sum(~det_mask & neg_mask);

    spec = TN_samples / max(TN_samples + FP_samples, 1);

    if nargout > 2
        counts = struct('TP',TP,'FN',FN,'FP_samples',FP_samples,'TN_samples',TN_samples);
    end
end

function hit = match_times_to_intervals(gt_times_s, det_intervals_s, tol_s)
    n = numel(gt_times_s);
    hit = false(n,1);
    if isempty(det_intervals_s) || n==0, return; end
    D = [det_intervals_s(:,1)-tol_s, det_intervals_s(:,2)+tol_s];
    for i = 1:n
        t = gt_times_s(i);
        hit(i) = any((t >= D(:,1)) & (t <= D(:,2)));
    end
end
function [det_idx_cell, det_s_cell] = get_our_detection_cells_from_struct(S)
    det_idx_cell = [];
    det_s_cell   = [];

    idxNames = { ...
        'det_intervals_idx_cell', ...
        'our_det_intervals_idx_cell', ...
        'detections_idx_cell', ...
        'det_idx_cell'};

    sNames = { ...
        'det_intervals_s_cell', ...
        'our_det_intervals_s_cell', ...
        'detections_s_cell', ...
        'det_s_cell'};

    for i = 1:numel(idxNames)
        if isfield(S, idxNames{i})
            det_idx_cell = S.(idxNames{i});
            break;
        end
    end

    for i = 1:numel(sNames)
        if isfield(S, sNames{i})
            det_s_cell = S.(sNames{i});
            break;
        end
    end
end

function idxIntervals = interval_seconds_to_idx(intervals_s, time_s)
    if isempty(intervals_s)
        idxIntervals = zeros(0,2);
        return;
    end

    intervals_s = double(intervals_s);
    idxIntervals = zeros(size(intervals_s));

    for i = 1:size(intervals_s,1)
        [~, i1] = min(abs(time_s - intervals_s(i,1)));
        [~, i2] = min(abs(time_s - intervals_s(i,2)));
        idxIntervals(i,:) = [i1 i2];
    end

    idxIntervals = sort(idxIntervals, 2);
end

function [sig, t_s] = extract_segment_signal_and_time(L)
    % Try to find Segment struct first
    if isfield(L, 'Segment')
        X = L.Segment;
    else
        fns = fieldnames(L);
        if isempty(fns)
            error('Segment_Voltage_Time_Window.mat is empty.');
        end
        X = L.(fns{1});
    end

    % --- time ---
    timeFieldCandidates = {'time','time_ms','t','t_ms'};
    t_raw = [];

    for i = 1:numel(timeFieldCandidates)
        fn = timeFieldCandidates{i};
        if isstruct(X) && isfield(X, fn)
            t_raw = X.(fn);
            break;
        end
    end

    if isempty(t_raw)
        error('Could not find a time field in Segment struct.');
    end

    t_raw = double(t_raw(:));

    % Script comment says Segment.time is in ms, so convert to s
    if max(abs(t_raw)) > 10
        t_s = t_raw / 1000;
    else
        t_s = t_raw;
    end

    % --- signal ---
    sig = [];
    if isstruct(X)
        fns = fieldnames(X);
        for i = 1:numel(fns)
            val = X.(fns{i});
            if ~isnumeric(val) || isempty(val)
                continue;
            end

            if isvector(val) && numel(val) == numel(t_s)
                sig = double(val(:));
                break;
            elseif ismatrix(val)
                if size(val,2) == numel(t_s)
                    sig = double(val(1,:)).';
                    break;
                elseif size(val,1) == numel(t_s)
                    sig = double(val(:,1));
                    break;
                end
            end
        end
    end

    if isempty(sig)
        error('Could not find a numeric signal in Segment struct with dimension matching time.');
    end
end

function [hitMask, matchedDetIdx] = match_gt_intervals_to_detection_intervals(gt_idx, det_idx, t_s, tol_s)
    nGT = size(gt_idx,1);
    hitMask = false(nGT,1);
    matchedDetIdx = nan(nGT,1);

    if isempty(det_idx) || isempty(gt_idx)
        return;
    end

    gt_start_s = t_s(gt_idx(:,1));

    det_start_s = t_s(det_idx(:,1));
    det_end_s   = t_s(det_idx(:,2));

    % same rule as your ROC sensitivity:
    % GT start is a hit if it falls inside detection interval ±tol
    for g = 1:nGT
        thisGT = gt_start_s(g);
        cand = find(thisGT >= (det_start_s - tol_s) & thisGT <= (det_end_s + tol_s));

        if ~isempty(cand)
            % choose detection whose start is closest to GT start
            [~, k] = min(abs(det_start_s(cand) - thisGT));
            hitMask(g) = true;
            matchedDetIdx(g) = cand(k);
        end
    end
end