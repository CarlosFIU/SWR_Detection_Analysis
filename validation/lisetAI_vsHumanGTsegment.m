%% =================== CONFIG ===================
clear; clc; close all;

base_dir = string(swr_path('Validation'));  % change if needed

lfp_mat_path = fullfile(base_dir, "Segment_Voltage_Time_Window.mat"); % Segment.voltage, Segment.time (ms)
gt_mat_path  = fullfile(base_dir, "Human_GT_Overlap.mat");           % S_overlap.intervals_idx (Nx2)

% <-- this is the file you created from Python
svm_roc_path = fullfile(base_dir, "rippl-AI","rippl_out_1000", "roc_event_indices.mat");

tol_ms = 50;            % +/- start-time tolerance in ms
tol_s  = tol_ms/1000;

session = "SVM_vs_HumanGT_Overlap";
out_dir = base_dir;

roc_mat_path = fullfile(out_dir, session + "_50ms_ROC.mat");
fig_roc_path = fullfile(out_dir, session + "_50ms_ROC.png");
%% ==============================================


%% ---------- Load LFP time base ----------
S_seg = load(lfp_mat_path);
if ~isfield(S_seg,"Segment"), error("Missing Segment struct in %s", lfp_mat_path); end
Segment = S_seg.Segment;

if ~isfield(Segment,"time"), error("Segment.time missing"); end
time_ms = double(Segment.time(:));   % ms
T = numel(time_ms);
if T < 2, error("Time vector too short"); end

dt_ms = median(diff(time_ms));
Fs = round(1000/dt_ms);
time_s = time_ms/1000;

fprintf("Fs = %d Hz (dt ≈ %.3f ms), T = %d samples\n", Fs, dt_ms, T);


%% ---------- Load GT ----------
Ld = load(gt_mat_path);

if isfield(Ld, "S_overlap")
    GT = Ld.S_overlap;
elseif isfield(Ld, "Human_GT_Overlap")
    GT = Ld.Human_GT_Overlap;
else
    fns = fieldnames(Ld);
    if isempty(fns), error("GT mat looks empty"); end
    GT = Ld.(fns{1});
    warning("Using GT struct '%s'", fns{1});
end

if ~isfield(GT,"intervals_idx")
    error("GT struct must contain intervals_idx [Nx2] sample indices.");
end

gt_idx = GT.intervals_idx;  % [N x 2] indices into time_s
gt_idx = double(gt_idx);

% Safety clip (in case any intervals sit exactly at ends)
gt_idx(:,1) = max(1, min(T, gt_idx(:,1)));
gt_idx(:,2) = max(1, min(T, gt_idx(:,2)));

gt_real_s = time_s(gt_idx(:,1));   % GT START times (seconds)
fprintf("[INFO] GT events: %d\n", numel(gt_real_s));


%% ---------- Load SVM threshold sweep detections ----------
S_svm = load(svm_roc_path);

if ~isfield(S_svm,"roc")
    error("roc_event_indices.mat must contain variable 'roc' (struct).");
end
roc = S_svm.roc;

thr_fields = fieldnames(roc);
thr_fields = sort(thr_fields);  % thr_005, thr_010, ...

n_thr = numel(thr_fields);

TPR = zeros(n_thr,1);   % sensitivity
FPR = zeros(n_thr,1);   % 1 - specificity
THR = zeros(n_thr,1);   % numeric thresholds

for i = 1:n_thr
    k = thr_fields{i};

    if ~isfield(roc.(k),"threshold")
        error("roc.%s.threshold missing", k);
    end
    THR(i) = roc.(k).threshold;

    if ~isfield(roc.(k),"intervals_idx_1000")
        error("roc.%s.intervals_idx_1000 missing", k);
    end

    det_idx = double(roc.(k).intervals_idx_1000); % [M x 2] (start,end) in samples at 1000Hz-ish

    % If your time base Fs is NOT 1000, indices still map by sample number;
    % we convert indices -> seconds using Segment.time vector.
    if isempty(det_idx)
        det_intervals_s = [];
    else
        det_idx(:,1) = max(1, min(T, det_idx(:,1)));
        det_idx(:,2) = max(1, min(T, det_idx(:,2)));
        det_intervals_s = [time_s(det_idx(:,1)), time_s(det_idx(:,2))];
    end

    [sens, spec] = eval_sens_spec_from_intervals(det_intervals_s, gt_real_s, time_s, tol_s);
    TPR(i) = sens;
    FPR(i) = 1 - spec;

    fprintf("[thr=%.2f] events=%d | TPR=%.3f | FPR=%.3f\n", THR(i), size(det_idx,1), TPR(i), FPR(i));
end

% Sort by FPR for AUC / plotting
[fpr_sorted, sidx] = sort(FPR, "ascend");
tpr_sorted = TPR(sidx);
thr_sorted = THR(sidx);

[f_smooth, t_smooth, auc_val] = smooth_roc_and_auc(fpr_sorted, tpr_sorted);
fprintf("AUC = %.3f\n", auc_val);


%% ---------- Save ----------
save(roc_mat_path, "THR", "TPR", "FPR", "auc_val", "tol_ms", "Fs", "thr_fields", "-v7");
fprintf("Saved ROC mat: %s\n", roc_mat_path);


%% ---------- Plot ROC ----------
figure('Color','w','Position',[100 100 640 640]); hold on; grid on; box on;
plot(f_smooth, t_smooth, 'LineWidth', 2);
plot(fpr_sorted, tpr_sorted, 'o', 'MarkerFaceColor', 'k');
plot([0 1],[0 1],'k--','LineWidth',1);
xlabel('False Positive Rate (1 - Specificity)');
ylabel('True Positive Rate (Sensitivity)');
title(sprintf('SVM ROC (tol = \\pm%d ms), AUC = %.3f', tol_ms, auc_val));
xlim([0 1]); ylim([0 1]);

% annotate points with thresholds (optional; can be busy)
for i = 1:numel(thr_sorted)
    text(fpr_sorted(i)+0.01, tpr_sorted(i), sprintf('%.2f', thr_sorted(i)), 'FontSize', 8);
end

saveas(gcf, fig_roc_path);
fprintf("Saved ROC fig: %s\n", fig_roc_path);


%% =================== HELPERS ===================
function [sens, spec, counts] = eval_sens_spec_from_intervals(det_intervals_s, gt_real_s, time_s, tol_s)
% det_intervals_s: [Kx2] detection intervals in seconds
% gt_real_s:       [Nx1] GT start times (seconds)
% time_s:          [Tx1] full recording time vector (seconds)
% tol_s:           scalar time tolerance (seconds)
%
% Sensitivity (event-based):
%   An event is a hit if any detection (expanded by ±tol_s) covers its start time.
%
% Specificity (sample-based):
%   - Positive samples: within ±tol_s of any GT start.
%   - Negative samples: all other time points.
%   - FP_samples: negative samples flagged by the detector.
%   - TN_samples: negative samples not flagged.
%   spec = TN_samples / (TN_samples + FP_samples).

    % 1) Event-based sensitivity
    hit_real = match_times_to_intervals(gt_real_s, det_intervals_s, tol_s);
    TP = sum(hit_real);
    FN = numel(hit_real) - TP;
    sens = TP / max(TP + FN, 1);

    % 2) Sample-based specificity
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
    for i=1:n
        t = gt_times_s(i);
        hit(i) = any( (t >= D(:,1)) & (t <= D(:,2)) );
    end
end

function [f, t, auc] = smooth_roc_and_auc(fpr_row, tpr_row)
% Collapse duplicate FPRs (keep max TPR), augment ends, then pchip + AUC.
    fpr_row = fpr_row(:);
    tpr_row = tpr_row(:);

    [fpr_row, sidx] = sort(fpr_row, 'ascend');
    tpr_row = tpr_row(sidx);

    [fpru, ~, ic] = unique(fpr_row, 'stable');
    tpru = zeros(size(fpru));
    for kk = 1:numel(fpru)
        tpru(kk) = max(tpr_row(ic == kk));
    end

    fpr_aug = [0; fpru; 1];
    tpr_aug = [0; tpru; 1];
    [fpr_aug, ia] = unique(fpr_aug, 'stable');
    tpr_aug = tpr_aug(ia);

    if numel(fpr_aug) < 2
        f = [0 1];
        t = [0 1];
        auc = 0.5;
        return;
    end

    f = linspace(0,1,1001);
    t = pchip(fpr_aug, tpr_aug, f);
    t = max(min(t,1),0);

    auc = trapz(f, t);
end
