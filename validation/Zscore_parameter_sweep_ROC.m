%% =================== CONFIG ===================
clear; clc; close all;

% ---- Base directory for inputs + outputs ----
base_dir = string(swr_path('Validation'));

% ---- Inputs ----
lfp_mat_path = fullfile(base_dir, "Segment_Voltage_Time_Window.mat"); % contains struct Segment.voltage, Segment.time
gt_mat_path  = fullfile(base_dir, "Human_GT_Overlap.mat");           % contains overlap intervals

tol_ms       = 50;               % ± for matching GT start times (ms)
tol_s        = tol_ms/1000;      % seconds

% ---- Sweeps ----
RIPPLE_ZS    = 0:.5:10;          % inner sweep: makes ROC (x-axis)
SW_ZS        = 0:1:4;            % outer sweep: compute AUC for each SW z

% ---- Output ----
out_dir      = base_dir;         % all outputs here
session      = "HumanGT_Overlap";

roc_mat_path = fullfile(out_dir, session + "_50ms_ROC_AUC_SWsweep.mat");
fig_roc_path = fullfile(out_dir, session + "_50ms_ROC_family.png");
fig_auc_path = fullfile(out_dir, session + "_50ms_AUC_vs_SWz.png");

% ---- segmented detection ----
N_SEGMENTS = 1;                  % keep 1 for entire segment
%% ==============================================


%% ---------- Load LFP & time from Segment struct ----------
S_seg = load(lfp_mat_path);

if ~isfield(S_seg, "Segment")
    error("Segment_Voltage_Time_Window.mat must contain a struct named 'Segment'.");
end

Segment = S_seg.Segment;

if ~isfield(Segment, "voltage") || ~isfield(Segment, "time")
    error("Segment struct must contain fields 'voltage' and 'time'.");
end

% voltage (assumed µV or arbitrary units; detector is z-based anyway)
lfp_uV = double(Segment.voltage(:));

% Segment.time is in **ms**
time_ms = double(Segment.time(:));

T = numel(lfp_uV);
if numel(time_ms) ~= T
    error("Lengths of Segment.voltage (%d) and Segment.time (%d) do not match.", ...
          T, numel(time_ms));
end
if T < 2
    error("Time vector too short.");
end

% Infer Fs from time in ms → Hz
dt_ms = median(diff(time_ms));   % ms/sample
Fs    = round(1000 / dt_ms);     % Hz
time_s = time_ms / 1000;         % seconds version (for GT & eval)

if ~isfinite(Fs) || Fs <= 0
    error("Could not infer a valid sampling rate from Segment.time (ms). dt_ms=%.6f", dt_ms);
end
fprintf("Fs = %d Hz (dt ≈ %.3f ms)\n", Fs, dt_ms);


%% ---------- Load GT from Human_GT_Overlap.mat ----------
Ld = load(gt_mat_path);

% Try common variable names, then fall back to first field
if isfield(Ld, "Human_GT_Overlap")
    GT = Ld.Human_GT_Overlap;
elseif isfield(Ld, "S_overlap")
    GT = Ld.S_overlap;
else
    fns = fieldnames(Ld);
    if isempty(fns)
        error("Human_GT_Overlap.mat appears empty or malformed.");
    end
    GT = Ld.(fns{1});
    warning("Using GT struct '%s' from Human_GT_Overlap.mat.", fns{1});
end

if ~isfield(GT, "intervals_idx")
    error("GT struct must contain field 'intervals_idx' [Nx2] of sample indices.");
end

gt_idx = GT.intervals_idx;   % [N x 2] start/end indices in samples

% Convert GT intervals to start/end times (seconds) using Segment.time
gt_start_s = time_s(gt_idx(:,1));
gt_end_s   = time_s(gt_idx(:,2));

% For now: treat all overlap events as 'real' events; no 'fake' class here
gt_real_s = gt_start_s(:);
gt_fake_s = [];              % no fake events in this dataset

fprintf("[INFO] GT loaded from Human_GT_Overlap: %d real events, %d fake events\n", ...
        numel(gt_real_s), numel(gt_fake_s));


%% ---------- ONE-TIME bandpass → Hilbert → power → Kaiser smoothing ----------
fprintf("[PRECOMPUTE] Bandpass + Hilbert + smoothing (once)...\n");
nyq = Fs/2;

% Same bands/orders as zscore-only detector
ripple_band = [100 250]; ripple_order = 4;
sw_band     = [1 10];    sw_order     = 1;

[br, ar] = butter(ripple_order, ripple_band/nyq, 'bandpass');
[bs, as] = butter(sw_order,     sw_band/nyq,     'bandpass');

% Bandpass full signal
ripple_filteredVoltage = filtfilt(br, ar, lfp_uV);
filteredVoltage_sw     = filtfilt(bs, as, lfp_uV);

% Hilbert envelopes and power
rip_env = abs(hilbert(ripple_filteredVoltage));
sw_env  = abs(hilbert(filteredVoltage_sw));
rip_pow = rip_env.^2;
sw_pow  = sw_env.^2;

% Kaiser smoothing (identical to your detector)
filter_order = 64;
Nw = 2*filter_order + 1;
beta = local_kaiser_beta(40);      % ~40 dB
w = kaiser(Nw, beta);
w = w / sum(w);

rip_pow_sm = filtfilt(w, 1, rip_pow);
sw_pow_sm  = filtfilt(w, 1, sw_pow);

fprintf("[PRECOMPUTE] Done.\n");


%% ---------- Prepare segmentation (indices) ----------
N = numel(lfp_uV);
edges = round(linspace(1, N+1, N_SEGMENTS+1));  % segment k: [edges(k), edges(k+1)-1]
seg_ranges = [edges(1:end-1).', edges(2:end).'-1];


%% ---------- ROC/AUC sweep (segment-wise thresholds) ----------
n_sw   = numel(SW_ZS);
n_rip  = numel(RIPPLE_ZS);
TPR    = zeros(n_sw, n_rip); % sensitivity
FPR    = zeros(n_sw, n_rip); % 1 - specificity
AUC    = zeros(n_sw, 1);

tic;
for i = 1:n_sw
    sw_z = SW_ZS(i);

    for j = 1:n_rip
        rip_z = RIPPLE_ZS(j);

        % ---- Build masks by thresholding per segment and OR them ----
        rip_mask_all = false(N,1);
        sw_mask_all  = false(N,1);

        for s = 1:N_SEGMENTS
            i1 = seg_ranges(s,1);
            i2 = seg_ranges(s,2);

            rs = rip_pow_sm(i1:i2);
            ss = sw_pow_sm(i1:i2);

            % segment-specific stds
            rip_std_seg = std(rs);
            sw_std_seg  = std(ss);

            rip_thr_seg = rip_z * rip_std_seg;
            sw_thr_seg  = sw_z  * sw_std_seg;

            % apply per-segment thresholds, fill into global masks
            rip_mask_all(i1:i2) = rip_mask_all(i1:i2) | (rs > rip_thr_seg);
            sw_mask_all(i1:i2)  = sw_mask_all(i1:i2)  | (ss > sw_thr_seg);
        end

        % Convert masks to intervals
        significantRipplesIndices = local_mask_to_intervals(rip_mask_all);
        SW_indices                = local_mask_to_intervals(sw_mask_all);

        %% Strict overlap intersection (no merging; no padding)
        overlap_SW_ripple_Indices = local_overlap_intersections( ...
            significantRipplesIndices, SW_indices, N, 0);
        
        % ------------------------------------------
        % Remove detections shorter than 15 ms
        % ------------------------------------------
        min_dur_ms = 15;
        if ~isempty(overlap_SW_ripple_Indices)
            interval_durations_ms = time_ms(overlap_SW_ripple_Indices(:,2)) - ...
                                    time_ms(overlap_SW_ripple_Indices(:,1));
            keep_mask = interval_durations_ms >= min_dur_ms;
            overlap_SW_ripple_Indices = overlap_SW_ripple_Indices(keep_mask, :);
        end
        % ------------------------------------------
        
        % Convert detection intervals (sample idx) to seconds
        if ~isempty(overlap_SW_ripple_Indices)
            det_intervals_s = [time_ms(overlap_SW_ripple_Indices(:,1))/1000, ...
                               time_ms(overlap_SW_ripple_Indices(:,2))/1000];
        else
            det_intervals_s = [];
        end

        % --- Evaluate using GT start times ± tol against detection intervals ---
        [sens, spec] = eval_sens_spec_from_intervals(det_intervals_s, gt_real_s, time_s, tol_s);
        TPR(i,j) = sens;
        FPR(i,j) = 1 - spec;
    end

    % --- AUC over the ripple-z sweep for this SW z (pchip smoothed) ---
    [fpr_row, idx] = sort(FPR(i,:));
    tpr_row        = TPR(i,idx);
    [~, ~, auc_val] = smooth_roc_and_auc(fpr_row, tpr_row);
    AUC(i) = auc_val;

    fprintf("[SW %2d/%2d] SW z=%.2f | AUC=%.3f | TPR=%s | FPR=%s\n", ...
        i, n_sw, sw_z, AUC(i), ...
        strtrim(sprintf('%0.3f,', TPR(i,:))), ...
        strtrim(sprintf('%0.3f,', FPR(i,:))));
end
toc;


%% ---------- Save ----------
save(roc_mat_path, ...
    "RIPPLE_ZS", "SW_ZS", "TPR", "FPR", "AUC", "tol_ms", "Fs", "N_SEGMENTS", ...
    "-v7");
fprintf("Saved results to %s\n", roc_mat_path);


%% ---------- Plot 1: ROC family (few SW z) ----------
figure('Color','w','Position',[100 100 640 640]); hold on; grid on; box on;
sw_show_idx = unique(round(linspace(1, n_sw, min(5,n_sw))));
colors = lines(numel(sw_show_idx));
legend_entries = cell(1,numel(sw_show_idx));

for k = 1:numel(sw_show_idx)
    i = sw_show_idx(k);
    [fpr_row, idx] = sort(FPR(i,:));
    tpr_row        = TPR(i,idx);
    [f_smooth, t_smooth, auc_val, fpru, tpru] = smooth_roc_and_auc(fpr_row, tpr_row);
    plot(f_smooth, t_smooth, 'LineWidth', 2, 'Color', colors(k,:));
    plot(fpru, tpru, 'o', 'Color', colors(k,:), 'MarkerFaceColor', colors(k,:));
    legend_entries{k} = sprintf('SW z=%.2f, AUC=%.3f', SW_ZS(i), auc_val);
end
plot([0 1],[0 1],'k--','LineWidth',1);
xlabel('False Positive Rate (1 - Specificity)'); ylabel('True Positive Rate (Sensitivity)');
title(sprintf('ROC vs Ripple z  (tol = \\pm%d ms)', tol_ms));
legend(legend_entries, 'Location','southeast');
xlim([0 1]); ylim([0 1]);
saveas(gcf, fig_roc_path);

%% ---------- Plot 2: AUC vs SW z ----------
figure('Color','w','Position',[760 100 640 480]); hold on; grid on; box on;
plot(SW_ZS, AUC, 'o-', 'LineWidth', 2, 'MarkerSize', 6);
xlabel('SW z-threshold'); ylabel('AUC (ROC over Ripple z)');
title('AUC vs SW z-threshold (segment-wise thresholds)');
xlim([min(SW_ZS) max(SW_ZS)]); ylim([0 1]);
saveas(gcf, fig_auc_path);

fprintf("Saved ROC family: %s\n", fig_roc_path);
fprintf("Saved AUC curve:  %s\n", fig_auc_path);


%% =================== HELPERS ===================
function [sens, spec, counts] = eval_sens_spec_from_intervals(det_intervals_s, gt_real_s, time_s, tol_s)
% det_intervals_s: [Kx2] detection intervals in seconds (start,end)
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

    %% ----- 1. Event-based sensitivity (same logic as before) -----
    hit_real = match_times_to_intervals(gt_real_s, det_intervals_s, tol_s);

    TP = sum(hit_real);
    FN = numel(hit_real) - TP;

    sens = TP / max(TP + FN, 1);


    %% ----- 2. Sample-based specificity using time_s -----
    T = numel(time_s);

    % --- positive samples: within ±tol_s of any GT start time ---
    pos_mask = false(T,1);
    for k = 1:numel(gt_real_s)
        t0 = gt_real_s(k);
        pos_mask = pos_mask | (time_s >= t0 - tol_s & time_s <= t0 + tol_s);
    end
    neg_mask = ~pos_mask;

    % --- detection mask: union of all detection intervals ---
    det_mask = false(T,1);
    if ~isempty(det_intervals_s)
        for k = 1:size(det_intervals_s,1)
            ds = det_intervals_s(k,1);
            de = det_intervals_s(k,2);
            det_mask = det_mask | (time_s >= ds & time_s <= de);
        end
    end

    % FP/TN on *negative* samples only
    FP_samples = sum(det_mask & neg_mask);
    TN_samples = sum(~det_mask & neg_mask);

    spec = TN_samples / max(TN_samples + FP_samples, 1);

    if nargout > 2
        counts = struct( ...
            'TP', TP, ...
            'FN', FN, ...
            'FP_samples', FP_samples, ...
            'TN_samples', TN_samples);
    end
end


function hit = match_times_to_intervals(gt_times_s, det_intervals_s, tol_s)
    n = numel(gt_times_s);
    hit = false(n,1);
    if isempty(det_intervals_s) || n==0, return; end
    % Expand detection intervals by ±tol_s
    D = [det_intervals_s(:,1)-tol_s, det_intervals_s(:,2)+tol_s];
    for i=1:n
        t = gt_times_s(i);
        hit(i) = any( (t >= D(:,1)) & (t <= D(:,2)) );
    end
end

function [f, t, auc, fpru, tpru] = smooth_roc_and_auc(fpr_row, tpr_row)
% Collapse duplicate FPRs (keep max TPR), augment ends, then pchip + AUC.
    fpr_row = fpr_row(:);
    tpr_row = tpr_row(:);

    % 1) Sort by FPR
    [fpr_row, sidx] = sort(fpr_row, 'ascend');
    tpr_row = tpr_row(sidx);

    % 2) Collapse duplicates by taking max TPR at each unique FPR
    [fpru, ~, ic] = unique(fpr_row, 'stable');
    tpru = zeros(size(fpru));
    for kk = 1:numel(fpru)
        tpru(kk) = max(tpr_row(ic == kk));
    end

    % 3) Augment with (0,0) and (1,1); remove any duplicates again
    fpr_aug = [0; fpru; 1];
    tpr_aug = [0; tpru; 1];
    [fpr_aug, ia] = unique(fpr_aug, 'stable');
    tpr_aug = tpr_aug(ia);

    % 4) Guard for degenerate cases
    if numel(fpr_aug) < 2
        f = [0 1];
        t = [0 1];
        auc = 0.5;
        return;
    end

    % 5) Smooth with pchip and clip to [0,1]
    f = linspace(0,1,1001);
    t = pchip(fpr_aug, tpr_aug, f);
    t = max(min(t,1),0);

    % 6) AUC
    auc = trapz(f, t);
end

function intervals = local_mask_to_intervals(mask)
% Convert logical mask to [start, end] sample indices; no merging
    if isempty(mask), intervals = []; return; end
    mask = mask(:);
    d = diff([false; mask; false]);
    starts = find(d == 1);
    ends   = find(d == -1) - 1;
    intervals = [starts ends];
end

function overlap_SW_ripple_Indices = local_overlap_intersections(R, S, N, overlap_pad_samples)
% Strict interval intersections (no merging), optional sample padding
% R, S: [k x 2] intervals; N is signal length; pad is integer samples
    overlap_SW_ripple_Indices = [];
    if isempty(R) || isempty(S), return; end

    if overlap_pad_samples > 0
        R = [max(1, R(:,1)-overlap_pad_samples), min(N, R(:,2)+overlap_pad_samples)];
        S = [max(1, S(:,1)-overlap_pad_samples), min(N, S(:,2)+overlap_pad_samples)];
    end

    % Brute-force (fast enough for typical counts)
    for i = 1:size(R,1)
        r1 = R(i,1); r2 = R(i,2);
        for j = 1:size(S,1)
            s1 = S(j,1); s2 = S(j,2);
            ov_start = max(r1, s1);
            ov_end   = min(r2, s2);
            if ov_start <= ov_end
                overlap_SW_ripple_Indices = [overlap_SW_ripple_Indices; ov_start, ov_end]; %#ok<AGROW>
            end
        end
    end
end

function beta = local_kaiser_beta(A)
% Kaiser beta from attenuation A (dB)
    if A > 50
        beta = 0.1102*(A - 8.7);
    elseif A >= 21
        beta = 0.5842*(A - 21)^0.4 + 0.07886*(A - 21);
    else
        beta = 0;
    end
end
