%% ===== Merge ROC plots: Our method + Kay + Karlsson (Concave fitted curves + AUC from fit) =====
clear; clc; close all;

% --- Base directory for Validation ---
out_dir   = string(swr_path('Validation'));

% --- Session names ---
session   = "Segment_ripplefiltered";   % Kay/Karlsson (Python) metrics on ripple-filtered segment
session1  = "HumanGT_Overlap";          % Our MATLAB sweep using Human_GT_Overlap

% --- Input MAT paths ---
ek_mat_path     = fullfile(out_dir, session  + "_EK_threshold_sens_spec_idxGT.mat");
method_mat_path = fullfile(out_dir, session1 + "_50ms_ROC_AUC_SWsweep.mat");

% --- Figure outputs (tagged with idxGT / 50ms) ---
fig1_path = fullfile(out_dir, session + "_FIG1_AllROC_Method_Kay_Karlsson_idxGT.png");
fig2_path = fullfile(out_dir, session + "_FIG2_AllROC_MethodOnly_Fitted_idxGT.png");
fig3_path = fullfile(out_dir, session + "_FIG3_ROC_SWzTarget_vs_KayKarlsson_Fitted_idxGT.png");
fig4_path = fullfile(out_dir, session + "_FIG4_AUCfit_vs_SWz_idxGT.png");

% Which SW z to use for Fig 3 (nearest will be used if exact not present)
SW_Z_TARGET = 2.0;

%% --- Palette ---
COL.ours = [0.0 0.0 0.35];          % dark blue
COL.kay  = [0.8500 0.3250 0.0980];  % orange
COL.karl = [0.4660 0.6740 0.1880];  % green

%% --- Load Kay/Karlsson (Python .mat) ---
E = load(ek_mat_path);
if isfield(E, 'kay_fpr'),      kay_fpr  = E.kay_fpr(:);             else, kay_fpr  = 1 - E.kay_specificity(:);      end
if isfield(E, 'karl_fpr'),     karl_fpr = E.karlsson_fpr(:);        else, karl_fpr = 1 - E.karlsson_specificity(:); end
kay_tpr  = E.kay_sensitivity(:);
karl_tpr = E.karlsson_sensitivity(:);
[kay_fpr,   kidx] = sort(kay_fpr,  'ascend');  kay_tpr  = kay_tpr(kidx);
[karl_fpr, kridx] = sort(karl_fpr, 'ascend');  karl_tpr = karl_tpr(kridx);

%% --- Load OUR method sweep (MATLAB .mat) ---
M = load(method_mat_path);
SW_ZS = M.SW_ZS(:);
TPR   = M.TPR;           % n_sw x n_rip
FPR   = M.FPR;           % n_sw x n_rip
if isfield(M,'RIPPLE_ZS'), RIPPLE_ZS = M.RIPPLE_ZS(:); else, RIPPLE_ZS = []; end %#ok<NASGU>
n_sw  = numel(SW_ZS);
assert(size(TPR,1)==n_sw && size(FPR,1)==n_sw, 'Mismatch in SW dimension.');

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

%% ========== FIGURE 1: Our method + Kay + Karlsson (concave fitted curves) ==========
figure('Color','w','Position',[100 100 720 720]); hold on; grid on; box on;
for i = 1:n_sw
    plot(Xgrid_cell{i}, Yfit_cell{i}, 'Color', COL.ours, 'LineWidth', 1.8);
end
h_ours = plot(NaN,NaN,'-','Color',COL.ours,'LineWidth', 2.2,...
    'DisplayName','Our method (concave fit, free at x=0)');

[x_kay_raw,  y_kay_raw]  = roc_polyline(kay_fpr,  kay_tpr);
[x_karl_raw, y_karl_raw] = roc_polyline(karl_fpr, karl_tpr);
[xg_kay,  yf_kay,  auc_kay ]  = roc_concave_fit_auc(x_kay_raw,  y_kay_raw);
[xg_karl, yf_karl, auc_karl]  = roc_concave_fit_auc(x_karl_raw, y_karl_raw);

h_kay  = plot(xg_kay,  yf_kay,  'Color', COL.kay,  'LineWidth', 2.2, ...
    'DisplayName', sprintf('Kay (AUC=%.3f)',  auc_kay));
h_karl = plot(xg_karl, yf_karl, 'Color', COL.karl, 'LineWidth', 2.2, ...
    'DisplayName', sprintf('Karlsson (AUC=%.3f)', auc_karl));

plot([0 1],[0 1],'k--','LineWidth',1,'HandleVisibility','off');
xlabel('False Positive Rate (1 - Specificity)'); 
ylabel('True Positive Rate (Sensitivity)');
title('All ROC Curves (Concave fits, forced (1,1), free at x=0)');
legend([h_ours h_kay h_karl], 'Location','southeast');
xlim([0 1]); ylim([0 1]);
exportgraphics(gcf, fig1_path, 'Resolution', 200);

%% ========== FIGURE 2: Our method only (each SW z colored), AUC from concave fit ==========
figure('Color','w','Position',[860 100 720 720]); hold on; grid on; box on;
if exist('turbo','file'), cmap = turbo(n_sw); else, cmap = parula(n_sw); end
legend_entries = strings(0);
for i = 1:n_sw
    plot(Xgrid_cell{i}, Yfit_cell{i}, 'LineWidth', 2, 'Color', cmap(i,:));
    legend_entries(end+1) = sprintf('SW z=%.2f, AUC_{fit}=%.3f', SW_ZS(i), AUC_fit(i));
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

%% ========== FIGURE 3: Chosen SW z vs Kay/Karlsson (concave fits) ==========
[~, i_near] = min(abs(SW_ZS - SW_Z_TARGET));
sw_chosen = SW_ZS(i_near);

[x_ours_raw, y_ours_raw] = roc_polyline(FPR(i_near,:), TPR(i_near,:));
[xg_ours,  yf_ours,  auc_ours]  = roc_concave_fit_auc(x_ours_raw,  y_ours_raw);

[x_kay_raw,  y_kay_raw]  = roc_polyline(kay_fpr,  kay_tpr);
[x_karl_raw, y_karl_raw] = roc_polyline(karl_fpr, karl_tpr);
[xg_kay,  yf_kay,  auc_kay ]  = roc_concave_fit_auc(x_kay_raw,  y_kay_raw);
[xg_karl, yf_karl, auc_karl]  = roc_concave_fit_auc(x_karl_raw, y_karl_raw);

fig3 = figure('Color','w','Position',[100 860 950 760]);
ax   = axes('Parent', fig3); hold(ax,'on'); grid(ax,'on'); box(ax,'on');

h_ours = plot(ax, xg_ours,  yf_ours,  'LineWidth', 2.6, 'Color', COL.ours, ...
    'DisplayName', sprintf('Our (AUC=%.3f, SW z=%.2f)', auc_ours, sw_chosen));
h_kay  = plot(ax, xg_kay,   yf_kay,   'LineWidth', 2.6, 'Color', COL.kay, ...
    'DisplayName', sprintf('Kay (AUC=%.3f)',  auc_kay));
h_karl = plot(ax, xg_karl,  yf_karl,  'LineWidth', 2.6, 'Color', COL.karl, ...
    'DisplayName', sprintf('Karlsson (AUC=%.3f)', auc_karl));

plot(ax, x_ours_raw,  y_ours_raw,  'o', 'MarkerSize', 7, ...
    'MarkerFaceColor', COL.ours, 'MarkerEdgeColor','w', 'HandleVisibility','off');
plot(ax, x_kay_raw,   y_kay_raw,   'o', 'MarkerSize', 7, ...
    'MarkerFaceColor', COL.kay,  'MarkerEdgeColor','w', 'HandleVisibility','off');
plot(ax, x_karl_raw,  y_karl_raw,  'o', 'MarkerSize', 7, ...
    'MarkerFaceColor', COL.karl, 'MarkerEdgeColor','w', 'HandleVisibility','off');

plot(ax, [0 1],[0 1],'k--','LineWidth',1,'HandleVisibility','off');
xlabel(ax, 'False Positive Rate (1 - Specificity)');
ylabel(ax, 'True Positive Rate (Sensitivity)');
title(ax, 'ROC (Concave fitted curves, forced (1,1), free at x=0)');
ylim(ax, [0 1]); xlim(ax, [0 1]);
legend(ax, [h_ours h_kay h_karl], 'Location','southeast');

exportgraphics(fig3, fig3_path, 'Resolution', 220);

%% ========== FIGURE 4: AUC (concave fit) vs SW z ==========
figure('Color','w','Position',[860 860 720 520]); hold on; grid on; box on;
plot(SW_ZS, AUC_fit, 'o-', 'LineWidth', 2, 'MarkerSize', 6, 'Color', COL.ours);
xlabel('SW z-threshold'); 
ylabel('AUC (concave fit, forced (1,1))');
title('AUC vs SW z (Concave fits with forced (1,1), free at x=0)');
xlim([min(SW_ZS) max(SW_ZS)]); ylim([0 1]);
exportgraphics(gcf, fig4_path, 'Resolution', 200);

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
% Build a **concave-down**, **non-decreasing** ROC fit over x in [0,1].
% - We **force inclusion of (1,1)**.
% - We do **not** force (0,0); the value at x = 0 is obtained by
%   linear extrapolation from the first segment of the concave envelope.
    x = x(:); 
    y = y(:);
    valid = isfinite(x) & isfinite(y);
    x = x(valid); 
    y = y(valid);

    % Clip to [0,1]
    x = max(min(x,1),0);
    y = max(min(y,1),0);

    if isempty(x)
        xg   = linspace(0,1,1001).';
        yfit = zeros(size(xg));
        auc  = 0;
        return;
    end

    % Add candidate endpoint (1,1) only
    x = [x; 1];
    y = [y; 1];

    % Sort and collapse duplicates taking max TPR at each FPR
    [xs, s] = sort(x, 'ascend');
    ys      = y(s);
    [xu, ~, ic] = unique(xs);
    yu = accumarray(ic, ys, [], @max);
    x = xu; 
    y = yu;

    % Force exact endpoint (1,1); **do not** force (0,0)
    if x(end) < 1
        x = [x; 1]; 
        y = [y; 1];
    else
        x(end) = 1; 
        y(end) = 1;
    end

    % Build upper concave envelope (slopes non-increasing)
    X = []; 
    Y = [];
    for k = 1:numel(x)
        X(end+1,1) = x(k); %#ok<AGROW>
        Y(end+1,1) = y(k); %#ok<AGROW>
        while numel(X) >= 3
            n = numel(X);
            % slopes of last two segments
            s1 = (Y(n-1) - Y(n-2)) / max(X(n-1) - X(n-2), eps);
            s2 = (Y(n)   - Y(n-1)) / max(X(n)   - X(n-1), eps);
            % For concave-down, slopes must be non-increasing: s2 <= s1
            if s2 <= s1 + 1e-12
                break;
            else
                % remove the middle point to fix convexity
                X(n-1) = [];
                Y(n-1) = [];
            end
        end
    end

    % Monotonicity cleanup: y must be non-decreasing; clip to [0,1]
    for k = 2:numel(Y)
        Y(k) = max(Y(k), Y(k-1));
    end
    Y = max(min(Y,1),0);

    % Dense grid over [0,1], with extrapolation at x=0 if needed
    xg   = linspace(0,1,1001).';
    yfit = interp1(X, Y, xg, 'linear', 'extrap');
    % Safety clamp
    yfit = max(min(yfit,1),0);

    % AUC
    auc = trapz(xg, yfit);
end
