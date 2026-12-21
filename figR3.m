clc; clear; close all;

dt = 0.01;
t_end = 30;
tb = dt:dt:t_end;
Ta = numel(-5:dt:0);
T = Ta + numel(tb);
n = 18;

p = lfc_params();
[A, B1, B2, B3, Fbar] = lfc_matrices(p);

K1_nom = [0.2318, 0.0007];
K2_nom = [0.2213, 0.0041];
K3_nom = [0.2154, -0.0004];
H1 = 0.05; H2 = 0.05; H3 = 0.05;
E1 = 0.01; E2 = 0.01; E3 = 0.01;
X0 = [0.02; -0.01; 0.01; -0.01; 0; 0;
      -0.02; 0.01; -0.01; 0.01; 0; 0;
       0.015; -0.01; 0.01; -0.01; 0; 0];

attack_windows_area1 = [3.0, 4.5;
                        8.0, 10.0;
                        21.5, 23.5];
attack_windows_area2 = [5.0, 6.5;
                        13.5, 15.5;
                        24.5, 26.5];
attack_windows_area3 = [6.6, 8.0;
                        11.0, 13.0;
                        18.5, 20.5];
analysis_window = [0, 27.5];
attack_color = [1.00 0.68 0.22];
attack_color_area2 = [0.30 0.75 0.90];
attack_color_area3 = [0.70 0.55 0.85];
attack_alpha = 0.16;

purple = [0.50 0.00 0.50];
blue = [0.10 0.35 0.80];
green = [0.00 0.60 0.00];
red = [0.85 0.20 0.10];
orange = [0.95 0.45 0.05];

gain_cases = {
    'Nominal K',        [1.00, 1.00], [1.00, 1.00], [1.00, 1.00], false;
    '+40% K channels',  [1.40, 1.40], [1.40, 1.40], [1.40, 1.40], false;
    '-40% K channels',  [0.60, 0.60], [0.60, 0.60], [0.60, 0.60], false;
    'Mixed K errors',   [1.45, 0.55], [0.55, 1.45], [1.45, 0.55], false;
    'Non-fragile perturbation',[1.00, 1.00], [1.00, 1.00], [1.00, 1.00], true
};
gain_labels_latex = {'Nominal $K$', '$+40\%$ $K$ channels', '$-40\%$ $K$ channels', ...
    'Mixed $K$ errors', '$\mathrm{Non\!-\!fragile}\ \Delta K_i$'};
case_colors = [purple; blue; green; red; orange];
nonfragile_perturb = struct( ...
    'enabled', false, ...
    'H1', H1, ...
    'H2', H2, ...
    'H3', H3, ...
    'E1', E1*[1, 1], ...
    'E2', E2*[1, 1], ...
    'E3', E3*[1, 1], ...
    'F1', @(time) sin(0.7*time), ...
    'F2', @(time) cos(0.6*time + pi/5), ...
    'F3', @(time) sin(0.5*time + pi/3));

tau1_nom = @(time) 0.20 + 0.10*sin(time);
tau2_nom = @(time) 0.03 + 0.01*cos(time);
tau3_nom = @(time) 0.10 + 0.05*sin(time);

X_gain = cell(size(gain_cases,1),1);
ACE_gain = cell(size(gain_cases,1),1);
metrics_gain = zeros(size(gain_cases,1),6);
post_residual_gain = zeros(size(gain_cases,1),3);

for i = 1:size(gain_cases,1)
    K1 = K1_nom .* gain_cases{i,2};
    K2 = K2_nom .* gain_cases{i,3};
    K3 = K3_nom .* gain_cases{i,4};
    perturb_cfg = nonfragile_perturb;
    perturb_cfg.enabled = gain_cases{i,5};
    [X_gain{i}, ACE_gain{i}, ACEa_gain] = run_case(A, B1, B2, B3, Fbar, K1, K2, K3, X0, n, Ta, T, dt, ...
        tau1_nom, tau2_nom, tau3_nom, p, 3.0, 0.03, [1.0, 2.0], attack_windows_area1, attack_windows_area2, attack_windows_area3, perturb_cfg);

    f1 = X_gain{i}(1, Ta+1:end);
    f2 = X_gain{i}(7, Ta+1:end);
    f3 = X_gain{i}(13, Ta+1:end);
    ace1 = ACE_gain{i}(1,:);
    ace2 = ACE_gain{i}(2,:);
    ace3 = ACE_gain{i}(3,:);
    recovery_idx1 = recoveryIndex(tb, attack_windows_area1, 2.5);
    recovery_idx2 = recoveryIndex(tb, attack_windows_area2, 2.5);
    recovery_idx3 = recoveryIndex(tb, attack_windows_area3, 2.5);
    metrics_gain(i,:) = [trapz(tb, abs(f1)), trapz(tb, abs(f2)), trapz(tb, abs(f3)), ...
                         trapz(tb, abs(ace1)), trapz(tb, abs(ace2)), trapz(tb, abs(ace3))];
    post_residual_gain(i,1) = trapz(tb(recovery_idx1), abs(ace1(recovery_idx1)));
    post_residual_gain(i,2) = trapz(tb(recovery_idx2), abs(ace2(recovery_idx2)));
    post_residual_gain(i,3) = trapz(tb(recovery_idx3), abs(ace3(recovery_idx3)));
end

fprintf('\nNon-fragile gain-perturbation indexes\n');
fprintf('Case                 IAE(df1)     IAE(df2)     IAE(df3)     IAE(ACE1)   IAE(ACE2)   IAE(ACE3)\n');
for i = 1:size(gain_cases,1)
    fprintf('%-20s %.6g   %.6g   %.6g   %.6g   %.6g   %.6g\n', gain_cases{i,1}, ...
        metrics_gain(i,1), metrics_gain(i,2), metrics_gain(i,3), metrics_gain(i,4), metrics_gain(i,5), metrics_gain(i,6));
end

fig1 = figure('Color', 'w', 'Position', [120, 60, 1050, 1000]);

ax1 = subplot(3,1,1);
ax2 = subplot(3,1,2);
ax3 = subplot(3,1,3);

hold(ax1, 'on');
for i = 1:size(gain_cases,1)
    plot(ax1, tb, ACE_gain{i}(1,:), 'Color', case_colors(i,:), 'LineWidth', 1.75);
end
yline(ax1, 0, 'k:', 'HandleVisibility', 'off');
grid(ax1, 'on'); box(ax1, 'on'); xlim(ax1, analysis_window);
local_idx = tb >= analysis_window(1) & tb <= analysis_window(2);
local_vals = [];
for i = 1:size(gain_cases,1)
    local_vals = [local_vals, ACE_gain{i}(1,local_idx)]; %#ok<AGROW>
end
local_pad = max(1e-4, 0.18*(max(local_vals)-min(local_vals)));
ylim(ax1, [min(local_vals)-local_pad, max(local_vals)+local_pad]);
shadeAttackWindows(ax1, attack_windows_area1, attack_color, attack_alpha);
addLocalZoomInset(ax1, tb, ACE_gain, 1, attack_windows_area1(1,:), case_colors, attack_color, attack_alpha, getInsetPosition(ax1, 1));
addLocalZoomInset(ax1, tb, ACE_gain, 1, attack_windows_area1(2,:), case_colors, attack_color, attack_alpha, getInsetPosition(ax1, 2));
addLocalZoomInset(ax1, tb, ACE_gain, 1, attack_windows_area1(3,:), case_colors, attack_color, attack_alpha, getInsetPosition(ax1, 3));
set(ax1, 'FontName', 'Times New Roman', 'FontSize', 12, 'TickLabelInterpreter', 'latex');
xlabel(ax1, 'Time (s)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
ylabel(ax1, '$ACE_1(t)$ (p.u.)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
addResponseNote(ax1, [0.67, 0.18], {'Area 1 ACE response', ...
    'Local views highlight', ...
    'small transient deviations'}, attack_color);


hold(ax2, 'on');
for i = 1:size(gain_cases,1)
    plot(ax2, tb, ACE_gain{i}(2,:), 'Color', case_colors(i,:), 'LineWidth', 1.75);
end
yline(ax2, 0, 'k:', 'HandleVisibility', 'off');
grid(ax2, 'on'); box(ax2, 'on'); xlim(ax2, analysis_window);
local_vals = [];
for i = 1:size(gain_cases,1)
    local_vals = [local_vals, ACE_gain{i}(2,local_idx)]; %#ok<AGROW>
end
local_pad = max(1e-4, 0.18*(max(local_vals)-min(local_vals)));
ylim(ax2, [min(local_vals)-local_pad, max(local_vals)+local_pad]);
shadeAttackWindows(ax2, attack_windows_area2, attack_color_area2, attack_alpha);
addLocalZoomInset(ax2, tb, ACE_gain, 2, attack_windows_area2(1,:), case_colors, attack_color_area2, attack_alpha, getInsetPosition(ax2, 1));
addLocalZoomInset(ax2, tb, ACE_gain, 2, attack_windows_area2(2,:), case_colors, attack_color_area2, attack_alpha, getInsetPosition(ax2, 2));
addLocalZoomInset(ax2, tb, ACE_gain, 2, attack_windows_area2(3,:), case_colors, attack_color_area2, attack_alpha, getInsetPosition(ax2, 3));
set(ax2, 'FontName', 'Times New Roman', 'FontSize', 12, 'TickLabelInterpreter', 'latex');
xlabel(ax2, 'Time (s)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
ylabel(ax2, '$ACE_2(t)$ (p.u.)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
addResponseNote(ax2, [0.67, 0.18], {'Area 2 ACE response', ...
    'Asynchronous attacks are', ...
    'reduced after removal'}, attack_color_area2);


hold(ax3, 'on');
for i = 1:size(gain_cases,1)
    plot(ax3, tb, ACE_gain{i}(3,:), 'Color', case_colors(i,:), 'LineWidth', 1.75);
end
yline(ax3, 0, 'k:', 'HandleVisibility', 'off');
grid(ax3, 'on'); box(ax3, 'on'); xlim(ax3, analysis_window);
local_vals = [];
for i = 1:size(gain_cases,1)
    local_vals = [local_vals, ACE_gain{i}(3,local_idx)]; %#ok<AGROW>
end
local_pad = max(1e-4, 0.18*(max(local_vals)-min(local_vals)));
ylim(ax3, [min(local_vals)-local_pad, max(local_vals)+local_pad]);
shadeAttackWindows(ax3, attack_windows_area3, attack_color_area3, attack_alpha);
addLocalZoomInset(ax3, tb, ACE_gain, 3, attack_windows_area3(1,:), case_colors, attack_color_area3, attack_alpha, getInsetPosition(ax3, 1));
addLocalZoomInset(ax3, tb, ACE_gain, 3, attack_windows_area3(2,:), case_colors, attack_color_area3, attack_alpha, getInsetPosition(ax3, 2));
addLocalZoomInset(ax3, tb, ACE_gain, 3, attack_windows_area3(3,:), case_colors, attack_color_area3, attack_alpha, getInsetPosition(ax3, 3));
set(ax3, 'FontName', 'Times New Roman', 'FontSize', 12, 'TickLabelInterpreter', 'latex');
xlabel(ax3, 'Time (s)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
ylabel(ax3, '$ACE_3(t)$ (p.u.)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
addResponseNote(ax3, [0.67, 0.18], {'Area 3 ACE response', ...
    'Local views highlight', ...
    'transient response variations'}, attack_color_area3);
lgd_ace = legend(ax3, gain_labels_latex, ...
    'Orientation', 'horizontal', ...
    'Location', 'southoutside', ...
    'FontName', 'Times New Roman', ...
    'Interpreter', 'latex');
lgd_ace.NumColumns = 5;
drawnow;
set(lgd_ace, 'Units', 'normalized');
lgd_ace_pos = get(lgd_ace, 'Position');
lgd_ace_pos(1) = 0.5 - lgd_ace_pos(3)/2;
lgd_ace_pos(2) = 0.025;
set(lgd_ace, 'Position', lgd_ace_pos);

exportgraphics(fig1, 'three_area_multi_attack_ace_check.png', 'Resolution', 300);

freq_gain = cell(size(gain_cases,1),1);
for i = 1:size(gain_cases,1)
    freq_gain{i} = [X_gain{i}(1,Ta+1:end); X_gain{i}(7,Ta+1:end); X_gain{i}(13,Ta+1:end)];
end

figF = figure('Color', 'w', 'Position', [140, 60, 1050, 1000]);

axf1 = subplot(3,1,1);
axf2 = subplot(3,1,2);
axf3 = subplot(3,1,3);

hold(axf1, 'on');
for i = 1:size(gain_cases,1)
    plot(axf1, tb, freq_gain{i}(1,:), 'Color', case_colors(i,:), 'LineWidth', 1.75);
end
yline(axf1, 0, 'k:', 'HandleVisibility', 'off');
grid(axf1, 'on'); box(axf1, 'on'); xlim(axf1, analysis_window);
local_vals = [];
for i = 1:size(gain_cases,1)
    local_vals = [local_vals, freq_gain{i}(1,local_idx)]; %#ok<AGROW>
end
local_pad = max(1e-5, 0.18*(max(local_vals)-min(local_vals)));
ylim(axf1, [min(local_vals)-local_pad, max(local_vals)+local_pad]);
shadeAttackWindows(axf1, attack_windows_area1, attack_color, attack_alpha);
addLocalZoomInset(axf1, tb, freq_gain, 1, attack_windows_area1(1,:), case_colors, attack_color, attack_alpha, getInsetPosition(axf1, 1));
addLocalZoomInset(axf1, tb, freq_gain, 1, attack_windows_area1(2,:), case_colors, attack_color, attack_alpha, getInsetPosition(axf1, 2));
addLocalZoomInset(axf1, tb, freq_gain, 1, attack_windows_area1(3,:), case_colors, attack_color, attack_alpha, getInsetPosition(axf1, 3));
set(axf1, 'FontName', 'Times New Roman', 'FontSize', 12, 'TickLabelInterpreter', 'latex');
xlabel(axf1, 'Time (s)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
ylabel(axf1, '$\Delta f_1(t)$ (Hz)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
addResponseNote(axf1, [0.67, 0.18], {'Area 1 frequency', ...
    'Gain perturbations cause', ...
    'limited response changes'}, attack_color);


hold(axf2, 'on');
for i = 1:size(gain_cases,1)
    plot(axf2, tb, freq_gain{i}(2,:), 'Color', case_colors(i,:), 'LineWidth', 1.75);
end
yline(axf2, 0, 'k:', 'HandleVisibility', 'off');
grid(axf2, 'on'); box(axf2, 'on'); xlim(axf2, analysis_window);
local_vals = [];
for i = 1:size(gain_cases,1)
    local_vals = [local_vals, freq_gain{i}(2,local_idx)]; %#ok<AGROW>
end
local_pad = max(1e-5, 0.18*(max(local_vals)-min(local_vals)));
ylim(axf2, [min(local_vals)-local_pad, max(local_vals)+local_pad]);
shadeAttackWindows(axf2, attack_windows_area2, attack_color_area2, attack_alpha);
addLocalZoomInset(axf2, tb, freq_gain, 2, attack_windows_area2(1,:), case_colors, attack_color_area2, attack_alpha, getInsetPosition(axf2, 1));
addLocalZoomInset(axf2, tb, freq_gain, 2, attack_windows_area2(2,:), case_colors, attack_color_area2, attack_alpha, getInsetPosition(axf2, 2));
addLocalZoomInset(axf2, tb, freq_gain, 2, attack_windows_area2(3,:), case_colors, attack_color_area2, attack_alpha, getInsetPosition(axf2, 3));
set(axf2, 'FontName', 'Times New Roman', 'FontSize', 12, 'TickLabelInterpreter', 'latex');
xlabel(axf2, 'Time (s)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
ylabel(axf2, '$\Delta f_2(t)$ (Hz)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
addResponseNote(axf2, [0.67, 0.18], {'Area 2 frequency', ...
    'Responses reconverge after', ...
    'each FDI attack interval'}, attack_color_area2);


hold(axf3, 'on');
for i = 1:size(gain_cases,1)
    plot(axf3, tb, freq_gain{i}(3,:), 'Color', case_colors(i,:), 'LineWidth', 1.75);
end
yline(axf3, 0, 'k:', 'HandleVisibility', 'off');
grid(axf3, 'on'); box(axf3, 'on'); xlim(axf3, analysis_window);
local_vals = [];
for i = 1:size(gain_cases,1)
    local_vals = [local_vals, freq_gain{i}(3,local_idx)]; %#ok<AGROW>
end
local_pad = max(1e-5, 0.18*(max(local_vals)-min(local_vals)));
ylim(axf3, [min(local_vals)-local_pad, max(local_vals)+local_pad]);
shadeAttackWindows(axf3, attack_windows_area3, attack_color_area3, attack_alpha);
addLocalZoomInset(axf3, tb, freq_gain, 3, attack_windows_area3(1,:), case_colors, attack_color_area3, attack_alpha, getInsetPosition(axf3, 1));
addLocalZoomInset(axf3, tb, freq_gain, 3, attack_windows_area3(2,:), case_colors, attack_color_area3, attack_alpha, getInsetPosition(axf3, 2));
addLocalZoomInset(axf3, tb, freq_gain, 3, attack_windows_area3(3,:), case_colors, attack_color_area3, attack_alpha, getInsetPosition(axf3, 3));
set(axf3, 'FontName', 'Times New Roman', 'FontSize', 12, 'TickLabelInterpreter', 'latex');
xlabel(axf3, 'Time (s)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
ylabel(axf3, '$\Delta f_3(t)$ (Hz)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
addResponseNote(axf3, [0.67, 0.18], {'Area 3 frequency', ...
    'Local views highlight', ...
    'transient frequency deviations'}, attack_color_area3);
lgd_freq = legend(axf3, gain_labels_latex, ...
    'Orientation', 'horizontal', ...
    'Location', 'southoutside', ...
    'FontName', 'Times New Roman', ...
    'Interpreter', 'latex');
lgd_freq.NumColumns = 5;
drawnow;
set(lgd_freq, 'Units', 'normalized');
lgd_freq_pos = get(lgd_freq, 'Position');
lgd_freq_pos(1) = 0.5 - lgd_freq_pos(3)/2;
lgd_freq_pos(2) = 0.025;
set(lgd_freq, 'Position', lgd_freq_pos);

exportgraphics(figF, 'three_area_nonfragile_frequency_check.png', 'Resolution', 300);

figC = figure('Color', 'w', 'Position', [180, 120, 980, 480]);
ax3bar = axes(figC, 'Position', [0.11 0.18 0.84 0.75]);
gain_indexes = [metrics_gain(:,4:6), post_residual_gain(:,1:3)];
relative_gain = 100*(gain_indexes-gain_indexes(1,:))./gain_indexes(1,:);
bar(ax3bar, relative_gain(2:end,:));
yline(ax3bar, 0, 'k:', 'HandleVisibility', 'off');
grid(ax3bar, 'on'); box(ax3bar, 'on');
set(ax3bar, 'XTick', 1:numel(gain_labels_latex)-1, ...
    'XTickLabel', gain_labels_latex(2:end), ...
    'FontName', 'Times New Roman', 'FontSize', 12, ...
    'TickLabelInterpreter', 'latex');
ylabel(ax3bar, 'Change relative to nominal (\%)', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
legend(ax3bar, '$\mathrm{Total}\ \mathrm{IAE}(ACE_1)$', '$\mathrm{Total}\ \mathrm{IAE}(ACE_2)$', '$\mathrm{Total}\ \mathrm{IAE}(ACE_3)$', ...
    '$\mathrm{Recovery}\ \mathrm{IAE}(ACE_1)$', '$\mathrm{Recovery}\ \mathrm{IAE}(ACE_2)$', '$\mathrm{Recovery}\ \mathrm{IAE}(ACE_3)$', ...
    'Location', 'southoutside', 'Orientation', 'horizontal', 'NumColumns', 3, ...
    'FontName', 'Times New Roman', 'Interpreter', 'latex');

exportgraphics(fig1, 'nonfragile_gain_perturbation_check.png', 'Resolution', 300);
exportgraphics(figC, 'three_area_nonfragile_indices_check.png', 'Resolution', 300);

attack_scales = [0.5, 1.5, 2.5, 3.5, 4.5];
delay_scales = [0.5, 1.0, 1.5, 2.0, 2.5];
attack_iae_grid = zeros(numel(delay_scales), numel(attack_scales));
recovery_iae_grid = zeros(numel(delay_scales), numel(attack_scales));
attack_idx1 = windowIndex(tb, attack_windows_area1);
attack_idx2 = windowIndex(tb, attack_windows_area2);
attack_idx3 = windowIndex(tb, attack_windows_area3);
recovery_idx1 = recoveryIndex(tb, attack_windows_area1, 2.5);
recovery_idx2 = recoveryIndex(tb, attack_windows_area2, 2.5);
recovery_idx3 = recoveryIndex(tb, attack_windows_area3, 2.5);

for r = 1:numel(delay_scales)
    delay_scale = delay_scales(r);
    tau1_f = @(time) delay_scale*(0.20 + 0.10*sin(time));
    tau2_f = @(time) delay_scale*(0.03 + 0.01*cos(time));
    tau3_f = @(time) delay_scale*(0.10 + 0.05*sin(time));

    for c = 1:numel(attack_scales)
        [~, ACE_tmp, ACEa_tmp] = run_case(A, B1, B2, B3, Fbar, K1_nom, K2_nom, K3_nom, X0, n, Ta, T, dt, ...
            tau1_f, tau2_f, tau3_f, p, attack_scales(c), 0.03, [1.0, 2.0], attack_windows_area1, attack_windows_area2, attack_windows_area3);

        attack_iae_grid(r,c) = trapz(tb(attack_idx1), abs(ACEa_tmp(1,attack_idx1))) + ...
                               trapz(tb(attack_idx2), abs(ACEa_tmp(2,attack_idx2))) + ...
                               trapz(tb(attack_idx3), abs(ACEa_tmp(3,attack_idx3)));
        recovery_iae_grid(r,c) = trapz(tb(recovery_idx1), abs(ACE_tmp(1,recovery_idx1))) + ...
                                 trapz(tb(recovery_idx2), abs(ACE_tmp(2,recovery_idx2))) + ...
                                 trapz(tb(recovery_idx3), abs(ACE_tmp(3,recovery_idx3)));
    end
end

attack_iae_relative = 100*(attack_iae_grid - attack_iae_grid(1,1))/attack_iae_grid(1,1);
recovery_iae_relative = 100*(recovery_iae_grid - recovery_iae_grid(1,1))/recovery_iae_grid(1,1);

fprintf('\nCoupled FDI-delay robustness indexes: three-area attack-window IAE(ACEa)\n');
disp(array2table(attack_iae_grid, ...
    'VariableNames', compose('FDI_%.1fx', attack_scales), ...
    'RowNames', compose('Delay_%.2fx', delay_scales)));

fig2 = figure('Color', 'w', 'Position', [180, 110, 980, 420]);

ax3 = subplot(1,2,1);
imagesc(ax3, attack_scales, delay_scales, attack_iae_relative);
set(ax3, 'YDir', 'normal', 'FontName', 'Times New Roman', 'FontSize', 12);
set(ax3, 'XTick', attack_scales, 'YTick', delay_scales);
colormap(ax3, parula);
colorbar(ax3);
grid(ax3, 'on'); box(ax3, 'on');
xlabel(ax3, 'FDI intensity scale', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
ylabel(ax3, 'Regional delay scale', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
title(ax3, 'Increase of Three-Area Attack-window $\mathrm{IAE}(ACE^a)$ (\%)', ...
    'FontName', 'Times New Roman', 'FontWeight', 'normal', 'Interpreter', 'latex');
annotateHeatmap(ax3, attack_scales, delay_scales, attack_iae_relative, '%.0f');
text(ax3, 0.5, -0.18, '(a) Corrupted ACE During Attack', ...
    'Units', 'normalized', 'HorizontalAlignment', 'center', ...
    'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold');

ax4 = subplot(1,2,2);
imagesc(ax4, attack_scales, delay_scales, recovery_iae_relative);
set(ax4, 'YDir', 'normal', 'FontName', 'Times New Roman', 'FontSize', 12);
set(ax4, 'XTick', attack_scales, 'YTick', delay_scales);
colormap(ax4, parula);
colorbar(ax4);
grid(ax4, 'on'); box(ax4, 'on');
xlabel(ax4, 'FDI intensity scale', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
ylabel(ax4, 'Regional delay scale', 'FontName', 'Times New Roman', 'Interpreter', 'latex');
title(ax4, 'Increase of Three-Area Post-attack $\mathrm{IAE}(ACE)$ (\%)', ...
    'FontName', 'Times New Roman', 'FontWeight', 'normal', 'Interpreter', 'latex');
annotateHeatmap(ax4, attack_scales, delay_scales, recovery_iae_relative, '%.1f');
text(ax4, 0.5, -0.18, '(b) Recovery Burden After Attack', ...
    'Units', 'normalized', 'HorizontalAlignment', 'center', ...
    'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold');

exportgraphics(fig2, 'fdi_delay_coupling_map_check.png', 'Resolution', 300);

function p = lfc_params()
    p.M1 = 10; p.D1 = 1.0; p.R1 = 0.05; p.Tc1 = 0.30; p.Tg1 = 0.10; p.Tev1 = 0.10;
    p.beta1 = 21; p.kf1 = 1.5; p.kp1 = 1.5; p.alpha11 = 0.9; p.alpha21 = 0.1; p.kevi1 = 1.0;
    p.M2 = 12; p.D2 = 1.5; p.R2 = 0.05; p.Tc2 = 0.40; p.Tg2 = 0.17; p.Tev2 = 0.10;
    p.beta2 = 21.5; p.kf2 = 1.5; p.kp2 = 1.5; p.alpha12 = 0.9; p.alpha22 = 0.1; p.kevi2 = 1.0;
    p.M3 = 12; p.D3 = 1.8; p.R3 = 0.05; p.Tc3 = 0.35; p.Tg3 = 0.20; p.Tev3 = 0.10;
    p.beta3 = 21.8; p.kf3 = 1.5; p.kp3 = 1.5; p.alpha13 = 0.9; p.alpha23 = 0.1; p.kevi3 = 1.0;
    p.T12 = 0.1986;
    p.T13 = 0.2148;
    p.T23 = 0.1830;
    p.T21 = p.T12;
    p.T31 = p.T13;
    p.T32 = p.T23;
end

function [A, B1, B2, B3, Fbar] = lfc_matrices(p)
    Z6 = zeros(6,6);
    A11 = [-p.D1/p.M1, 1/p.M1, 0, 1/p.M1, 0, -1/p.M1;
            0, -1/p.Tc1, 1/p.Tc1, 0, 0, 0;
           -1/(p.R1*p.Tg1), 0, -1/p.Tg1, 0, 0, 0;
            0, 0, 0, -1/p.Tev1, 0, 0;
            p.beta1*p.kf1, 0, 0, 0, 0, p.kp1;
            2*pi*(p.T12+p.T13), 0, 0, 0, 0, 0];
    A22 = [-p.D2/p.M2, 1/p.M2, 0, 1/p.M2, 0, -1/p.M2;
            0, -1/p.Tc2, 1/p.Tc2, 0, 0, 0;
           -1/(p.R2*p.Tg2), 0, -1/p.Tg2, 0, 0, 0;
            0, 0, 0, -1/p.Tev2, 0, 0;
            p.beta2*p.kf2, 0, 0, 0, 0, p.kp2;
            2*pi*(p.T21+p.T23), 0, 0, 0, 0, 0];
    A33 = [-p.D3/p.M3, 1/p.M3, 0, 1/p.M3, 0, -1/p.M3;
            0, -1/p.Tc3, 1/p.Tc3, 0, 0, 0;
           -1/(p.R3*p.Tg3), 0, -1/p.Tg3, 0, 0, 0;
            0, 0, 0, -1/p.Tev3, 0, 0;
            p.beta3*p.kf3, 0, 0, 0, 0, p.kp3;
            2*pi*(p.T31+p.T32), 0, 0, 0, 0, 0];
    A12 = Z6; A12(6,1) = -2*pi*p.T12;
    A21 = Z6; A21(6,1) = -2*pi*p.T21;
    A13 = Z6; A13(6,1) = -2*pi*p.T13;
    A31 = Z6; A31(6,1) = -2*pi*p.T31;
    A23 = Z6; A23(6,1) = -2*pi*p.T23;
    A32 = Z6; A32(6,1) = -2*pi*p.T32;
    A = [A11 A12 A13; A21 A22 A23; A31 A32 A33];
    B1 = [0; 0; p.alpha11/p.Tg1; p.alpha21*p.kevi1/p.Tev1; 0; 0; zeros(12,1)];
    B2 = [zeros(6,1); 0; 0; p.alpha12/p.Tg2; p.alpha22*p.kevi2/p.Tev2; 0; 0; zeros(6,1)];
    B3 = [zeros(12,1); 0; 0; p.alpha13/p.Tg3; p.alpha23*p.kevi3/p.Tev3; 0; 0];
    Fbar = blkdiag([-1/p.M1, 0; zeros(3,2); 0, 1; 0, 0], ...
                   [-1/p.M2, 0; zeros(3,2); 0, 1; 0, 0], ...
                   [-1/p.M3, 0; zeros(3,2); 0, 1; 0, 0]);
end

function [X, ACE, ACEa] = run_case(A, B1, B2, B3, Fbar, K1, K2, K3, X0, n, Ta, T, dt, tau1_f, tau2_f, tau3_f, p, attack_scale, load_amp, load_window, attack_windows_area1, attack_windows_area2, attack_windows_area3, perturb_cfg)
    if nargin < 24 || isempty(perturb_cfg)
        perturb_cfg = struct('enabled', false);
    end

    X = zeros(n,T);
    X(:,1:Ta) = repmat(X0,1,Ta);
    ACE = zeros(3,T-Ta);
    ACEa = zeros(3,T-Ta);

    for k = Ta:T-1
        time = (k-Ta)*dt;
        idx1 = max(1, min(k, k - round(tau1_f(time)/dt)));
        idx2 = max(1, min(k, k - round(tau2_f(time)/dt)));
        idx3 = max(1, min(k, k - round(tau3_f(time)/dt)));

        [a1, a2, a3, ace1a, ace2a, ace3a] = attack_outputs(X, idx1, idx2, idx3, time, p, attack_scale, attack_windows_area1, attack_windows_area2, attack_windows_area3);

        y1 = [ace1a; X(5,idx1)];
        y2 = [ace2a; X(11,idx2)];
        y3 = [ace3a; X(17,idx3)];
        if isfield(perturb_cfg, 'enabled') && perturb_cfg.enabled
            deltaK1 = perturb_cfg.H1*perturb_cfg.F1(time)*perturb_cfg.E1;
            deltaK2 = perturb_cfg.H2*perturb_cfg.F2(time)*perturb_cfg.E2;
            deltaK3 = perturb_cfg.H3*perturb_cfg.F3(time)*perturb_cfg.E3;
        else
            deltaK1 = zeros(size(K1));
            deltaK2 = zeros(size(K2));
            deltaK3 = zeros(size(K3));
        end

        u1 = -(K1 + deltaK1)*y1;
        u2 = -(K2 + deltaK2)*y2;
        u3 = -(K3 + deltaK3)*y3;

        dist = load_amp*double(time >= load_window(1) && time <= load_window(2));
        dX = A*X(:,k) + B1*u1 + B2*u2 + B3*u3 + Fbar*[dist; a1; dist; a2; dist; a3];
        X(:,k+1) = X(:,k) + dt*dX;

        j = k-Ta+1;
        ACE(:,j) = [p.beta1*p.kf1*X(1,k)+p.kp1*X(6,k); ...
                    p.beta2*p.kf2*X(7,k)+p.kp2*X(12,k); ...
                    p.beta3*p.kf3*X(13,k)+p.kp3*X(18,k)];
        ACEa(:,j) = [ace1a; ace2a; ace3a];
    end
end

function [a1, a2, a3, ace1a, ace2a, ace3a] = attack_outputs(X, idx1, idx2, idx3, time, p, scale, attack_windows_area1, attack_windows_area2, attack_windows_area3)
    [chi1, env1, phase1] = attack_envelope(time, attack_windows_area1);
    [chi2, env2, phase2] = attack_envelope(time, attack_windows_area2);
    [chi3, env3, phase3] = attack_envelope(time, attack_windows_area3);

    df1 = scale*0.020*env1*sin(2*pi*3*phase1);
    dp1 = scale*0.090*env1*sin(2*pi*4*phase1 + pi/6);
    df2 = -scale*0.018*env2*sin(2*pi*3*phase2 + pi/5);
    dp2 = -scale*0.080*env2*sin(2*pi*4*phase2 + pi/4);
    df3 = scale*0.019*env3*sin(2*pi*3*phase3 + pi/3);
    dp3 = scale*0.085*env3*sin(2*pi*4*phase3 + pi/8);

    a1 = chi1*(p.beta1*p.kf1*0.1*X(1,idx1) + p.kp1*0.1*X(6,idx1) + ...
        p.beta1*p.kf1*df1 + p.kp1*dp1);
    a2 = chi2*(p.beta2*p.kf2*0.1*X(7,idx2) + p.kp2*0.1*X(12,idx2) + ...
        p.beta2*p.kf2*df2 + p.kp2*dp2);
    a3 = chi3*(p.beta3*p.kf3*0.1*X(13,idx3) + p.kp3*0.1*X(18,idx3) + ...
        p.beta3*p.kf3*df3 + p.kp3*dp3);

    ace1a = p.beta1*p.kf1*X(1,idx1) + p.kp1*X(6,idx1) + a1;
    ace2a = p.beta2*p.kf2*X(7,idx2) + p.kp2*X(12,idx2) + a2;
    ace3a = p.beta3*p.kf3*X(13,idx3) + p.kp3*X(18,idx3) + a3;
end

function [chi, env, phase] = attack_envelope(time, windows)
    chi = 0;
    env = 0;
    phase = 0;
    for i = 1:size(windows,1)
        t_start = windows(i,1);
        t_end = windows(i,2);
        if time >= t_start && time <= t_end
            duration = t_end - t_start;
            phase = (time - t_start)/duration;
            env = sin(pi*phase)^2;
            chi = 1;
            return;
        end
    end
end

function idx = windowIndex(t, windows)
    idx = false(size(t));
    for i = 1:size(windows,1)
        idx = idx | (t >= windows(i,1) & t <= windows(i,2));
    end
end

function idx = recoveryIndex(t, windows, horizon)
    idx = false(size(t));
    for i = 1:size(windows,1)
        idx = idx | (t > windows(i,2) & t <= windows(i,2) + horizon);
    end
end

function shadeAttackWindows(ax, windows, color, alpha_value)
    for i = 1:size(windows,1)
        shadeAttackRegion(ax, windows(i,1), windows(i,2), color, alpha_value);
    end
end

function addLocalZoomInset(parent_ax, t, ACE_cases, area_id, zoom_window, case_colors, shade_color, shade_alpha, inset_pos)
    fig = ancestor(parent_ax, 'figure');
    inset_ax = axes(fig, 'Position', inset_pos);
    hold(inset_ax, 'on');

    idx = t >= zoom_window(1) & t <= zoom_window(2);
    local_vals = [];
    for i = 1:numel(ACE_cases)
        local_vals = [local_vals, ACE_cases{i}(area_id,idx)]; %#ok<AGROW>
    end
    local_min = min(local_vals);
    local_max = max(local_vals);
    local_pad = max(1e-5, 0.18*(local_max - local_min));

    patch(inset_ax, [zoom_window(1) zoom_window(2) zoom_window(2) zoom_window(1)], ...
        [-1e9 -1e9 1e9 1e9], shade_color, ...
        'FaceAlpha', shade_alpha, ...
        'EdgeColor', 'none', ...
        'HandleVisibility', 'off');

    for i = 1:numel(ACE_cases)
        plot(inset_ax, t(idx), ACE_cases{i}(area_id,idx), ...
            'Color', case_colors(i,:), ...
            'LineWidth', 1.2);
    end

    xlim(inset_ax, zoom_window);
    ylim(inset_ax, [local_min-local_pad, local_max+local_pad]);
    yline(inset_ax, 0, 'k:', 'HandleVisibility', 'off');
    grid(inset_ax, 'on');
    box(inset_ax, 'on');
    set(inset_ax, ...
        'FontName', 'Times New Roman', ...
        'FontSize', 8, ...
        'TickLabelInterpreter', 'latex', ...
        'Layer', 'top');
    uistack(inset_ax, 'top');

    drawZoomLink(parent_ax, inset_pos, zoom_window);
end

function drawZoomLink(parent_ax, inset_pos, zoom_window)
    fig = ancestor(parent_ax, 'figure');
    parent_pos = get(parent_ax, 'Position');
    parent_xlim = xlim(parent_ax);
    parent_ylim = ylim(parent_ax);

    x_mid = mean(zoom_window);
    x_norm = (x_mid - parent_xlim(1))/(parent_xlim(2) - parent_xlim(1));
    y_norm = 0.78;
    start_pos = [parent_pos(1) + x_norm*parent_pos(3), ...
                 parent_pos(2) + y_norm*parent_pos(4)];
    end_pos = [inset_pos(1) + 0.50*inset_pos(3), ...
               inset_pos(2) + 0.05*inset_pos(4)];

    annotation(fig, 'arrow', ...
        [start_pos(1), end_pos(1)], ...
        [start_pos(2), end_pos(2)], ...
        'Color', [0.25 0.25 0.25], ...
        'LineWidth', 1.0, ...
        'HeadLength', 7, ...
        'HeadWidth', 7);

    rectangle(parent_ax, ...
        'Position', [zoom_window(1), parent_ylim(1), diff(zoom_window), parent_ylim(2)-parent_ylim(1)], ...
        'EdgeColor', [0.25 0.25 0.25], ...
        'LineStyle', '--', ...
        'LineWidth', 0.8);
end

function shadeAttackRegion(ax, t_start, t_end, color, alpha_value)
    patch(ax, [t_start t_end t_end t_start], [-1e9 -1e9 1e9 1e9], color, ...
        'FaceAlpha', alpha_value, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    uistack(findobj(ax, 'Type', 'patch'), 'bottom');
end

function addResponseNote(ax, pos, lines, accent_color)
    fig = ancestor(ax, 'figure');
    ax_pos = get(ax, 'Position');
    box_w = 0.205*ax_pos(3);
    box_h = 0.205*ax_pos(4);
    box_pos = [ax_pos(1) + pos(1)*ax_pos(3), ...
               ax_pos(2) + pos(2)*ax_pos(4), ...
               box_w, box_h];
    box_pos(1) = min(box_pos(1), ax_pos(1) + ax_pos(3) - box_w - 0.01);
    box_pos(2) = min(box_pos(2), ax_pos(2) + ax_pos(4) - box_h - 0.01);

    annotation(fig, 'textbox', box_pos, ...
        'String', lines, ...
        'FitBoxToText', 'off', ...
        'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'middle', ...
        'FontName', 'Times New Roman', ...
        'FontSize', 9.2, ...
        'Interpreter', 'none', ...
        'Color', [0.12 0.12 0.12], ...
        'BackgroundColor', lightenColor(accent_color, 0.88), ...
        'EdgeColor', accent_color, ...
        'LineWidth', 0.8, ...
        'Margin', 5);
end

function color_out = lightenColor(color_in, amount)
    color_out = color_in + amount*(1 - color_in);
    color_out = min(max(color_out, 0), 1);
end

function annotateHeatmap(ax, x_values, y_values, value_grid, format_text)
    clim = caxis(ax);
    threshold = mean(clim);
    for r = 1:numel(y_values)
        for c = 1:numel(x_values)
            if value_grid(r,c) > threshold
                text_color = 'w';
            else
                text_color = 'k';
            end
            text(ax, x_values(c), y_values(r), sprintf(format_text, value_grid(r,c)), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'FontName', 'Times New Roman', 'FontSize', 9, 'Color', text_color);
        end
    end
end

function pos = getInsetPosition(ax, j)
    p = get(ax, 'Position');
    pos = [p(1)+(0.03+(j-1)*0.32)*p(3), p(2)+0.57*p(4), 0.25*p(3), 0.36*p(4)];
end
