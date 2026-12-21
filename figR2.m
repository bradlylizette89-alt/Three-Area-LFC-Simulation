
clc; clear; close all;

n = 18;

% Area 1
M_area1 = 10;
D1 = 1.0;
R1s = 0.05;
Tc1 = 0.30;
Tg1 = 0.10;
Tev1 = 0.10;
beta1 = 21;
kf1 = 1.5;
kp1 = 1.5;
alpha11 = 0.9;
alpha21 = 0.1;
kevi1 = 1.0;

% Area 2
M_area2 = 12;
D2 = 1.5;
R2s = 0.05;
Tc2 = 0.40;
Tg2 = 0.17;
Tev2 = 0.10;
beta2 = 21.5;
kf2 = 1.5;
kp2 = 1.5;
alpha12 = 0.9;
alpha22 = 0.1;
kevi2 = 1.0;

% Area 3
M_area3 = 12;
D3 = 1.8;
R3s = 0.05;
Tc3 = 0.35;
Tg3 = 0.2;
Tev3 = 0.10;
beta3 = 21.8;
kf3 = 1.5;
kp3 = 1.5;
alpha13 = 0.9;
alpha23 = 0.1;
kevi3 = 1.0;

T12 = 0.1986;
T13 = 0.2148;
T23 = 0.1830;

T21 = T12;
T31 = T13;
T32 = T23;

%% 2. 系统矩阵

Z6 = zeros(6,6);

A11 = [ -D1/M_area1, 1/M_area1, 0, 1/M_area1, 0, -1/M_area1;
         0, -1/Tc1, 1/Tc1, 0, 0, 0;
        -1/(R1s*Tg1), 0, -1/Tg1, 0, 0, 0;
         0, 0, 0, -1/Tev1, 0, 0;
         beta1*kf1, 0, 0, 0, 0, kp1;
         2*pi*(T12+T13), 0, 0, 0, 0, 0 ];

A22 = [ -D2/M_area2, 1/M_area2, 0, 1/M_area2, 0, -1/M_area2;
         0, -1/Tc2, 1/Tc2, 0, 0, 0;
        -1/(R2s*Tg2), 0, -1/Tg2, 0, 0, 0;
         0, 0, 0, -1/Tev2, 0, 0;
         beta2*kf2, 0, 0, 0, 0, kp2;
         2*pi*(T21+T23), 0, 0, 0, 0, 0 ];

A33 = [ -D3/M_area3, 1/M_area3, 0, 1/M_area3, 0, -1/M_area3;
         0, -1/Tc3, 1/Tc3, 0, 0, 0;
        -1/(R3s*Tg3), 0, -1/Tg3, 0, 0, 0;
         0, 0, 0, -1/Tev3, 0, 0;
         beta3*kf3, 0, 0, 0, 0, kp3;
         2*pi*(T31+T32), 0, 0, 0, 0, 0 ];

A12 = Z6;
A21 = Z6;
A13 = Z6;
A31 = Z6;
A23 = Z6;
A32 = Z6;

A12(6,1) = -2*pi*T12;
A21(6,1) = -2*pi*T21;

A13(6,1) = -2*pi*T13;
A31(6,1) = -2*pi*T31;

A23(6,1) = -2*pi*T23;
A32(6,1) = -2*pi*T32;

A = [A11 A12 A13;
     A21 A22 A23;
     A31 A32 A33];

B1 = [0; 0; alpha11/Tg1; alpha21*kevi1/Tev1; 0; 0; zeros(12,1)];

B2 = [zeros(6,1); 0; 0; alpha12/Tg2; alpha22*kevi2/Tev2; 0; 0; zeros(6,1)];

B3 = [zeros(12,1); 0; 0; alpha13/Tg3; alpha23*kevi3/Tev3; 0; 0];

C1 = [beta1*kf1, 0, 0, 0, 0, kp1, zeros(1,12);
      0,         0, 0, 0, 1, 0,   zeros(1,12)];

C2 = [zeros(1,6), beta2*kf2, 0, 0, 0, 0, kp2, zeros(1,6);
      zeros(1,6), 0,         0, 0, 0, 1, 0,   zeros(1,6)];

C3 = [zeros(1,12), beta3*kf3, 0, 0, 0, 0, kp3;
      zeros(1,12), 0,         0, 0, 1, 0, 0];

C = [C1; C2; C3];

% 扰动矩阵

Fbar = blkdiag([-1/M_area1, 0;
                 zeros(3,2);
                 0, 1;
                 0, 0], ...
               [-1/M_area2, 0;
                 zeros(3,2);
                 0, 1;
                 0, 0], ...
               [-1/M_area3, 0;
                 zeros(3,2);
                 0, 1;
                 0, 0]) * [eye(6) zeros(6,12)];

K1 = [0.2318, 0.0007];
K2 = [0.2213, 0.0041];
K3 = [0.2154, -0.0004];

dt = 0.01;
t_end = 40;

ta = -5:dt:0;
Ta = length(ta);
tb = dt:dt:t_end;
T = length([ta, tb]);
t = [ta, tb];

h = 0.1;

tau1_f = @(time) 0.2 + 0.1*sin(time);
tau2_f = @(time) 0.03 + 0.01*cos(time);
tau3_f = @(time) 0.1 + 0.05*sin(time);

X = zeros(n, T);

X0 = [ 0.02;
      -0.01;
       0.01;
      -0.01;
       0.00;
       0.00;
      -0.02;
       0.01;
      -0.01;
       0.01;
       0.00;
       0.00;
       0.015;
      -0.008;
       0.008;
      -0.008;
       0.00;
       0.00];

for i = 1:Ta
    X(:, i) = X0;
end
attack_windows = [3.0, 4.5;
                  8.0, 11.0;
                  25.0, 28.0];

chi_attack = @(time) attackChi(time, attack_windows);

theta_f1 = 0.1;
theta_p1 = 0.1;

theta_f2 = 0.1;
theta_p2 = 0.1;

theta_f3 = 0.1;
theta_p3 = 0.1;

df1_fun = @(time) multiAttackSignal(time, attack_windows,  0.020, 3, 0);
dp1_fun = @(time) multiAttackSignal(time, attack_windows,  0.090, 4, pi/6);

df2_fun = @(time) multiAttackSignal(time, attack_windows, -0.018, 3, pi/5);
dp2_fun = @(time) multiAttackSignal(time, attack_windows, -0.080, 4, pi/4);

df3_fun = @(time) multiAttackSignal(time, attack_windows,  0.016, 3, pi/3);
dp3_fun = @(time) multiAttackSignal(time, attack_windows,  0.075, 4, pi/3);

PL1_fun = @(time) 0.01 * double(time >= 1 && time <= 1.5);
PL2_fun = @(time) 0.01 * double(time >= 1 && time <= 1.5);
PL3_fun = @(time) 0.01 * double(time >= 1 && time <= 1.5);

U1_rec = zeros(1, length(tb));
U2_rec = zeros(1, length(tb));
U3_rec = zeros(1, length(tb));

ACE1 = zeros(1, length(tb));
ACE2 = zeros(1, length(tb));
ACE3 = zeros(1, length(tb));

ACE1_fdi = zeros(1, length(tb));
ACE2_fdi = zeros(1, length(tb));
ACE3_fdi = zeros(1, length(tb));

Ptie1 = zeros(1, length(tb));
Ptie2 = zeros(1, length(tb));
Ptie3 = zeros(1, length(tb));

Pevi1 = zeros(1, length(tb));
Pevi2 = zeros(1, length(tb));
Pevi3 = zeros(1, length(tb));

FDI1_rec = zeros(1, length(tb));
FDI2_rec = zeros(1, length(tb));
FDI3_rec = zeros(1, length(tb));

for p = Ta:T-1
    curr_t = (p - Ta) * dt;
    tau1 = tau1_f(curr_t);
    tau2 = tau2_f(curr_t);
    tau3 = tau3_f(curr_t);
    idx1 = p - round(tau1/dt);
    idx2 = p - round(tau2/dt);
    idx3 = p - round(tau3/dt);
    idx1 = max(1, min(p, idx1));
    idx2 = max(1, min(p, idx2));
    idx3 = max(1, min(p, idx3));
    dist1 = PL1_fun(curr_t);
    dist2 = PL2_fun(curr_t);
    dist3 = PL3_fun(curr_t);
    chi1 = chi_attack(curr_t);
    chi2 = chi_attack(curr_t);
    chi3 = chi_attack(curr_t);
    df1 = df1_fun(curr_t);
    dp1 = dp1_fun(curr_t);
    df2 = df2_fun(curr_t);
    dp2 = dp2_fun(curr_t);
    df3 = df3_fun(curr_t);
    dp3 = dp3_fun(curr_t);
    delta_f1_d = X(1, idx1);
    p_tie1_d = X(6, idx1);
    delta_f2_d = X(7, idx2);
    p_tie2_d = X(12, idx2);
    delta_f3_d = X(13, idx3);
    p_tie3_d = X(18, idx3);
    aACE1 = beta1*kf1*theta_f1*delta_f1_d ...
          + kp1*theta_p1*p_tie1_d ...
          + beta1*kf1*df1 + kp1*dp1;

    aACE2 = beta2*kf2*theta_f2*delta_f2_d ...
          + kp2*theta_p2*p_tie2_d ...
          + beta2*kf2*df2 + kp2*dp2;

    aACE3 = beta3*kf3*theta_f3*delta_f3_d ...
          + kp3*theta_p3*p_tie3_d ...
          + beta3*kf3*df3 + kp3*dp3;
    ACE1_a = beta1*kf1*delta_f1_d + kp1*p_tie1_d + chi1*aACE1;
    ACE2_a = beta2*kf2*delta_f2_d + kp2*p_tie2_d + chi2*aACE2;
    ACE3_a = beta3*kf3*delta_f3_d + kp3*p_tie3_d + chi3*aACE3;
    y1_fdi = [ACE1_a; X(5, idx1)];
    y2_fdi = [ACE2_a; X(11, idx2)];
    y3_fdi = [ACE3_a; X(17, idx3)];

    u1 = -K1 * y1_fdi;
    u2 = -K2 * y2_fdi;
    u3 = -K3 * y3_fdi;

    w = [dist1;
         chi1*aACE1;
         dist2;
         chi2*aACE2;
         dist3;
         chi3*aACE3;
         zeros(12,1)];

    dX = A * X(:, p) + B1 * u1 + B2 * u2 + B3 * u3 + Fbar * w;

    X(:, p+1) = X(:, p) + dt * dX;

    k = p - Ta + 1;

    U1_rec(k) = u1;
    U2_rec(k) = u2;
    U3_rec(k) = u3;

    ACE1(k) = beta1*kf1*X(1,p) + kp1*X(6,p);
    ACE2(k) = beta2*kf2*X(7,p) + kp2*X(12,p);
    ACE3(k) = beta3*kf3*X(13,p) + kp3*X(18,p);

    ACE1_fdi(k) = ACE1_a;
    ACE2_fdi(k) = ACE2_a;
    ACE3_fdi(k) = ACE3_a;

    Ptie1(k) = X(6,p);
    Ptie2(k) = X(12,p);
    Ptie3(k) = X(18,p);

    Pevi1(k) = X(4,p);
    Pevi2(k) = X(10,p);
    Pevi3(k) = X(16,p);

    FDI1_rec(k) = chi1*aACE1;
    FDI2_rec(k) = chi2*aACE2;
    FDI3_rec(k) = chi3*aACE3;

end

figure('Color', 'w', 'Position', [100, 60, 1100, 920]);

purple = [0.44 0.12 0.78];
teal   = [0.00 0.56 0.66];
orange = [0.93 0.45 0.12];
blue   = [0.08 0.33 0.78];
green  = [0.10 0.62 0.22];
magenta = [0.78 0.12 0.50];

plot_xlim = [0 32];

attack_color = [1.00 0.66 0.18];
attack_alpha = 0.20;


ax1 = subplot(2,2,1);

plot(tb, X(1, Ta+1:end), ...
    'Color', purple, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);
hold on;

plot(tb, X(7, Ta+1:end), ...
    'Color', teal, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);

plot(tb, X(13, Ta+1:end), ...
    'Color', orange, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);

yline(0, 'k:');

shadeAttackWindows(ax1, attack_windows, attack_color, attack_alpha);

grid on;
xlim(plot_xlim);

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'TickLabelInterpreter', 'latex');

xlabel('Time (s)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'latex');

ylabel('$\Delta f(t)$ (p.u.)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'latex');

legend('$\Delta f_1(t)$', '$\Delta f_2(t)$', '$\Delta f_3(t)$', ...
    'Location', 'northwest', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 12, ...
    'Interpreter', 'latex');

addAttackInsets(ax1, tb, ...
    X(1,Ta+1:end), X(7,Ta+1:end), X(13,Ta+1:end), ...
    attack_windows, purple, teal, orange, attack_color, attack_alpha);

text(ax1, 0.5, -0.22, '(a) Frequency Deviation', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'center', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 12, ...
    'FontWeight', 'bold', ...
    'Interpreter', 'tex');

ax2 = subplot(2,2,2);

plot(tb, ACE1_fdi, ...
    'Color', purple, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);
hold on;

plot(tb, ACE2_fdi, ...
    'Color', teal, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);

plot(tb, ACE3_fdi, ...
    'Color', orange, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);

yline(0, 'k:');

shadeAttackWindows(ax2, attack_windows, attack_color, attack_alpha);

grid on;
xlim(plot_xlim);

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'TickLabelInterpreter', 'latex');

xlabel('Time (s)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'latex');

ylabel('$ACE^a(t)$ (p.u.)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'latex');

legend('$ACE_1^a(t)$', '$ACE_2^a(t)$', '$ACE_3^a(t)$', ...
    'Location', 'southeast', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 12, ...
    'Interpreter', 'latex');

addAttackInsets(ax2, tb, ...
    ACE1_fdi, ACE2_fdi, ACE3_fdi, ...
    attack_windows, purple, teal, orange, attack_color, attack_alpha);

text(ax2, 0.5, -0.22, '(b) Area Control Error', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'center', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 12, ...
    'FontWeight', 'bold', ...
    'Interpreter', 'tex');

ax3 = subplot(2,2,3);

plot(tb, Ptie1, ...
    'Color', purple, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);
hold on;

plot(tb, Ptie2, ...
    'Color', orange, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);

plot(tb, Ptie3, ...
    'Color', teal, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);

yline(0, 'k:');

shadeAttackWindows(ax3, attack_windows, attack_color, attack_alpha);

grid on;
xlim(plot_xlim);

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'TickLabelInterpreter', 'latex');

xlabel('Time (s)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'latex');

ylabel('$\Delta P_{\mathrm{tie}}(t)$ (p.u.)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'latex');

legend('$\Delta P_{\mathrm{tie},1}(t)$', ...
       '$\Delta P_{\mathrm{tie},2}(t)$', ...
       '$\Delta P_{\mathrm{tie},3}(t)$', ...
    'Location', 'southwest', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 12, ...
    'Interpreter', 'latex');

addAttackInsets(ax3, tb, ...
    Ptie1, Ptie2, Ptie3, ...
    attack_windows, purple, orange, teal, attack_color, attack_alpha);

text(ax3, 0.5, -0.22, '(c) Tie-line Power Deviation', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'center', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 12, ...
    'FontWeight', 'bold', ...
    'Interpreter', 'tex');
ax4 = subplot(2,2,4);

plot(tb, Pevi1, ...
    'Color', blue, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);
hold on;

plot(tb, Pevi2, ...
    'Color', magenta, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);

plot(tb, Pevi3, ...
    'Color', green, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);

yline(0, 'k:');

shadeAttackWindows(ax4, attack_windows, attack_color, attack_alpha);

grid on;
xlim(plot_xlim);

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'TickLabelInterpreter', 'latex');

xlabel('Time (s)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'latex');

ylabel('$\Delta P_{\mathrm{ev}}(t)$ (p.u.)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'latex');

legend('$\Delta P_{\mathrm{ev}1}(t)$', ...
       '$\Delta P_{\mathrm{ev}2}(t)$', ...
       '$\Delta P_{\mathrm{ev}3}(t)$', ...
    'Location', 'southeast', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 12, ...
    'Interpreter', 'latex');

addAttackInsets(ax4, tb, ...
    Pevi1, Pevi2, Pevi3, ...
    attack_windows, blue, magenta, green, attack_color, attack_alpha);

text(ax4, 0.5, -0.22, '(d) EVA Power Deviation', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'center', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 12, ...
    'FontWeight', 'bold', ...
    'Interpreter', 'tex');

exportgraphics(gcf, 'untitled1211_three_area_multi_attack.png', 'Resolution', 300);

function chi = attackChi(time, windows)

    chi = double(any(time >= windows(:,1) & time <= windows(:,2)));

end


function value = multiAttackSignal(time, windows, amplitude, harmonic, phase_shift)

    value = 0;

    for i = 1:size(windows,1)

        t_start = windows(i,1);
        t_end = windows(i,2);

        if time >= t_start && time <= t_end

            phase = (time - t_start)/(t_end - t_start);
            envelope = sin(pi*phase)^2;

            value = amplitude * envelope * ...
                sin(2*pi*harmonic*phase + phase_shift);

            return;

        end

    end

end


function shadeAttackWindows(ax, windows, color, alpha_value)

    for i = 1:size(windows,1)

        shadeAttackRegion(ax, windows(i,1), windows(i,2), ...
            color, alpha_value);

    end

end


function shadeAttackRegion(ax, t_start, t_end, color, alpha_value)

    yl = ylim(ax);

    patch(ax, ...
        [t_start t_end t_end t_start], ...
        [yl(1) yl(1) yl(2) yl(2)], color, ...
        'FaceAlpha', alpha_value, ...
        'EdgeColor', 'none', ...
        'HandleVisibility', 'off');

    uistack(findobj(ax, 'Type', 'patch'), 'bottom');

    ylim(ax, yl);

end


function addAttackInsets(parent_ax, t, y1, y2, y3, ...
    windows, color1, color2, color3, shade_color, shade_alpha)

    parent_pos = get(parent_ax, 'Position');

    inset_width = 0.34*parent_pos(3);
    inset_height = 0.30*parent_pos(4);

    inset_pos = [parent_pos(1) + 0.57*parent_pos(3), ...
                 parent_pos(2) + 0.58*parent_pos(4), ...
                 inset_width, ...
                 inset_height];

    window_id = size(windows,1);

    addAttackInset(parent_ax, t, y1, y2, y3, ...
        windows(window_id,1), windows(window_id,2), ...
        color1, color2, color3, shade_color, 0.14, inset_pos);

end


function addAttackInset(parent_ax, t, y1, y2, y3, ...
    t_start, t_end, color1, color2, color3, ...
    shade_color, shade_alpha, inset_pos)

    inset_ax = axes('Position', inset_pos);

    hold(inset_ax, 'on');

    idx = t >= t_start & t <= t_end;

    y_local = [y1(idx), y2(idx), y3(idx)];

    y_min = min(y_local);
    y_max = max(y_local);

    if abs(y_max - y_min) < eps

        pad = max(1e-6, abs(y_max)*0.1);

    else

        pad = 0.12 * (y_max - y_min);

    end

    patch(inset_ax, ...
        [t_start t_end t_end t_start], ...
        [y_min-pad y_min-pad y_max+pad y_max+pad], ...
        shade_color, ...
        'FaceAlpha', shade_alpha, ...
        'EdgeColor', 'none', ...
        'HandleVisibility', 'off');

    plot(inset_ax, t(idx), y1(idx), ...
        'Color', color1, 'LineWidth', 1.2);

    plot(inset_ax, t(idx), y2(idx), ...
        'Color', color2, 'LineWidth', 1.2);

    plot(inset_ax, t(idx), y3(idx), ...
        'Color', color3, 'LineWidth', 1.2);

    box(inset_ax, 'on');
    grid(inset_ax, 'on');

    xlim(inset_ax, [t_start t_end]);
    ylim(inset_ax, [y_min-pad y_max+pad]);

    set(inset_ax, ...
        'FontName', 'Times New Roman', ...
        'FontSize', 7.5, ...
        'TickLabelInterpreter', 'latex', ...
        'Layer', 'top');

    uistack(inset_ax, 'top');

end
