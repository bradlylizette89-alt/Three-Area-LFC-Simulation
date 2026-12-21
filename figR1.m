
clc; clear; close all;
n = 18;
tau1 = 0.01; tau2 = 0.02; tau3 = 0.03; gamma = 10;
lamta1 = 0.3; lamta2 = 0.5; lamta3 = 0.5;
tau1max = 0.3; tau1min = 0.01;
tau2max = 0.3; tau2min = 0.01;
tau3max = 0.3; tau3min = 0.01;
Theta1 = 0.2;
Theta2 = 0.1;
Theta3 = 0.2;
invTheta1 = 1 / Theta1;
invTheta2 = 1 / Theta2;
invTheta3 = 1 / Theta3;
H1 = 0.05;
H2 = 0.05;
H3 = 0.05;
E1 = 0.01;
E2 = 0.01;
E3 = 0.01;
M_area1 = 10; D1 = 1.0; R1s = 0.05; Tc1 = 0.30; Tg1 = 0.10; Tev1 = 0.10; beta1 = 21; kf1 = 1.5; kp1 = 1.5; alpha11 = 0.9; alpha21 = 0.1; kevi1 = 1.0;

M_area2 = 12; D2 = 1.5; R2s = 0.05; Tc2 = 0.40; Tg2 = 0.17; Tev2 = 0.10; beta2 = 21.5; kf2 = 1.5; kp2 = 1.5; alpha12 = 0.9; alpha22 = 0.1; kevi2 = 1.0;

M_area3 = 12; D3 = 1.8; R3s = 0.05; Tc3 = 0.35; Tg3 = 0.2; Tev3 = 0.10; beta3 = 21.8; kf3 = 1.5; kp3 = 1.5; alpha13 = 0.9; alpha23 = 0.1; kevi3 = 1.0;

T12 = 0.1986;
T13 = 0.2148;
T23 = 0.1830;

T21 = T12;
T31 = T13;
T32 = T23;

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

A12 = Z6; A21 = Z6;
A13 = Z6; A31 = Z6;
A23 = Z6; A32 = Z6;

A12(6,1) = -2*pi*T12;
A21(6,1) = -2*pi*T21;

A13(6,1) = -2*pi*T13;
A31(6,1) = -2*pi*T31;

A23(6,1) = -2*pi*T23;
A32(6,1) = -2*pi*T23;

A = [A11 A12 A13;
     A21 A22 A23;
     A31 A32 A33];

B1 = [0;0;alpha11/Tg1; alpha21*kevi1/Tev1; 0; 0; zeros(12,1)];

B2 = [zeros(6,1); 0;0;alpha12/Tg2; alpha22*kevi2/Tev2; 0; 0; zeros(6,1)];

B3 = [zeros(12,1); 0;0;alpha13/Tg3; alpha23*kevi3/Tev3; 0; 0];

% 输出矩阵 C
C1 = [beta1*kf1, 0,0,0,0, kp1, zeros(1,12);
      0,0,0,0,1,0, zeros(1,12)];

C2 = [zeros(1,6), beta2*kf2, 0,0,0,0, kp2, zeros(1,6);
      zeros(1,6), 0,0,0,0,1,0, zeros(1,6)];

C3 = [zeros(1,12), beta3*kf3, 0,0,0,0, kp3;
      zeros(1,12), 0,0,0,0,1,0];

C = [C1; C2; C3];

Fbar = blkdiag([-1/M_area1, 0; zeros(3,2); 0, 1; 0, 0], ...
               [-1/M_area2, 0; zeros(3,2); 0, 1; 0, 0], ...
               [-1/M_area3, 0; zeros(3,2); 0, 1; 0, 0]) ...
               * [eye(6) zeros(6,12)];

K1 = [0.2318, 0.0007];
K2 = [0.2213, 0.0041];
K3 = [0.2154, -0.0004];

dt = 0.01; t_end = 20;

ta = -5:dt:0; Ta = length(ta);
tb = dt:dt:t_end; T = length([ta, tb]);
t = [ta, tb];

tau1_f = @(time) 0.2 + 0.1*sin(time);
tau2_f = @(time) 0.03 + 0.01*cos(time);
tau3_f = @(time) 0.1 + 0.05*sin(time);

X = zeros(n, T);
X0 = [ 0.18; 0; 0; 0;  0.75; 0;
      -0.18; 0; 0; 0; -0.75; 0;
       0.12; 0; 0; 0;  0.50; 0];

for i = 1:Ta
    X(:, i) = X0;
end


for p = Ta : T-1

    curr_t = (p - Ta) * dt;

    idx1 = p - round(tau1_f(curr_t)/dt);
    idx2 = p - round(tau2_f(curr_t)/dt);
    idx3 = p - round(tau3_f(curr_t)/dt);

    idx1 = max(1, min(p, idx1));
    idx2 = max(1, min(p, idx2));
    idx3 = max(1, min(p, idx3));

    dist1 = 0.01 * sin(0.5 * curr_t);
    dist2 = 0.01 * cos(0.5 * curr_t);
    dist3 = 0.01 * sin(0.5 * curr_t + pi/3);

    w = zeros(18,1);
    w(1:6) = [dist1; 0; dist2; 0; dist3; 0];

    u1 = -K1 * C1 * X(:, idx1);
    u2 = -K2 * C2 * X(:, idx2);
    u3 = -K3 * C3 * X(:, idx3);

    dX = A * X(:, p) + B1 * u1 + B2 * u2 + B3 * u3 + Fbar * w;

    X(:, p+1) = X(:, p) + dt * dX;

end


t_plot = t(Ta+1:end);

ACE1 = zeros(1, length(tb));
ACE2 = zeros(1, length(tb));
ACE3 = zeros(1, length(tb));

for k = 1:length(tb)

    ACE1(k) = C1(1,:) * X(:, Ta+k);
    ACE2(k) = C2(1,:) * X(:, Ta+k);
    ACE3(k) = C3(1,:) * X(:, Ta+k);

end

U1_rec = zeros(1, length(tb));
U2_rec = zeros(1, length(tb));
U3_rec = zeros(1, length(tb));

for k = 1:length(tb)

    curr_t = k * dt;

    idx1 = (Ta+k) - round(tau1_f(curr_t)/dt);
    idx2 = (Ta+k) - round(tau2_f(curr_t)/dt);
    idx3 = (Ta+k) - round(tau3_f(curr_t)/dt);

    idx1 = max(1, min(Ta+k, idx1));
    idx2 = max(1, min(Ta+k, idx2));
    idx3 = max(1, min(Ta+k, idx3));

    U1_rec(k) = -K1 * C1 * X(:, idx1);
    U2_rec(k) = -K2 * C2 * X(:, idx2);
    U3_rec(k) = -K3 * C3 * X(:, idx3);

end

figure('Color', 'w', 'Position', [100, 100, 1000, 500]);

purple = [0.50 0.00 0.50];
green  = [0.00 0.60 0.00];
blue   = [0.00 0.35 0.80];


subplot(1,2,1);

plot(t_plot, X(1, Ta+1:end), ...
    'Color', purple, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);
hold on;

plot(t_plot, X(7, Ta+1:end), ...
    'Color', green, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);

plot(t_plot, X(13, Ta+1:end), ...
    'Color', blue, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);

yline(0, 'k:', 'LineWidth', 1.0);
grid on;

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'TickLabelInterpreter', 'tex');

xlabel('Time (s)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'tex');

ylabel('$\Delta f(t)$ (Hz)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'latex');

legend('$\Delta f_1(t)$', '$\Delta f_2(t)$', '$\Delta f_3(t)$', ...
    'Location', 'best', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 12, ...
    'Interpreter', 'latex');

ax1 = gca;
ax1.Position = [0.08 0.25 0.40 0.65];

text(0.5, -0.18, '(a)', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 16, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'tex', ...
    'Clipping', 'off');

subplot(1,2,2);

plot(t_plot, ACE1, ...
    'Color', purple, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);
hold on;

plot(t_plot, ACE2, ...
    'Color', green, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);

plot(t_plot, ACE3, ...
    'Color', blue, ...
    'LineStyle', '-', ...
    'LineWidth', 1.8);

yline(0, 'k:', 'LineWidth', 1.0);
grid on;

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'TickLabelInterpreter', 'tex');

xlabel('Time (s)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'tex');

ylabel('$ACE(t)$ (p.u.)', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 13, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'latex');

legend('$ACE_1(t)$', '$ACE_2(t)$', '$ACE_3(t)$', ...
    'Location', 'best', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 12, ...
    'Interpreter', 'latex');

ax2 = gca;
ax2.Position = [0.57 0.25 0.40 0.65];

text(0.5, -0.18, '(b)', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 16, ...
    'FontWeight', 'normal', ...
    'Interpreter', 'tex', ...
    'Clipping', 'off');

