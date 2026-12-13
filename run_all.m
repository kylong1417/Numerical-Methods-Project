clc; clear; close all

Array = readmatrix('wing_pitch_moment_data.csv','Range', 'A2:B24');
theta = Array(:, 1);
R_meas = Array(:, 2);
theta_ref = 0.14;       %rads
u = theta./theta_ref;
p0 = [1.7, 0.5, 2.3];                 % Starting guess for [A, B, D]
model = @(p) p(1)*u + p(2)*sinh(p(3)*u);
obj = @(q) sum((R_meas - model(exp(q))).^2);
[q_fit, SSE] = fminsearch(obj, log(p0));
p_fit = exp(q_fit);  

dR_analytical = @(th) (p_fit(1) + p_fit(2)*p_fit(3)*cosh(p_fit(3)*...
    (th/theta_ref))) / theta_ref;
k0_analytical = dR_analytical(0);


%% Part 4
[p4p1, p4p2, p4p3, p4p3later, p4p4, p4p4plot, p4p5ans] = part4(k0_analytical, dR_analytical);

t4 = p4p4plot(:,1);
gust = p4p4plot(:,2);
th20 = p4p4plot(:,3);
th30 = p4p4plot(:,4);
theta_lim = 0.055;

figure;
tiledlayout(2,1);

% Panel 1
nexttile;
plot(t4, gust, 'k-', 'LineWidth', 1.2);
grid on;
ylabel('\alpha_g (rad)');
title('Prescribed Gust Angle');

% Panel 2
nexttile;
plot(t4, th20, 'b-', 'LineWidth', 1.2); hold on
plot(t4, th30, 'r-', 'LineWidth', 1.2);
yline(theta_lim, 'k--');
yline(-theta_lim, 'k--');
plot(p4p4(1,3), p4p4(1,2), 'bo', 'MarkerFaceColor', 'b');    % 20 m/s peak
plot(p4p4(2,3), p4p4(2,2), 'ro', 'MarkerFaceColor', 'r');    % 30 m/s peak
grid on;
xlabel('t (s)');
ylabel('\theta (rad)');
title('Pitch Response, Tight Tolerances');
legend('20 m/s', '30 m/s', '\pm 0.055 rad limit', '', 'Location', 'northeast');

a = p4p1';

T1 = table([20; 30], a(:,1), a(:,2), a(:,3), a(:,4), p4p4(:,2), p4p4(:,3), p4p4(:,4), ...
    'VariableNames', {'V', 'q', 'Ka', 'keff', 'fn', ...
    'PeakPitch', 'TimeOfPeak', 'Margin'});
fprintf("\n\nTable 1: aerodynamic quantities, peak pitch, and margin\n");
disp(T1);

T2 = table([20; 20; 30; 30], ["default"; "tight"; "default"; "tight"], ...
    p4p2(:,1), p4p2(:,2), p4p2(:,3), ...
    'VariableNames', {'V', 'Tolerance', 'MinStep', 'MeanStep', 'MaxStep'});
fprintf("\n\nTable 2: ode45 step sizes\n");
disp(T2);

T3 = table(p4p3(1), p4p3(2), ...
    'VariableNames', {'MaxDiff_default_vs_tight_rad', 'MaxDiff_interp1_vs_deval_rad'});
fprintf("\n\nTable 3: maximum absolute pitch differences at 30 m/s\n");
disp(T3);

T4 = table([20; 30], p4p4(:,2), p4p5ans', [k0_analytical; k0_analytical], ...
    100 * (p4p5ans' - k0_analytical) / k0_analytical, ...
    'VariableNames', {'V', 'PeakPitch', 'ktan_at_peak', ...
    'k0', 'PercentAboveK0'});
fprintf("\n\nTable 4: fitted tangent stiffness at the peak pitch vs k0\n");
disp(T4);

t = p4p3later(1:5000);            % time, 0 to 9.998 s
thetaT = p4p3later(5001:10000);   % 30 m/s pitch, tight tolerances
[p5p3, p5p4plot, p5p5plot, p5p6] = part5(t, thetaT);

figure;
tiledlayout(4,1);

% Master (5000 pts, 500 Hz)
nexttile;
stem(-(1:length(p5p4plot{1,2})), p5p4plot{1,2}, '--rs', 'MarkerSize', 4); hold on
stem(0:length(p5p4plot{1,4})-1, p5p4plot{1,4}, '--rs', 'MarkerSize', 4);
xlim([-100 100]); ylim([-0.045 0.045]); grid on;
ylabel('Coefficients A_k, B_k'); title('Master (5000 pts, 500 Hz)');
%Dominant at k = +-15

% Every 100th (2N = 50, 5 Hz)
nexttile;
stem(-(1:length(p5p4plot{2,2})), p5p4plot{2,2}, '--rs', 'MarkerSize', 4); hold on
stem(0:length(p5p4plot{2,4})-1, p5p4plot{2,4}, '--rs', 'MarkerSize', 4);
xlim([-100 100]); ylim([-0.045 0.045]); grid on;
ylabel('Coefficients A_k, B_k'); title('2N = 50 (5 Hz)');
% Dominant at k = +-15

% Every 20th (2N = 250, 25 Hz)
nexttile;
stem(-(1:length(p5p4plot{3,2})), p5p4plot{3,2}, '--rs', 'MarkerSize', 4); hold on
stem(0:length(p5p4plot{3,4})-1, p5p4plot{3,4}, '--rs', 'MarkerSize', 4);
xlim([-100 100]); ylim([-0.045 0.045]); grid on;
ylabel('Coefficients A_k, B_k'); title('2N = 250 (25 Hz)');
%Dominant at k = +-15

% Every 5th (2N = 1000, 100 Hz)
nexttile;
stem(-(1:length(p5p4plot{4,2})), p5p4plot{4,2}, '--rs', 'MarkerSize', 4); hold on
stem(0:length(p5p4plot{4,4})-1, p5p4plot{4,4}, '--rs', 'MarkerSize', 4);
xlim([-100 100]); ylim([-0.045 0.045]); grid on;
ylabel('Coefficients A_k, B_k'); title('2N = 1000 (100 Hz)');
xlabel('<-- A_k          k          B_k -->');
%Dominant at k = +-15

figure;
tiledlayout(2,2);

% Master
nexttile;
stem(-(85:95), p5p4plot{1,2}(85:95), '--rs', 'MarkerSize', 4); grid on;
ylabel('A_k (rad)'); title('Master, A_k near k = -90 (9 Hz)');

%250 points
nexttile;
stem(-(85:95), p5p4plot{3,2}(85:95), '--rs', 'MarkerSize', 4); grid on;
title('2N = 250, A_k near k = -90 (9 Hz)');

%1000 points
nexttile;
stem(-(85:95), p5p4plot{4,2}(85:95), '--rs', 'MarkerSize', 4); grid on;
xlabel('<-- A_k          k'); ylabel('A_k (rad)'); title('2N = 1000, A_k near k = -90 (9 Hz)');


%Reconstruction
nexttile;
stem(-(5:16), p5p4plot{1,2}(5:16), 'o'); hold on
stem(-(5:16), p5p4plot{2,2}(5:16), 's'); grid on;
xlabel('<-- A_k          k'); title('A_k near k = -10 (1 Hz)');
legend('Master', '2N = 50');

%step=100
figure;
plot(p5p5plot(:,1), p5p5plot(:,2), '-k', 'LineWidth', 1.2); hold on
plot(p5p5plot(:,1), p5p5plot(:,3), '--r', 'LineWidth', 1.2);
plot(p5p5plot(1:100:end,1), p5p5plot(1:100:end,2), 'ob', 'MarkerFaceColor', 'b');
xlim([2 4]); grid on; xlabel('t (s)'); ylabel('\theta (rad)');
legend('Master', 'Reconstruction', 'Retained samples', 'Location', 'best');
title(sprintf('2N = 50, f_s = %g Hz, nRMSE = %.2f %%', p5p6(1,2), p5p6(1,3)));

% step=20
figure;
plot(p5p5plot(:,1), p5p5plot(:,2), '-k', 'LineWidth', 1.2); hold on
plot(p5p5plot(:,1), p5p5plot(:,4), '--r', 'LineWidth', 1.2);
plot(p5p5plot(1:20:end,1), p5p5plot(1:20:end,2), 'ob', 'MarkerFaceColor', 'b');
xlim([2 4]); grid on; xlabel('t (s)'); ylabel('\theta (rad)');
legend('Master', 'Reconstruction', 'Retained samples', 'Location', 'best');
title(sprintf('2N = 250, f_s = %g Hz, nRMSE = %.2f %%', p5p6(2,2), p5p6(2,3)));

%step=5
figure;
plot(p5p5plot(:,1), p5p5plot(:,2), '-k', 'LineWidth', 1.2); hold on
plot(p5p5plot(:,1), p5p5plot(:,5), '--r', 'LineWidth', 1.2);
plot(p5p5plot(1:5:end,1), p5p5plot(1:5:end,2), 'ob', 'MarkerFaceColor', 'b');
xlim([2 4]); grid on; xlabel('t (s)'); ylabel('\theta (rad)');
legend('Master', 'Reconstruction', 'Retained samples', 'Location', 'best');
title(sprintf('2N = 1000, f_s = %g Hz, nRMSE = %.2f %%', p5p6(3,2), p5p6(3,3)));

fprintf("\n\nPart 5 summary\n");
fprintf("Case          2N     dt (s)    fs (Hz)   Highest freq (Hz)   nRMSE (%%)\n");
fprintf("Master     %5d   %8.3f   %8g   %17g   -\n", p5p3(1,1), p5p3(1,3), p5p3(1,4), p5p3(1,5));
fprintf("Every 100th %4d   %8.3f   %8g   %17g   %.2f\n", p5p3(2,1), p5p3(2,3), p5p3(2,4), p5p3(2,5), p5p6(1,3));
fprintf("Every 20th  %4d   %8.3f   %8g   %17g   %.2f\n", p5p3(3,1), p5p3(3,3), p5p3(3,4), p5p3(3,5), p5p6(2,3));
fprintf("Every 5th   %4d   %8.3f   %8g   %17g   %.2f\n\n", p5p3(4,1), p5p3(4,3), p5p3(4,4), p5p3(4,5), p5p6(3,3));