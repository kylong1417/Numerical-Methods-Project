clc; clear; close all

%% Part 1
%Load and plot the data. Describe how the slope appears to change. 
% Define normalized pitch

%read in csv data

Array = readmatrix('wing_pitch_moment_data.csv','Range', 'A2:B24');
theta = Array(:, 1);
R_meas = Array(:, 2);

% plot(theta, R_meas)
% xlabel('\theta  (rad)')
% ylabel('Restoring Moment (N*m)')
% title('Wing Pitch Moment vs. Angle')
% grid on

% Comments:
% The slope is positive throughout. It begins at about 25 N*m/rad and 
% ends at about 50 N*m/rad. Therefore, the slope is increasing.

%normalized pitch (% of the way to full pitch)
theta_ref = 0.14;       %rads
u = theta./theta_ref;   %dimensionless

%% Part 2
% Fit a fifth-order odd polynomial using the columns u, u³, and u⁵ in a linear least-squares system.
% Use MATLAB's backslash operator.
% R(theta) = a1u + a3u^3 + a5u^5

A = [u, u.^3, u.^5];            
poly5coeff = A \ R_meas;      %coefficients of polynomial model

%% Part 3
% Fit the progressive-stiffening model. Use the scaled pitch angle 𝑢 = 𝜃/𝜃ref, and fit the
%following model.
% 𝑅(𝜃) = 𝐴𝑢 + 𝐵𝑠𝑖𝑛ℎ(𝐷𝑢)
 
p0 = [1.7, 0.5, 2.3];                 % Starting guess for [A, B, D]
model = @(p) p(1)*u + p(2)*sinh(p(3)*u);
obj = @(q) sum((R_meas - model(exp(q))).^2);
[q_fit, SSE] = fminsearch(obj, log(p0));
p_fit = exp(q_fit);                   % Fitted values of [A, B, D]

%% Part 4
% Repeat the fit using [2.0, 0.25, 3.0] as the starting guess.
% Report the fitted values of A, B, and D and
% the final sum of squared errors (SSE) for each run. 
% Briefly explain whether the two starting guesses
% led to similar parameter estimates and SSE values.

p0_alt = [2.0, 0.25, 3.0];
[q_fit_alt, SSE_alt] = fminsearch(obj, log(p0_alt));
p_fit_alt = exp(q_fit_alt);

%comments:
% The parameter estimates are extremely similar, and the SSE only begins to
% differ in the 12th decimal place.

% fprintf('The final values of A, B and D for\n initial guess p0 =\n')
% disp(p0)
% fprintf('are:\n')
% disp(p_fit)
% fprintf('With SSE: \n%.12g\n', SSE)
% fprintf('———————————————————————————————————\n')
% fprintf('And the final values of A, B and D for\n initial guess p0_alt =\n')
% disp(p0_alt)
% fprintf('are:\n')
% disp(p_fit_alt)
% fprintf('With SSE: \n%.12g\n', SSE_alt)


%% Part 5
% on one graph, plot the measured restoring moments as 
% points and overlay the fitted polynomial and 
% progressive-stiffening curves

%%%%%%%%%%%%%%%That which is to be plotted%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

poly5 = A * poly5coeff;  %to plot we must first evaluate at all thetas
prostiff1 = p_fit(1) * u + p_fit(2) * sinh(p_fit(3)*u);
prostiff2 = p_fit_alt(1) * u + p_fit_alt(2) * sinh(p_fit_alt(3)*u);

%residuals are like error but for noisy data
res_poly5 = R_meas - poly5;
res_prostiff1 = R_meas - prostiff1;
res_prostiff2 = R_meas - prostiff2;

% metrics to tell how good of a fit it is
SST = sum((R_meas - mean(R_meas)).^2);    %sum of squares total

rmse_poly5 = sqrt(mean(res_poly5.^2)); %root mean squared err
rmse_prostiff1 = sqrt(mean(res_prostiff1.^2));
rmse_prostiff2 = sqrt(mean(res_prostiff2.^2));

r2_poly5 = 1 - sum(res_poly5.^2) / SST; %r squared
r2_prostiff1 = 1 - sum(res_prostiff1.^2) / SST;
r2_prostiff2 = 1 - sum(res_prostiff2.^2) / SST;

fprintf('\n\nPart 1: Fit metrics for the restoring-moment models (RMSE in N*m, R^2 dimensionless)\n\n');
fprintf('Polynomial fit: \nRMSE = %.12f,\nR^2 = %.12f\n\n', rmse_poly5, r2_poly5);
fprintf('Progressive-stiffening fit 1: \nRMSE = %.12f,\nR^2 = %.12f\n\n', rmse_prostiff1, r2_prostiff1);
fprintf('Progressive-stiffening fit 2: \nRMSE = %.12f,\nR^2 = %.12f\n\n', rmse_prostiff2, r2_prostiff2);

%%%%%%%%%%%%%%%Actual Plot%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tiledlayout(2,1)
%top plot
nexttile
hold on
scatter(u,R_meas)
plot(...
    u,poly5,...
    u, prostiff1,...
    u, prostiff2);
hold off

xlabel('Normalized Pitch, u (rad/rad)')
ylabel('Restoring Moment (N*m)')
title('Measured Restoring Moment and Curve Fitting Models')
legend('Measured data',...
    'Fifth-order polynomial',...
    'Progressive-stiffening model 1',...
    'Progressive-stiffening model 2', 'Location','best')
grid on

% On a separate graph, plot the residuals for both models against
% the measured pitch angle, 𝜃 (rad). Calculate each residual as the measured
% restoring moment minus the predicted restoring moment. Report the fitted
% parameters for each model, compare their RMSE
% and R², and describe any systematic patterns in the residuals.

%bottom plot
nexttile
plot(theta, res_poly5,...
    theta, res_prostiff1,...
    theta, res_prostiff2)
xlabel('Measured Pitch Angle, radians')
ylabel('Restoring Moment (N*m)')
title('Restoring Moment Residual by Curve Fitting Model')
legend('Fifth-order polynomial  residual',...
    'Progressive-stiffening model 1 residual',...
    'Progressive-stiffening model 2 residual', 'Location','best')

%% Part 2

% Step 3: Differentiate
dR_analytical = @(th) (p_fit(1) + p_fit(2)*p_fit(3)*cosh(p_fit(3)*...
    (th/theta_ref))) / theta_ref; % Anonymous function for step 6
k0_analytical = dR_analytical(0); % Small Angle Stiffness

% Step 1: Uniform Grids
NL = [10, 20, 40, 80, 160]; % Grid Sizes
hV = zeros(5,1); max_error = zeros(5,1); err_locat = zeros(5,1); 
k0_numerical = zeros(5,1); % One value per grid

% Plot Stiffness
figure; hold on; grid on;
theta = linspace(0, theta_ref, 300);
plot(theta, dR_analytical(theta), 'k-', 'LineWidth', 1.8);


% Loop through each grid 
for i = 1:5
    N = NL(i);
    th = linspace(0, theta_ref, N);
    h = theta_ref / (N - 1);
    y = p_fit(1)*(th/theta_ref) + p_fit(2)*sinh(p_fit(3)*(th/theta_ref));

    % Step 2: 2nd-order Differences
    dR = zeros(1, N); % Tangent Stiffness at every node
    dR(1)     = (-3*y(1) + 4*y(2) - y(3)) / (2*h);
    dR(2:N-1) = (y(3:N) - y(1:N-2)) / (2*h);
    dR(N)     = (3*y(N) - 4*y(N-1) + y(N-2)) / (2*h);

    % Step 4: Max absolute error
    [max_error(i), idx] = max(abs(dR - dR_analytical(th)));
    hV(i) = h; err_locat(i) = th(idx); k0_numerical(i) = dR(1);

    plot(th, dR, 'o-');
end
xlabel('\theta (rad)');
ylabel('k(\theta) (N\cdotm/rad)');
title('Tangent Stiffness');
legend('Analytical', 'N = 10', 'N = 20', 'N = 40', 'N = 80', 'N = 160', 'Location', 'northwest');

% Step 5: Estimate Order
slope_p2 = polyfit(log(hV), log(max_error), 1);
fprintf('\n\nPart 2, Table 1: Finite-difference tangent stiffness error vs. grid size\n');
fprintf('(N = nodes, h and Loc_rad in rad, MaxErr and k0_num in N*m/rad)\n');
disp(table(NL', hV, max_error, err_locat, k0_numerical, 'VariableNames', {'N','h','MaxErr','Loc_rad','k0_num'}));
fprintf('\nPart 2: Observed order of accuracy and small-angle stiffness\n');
fprintf('Observed order: %.4f | k0_numerical(160): %.6f | k0_analytical: %.6f N*m/rad\n\n', slope_p2(1), k0_numerical(end), k0_analytical);

% Step 5: Plot Error
figure;
loglog(hV, max_error, 'bo-');
grid on;
xlabel('h (rad)');
ylabel('Max Error (N\cdotm/rad)');
title('Error Convergence');

%% Part 3

% Step 3: Analytical energy (d(th) = theta_ref * du over u = 0..1)
E = theta_ref * (0.5*p_fit(1) + (p_fit(2)/p_fit(3))*(cosh(p_fit(3)) - 1)); 

% Step 1: Repeat grids from Part 2
NL = [10, 20, 40, 80, 160];
hV = zeros(5,1); Trapezoidal_E = zeros(5,1); Simpsons_E = zeros(5,1);
Trapezoidal_Error = zeros(5,1); Simpsons_Error = zeros(5,1);

% Loop through each grid 
for i = 1:5
    N = NL(i);
    th = linspace(0, theta_ref, N);
    h = theta_ref / (N - 1);
    y = p_fit(1)*(th/theta_ref) + p_fit(2)*sinh(p_fit(3)*(th/theta_ref));

    % Step 2: Trapezoidal and Composite Simpson's rules
    Trapezoidal_E(i) = h * (0.5*y(1) + sum(y(2:N-1)) + 0.5*y(N));
    simp_part = (h/3) * (y(1) + 4*sum(y(2:2:N-4)) + 2*sum(y(3:2:N-5)) + y(N-3)); % Using 3/8's Rule for last intervals
    Simpsons_E(i) = simp_part + (3*h/8) * (y(N-3) + 3*y(N-2) + 3*y(N-1) + y(N));
    hV(i) = h;
    % Errors
    Trapezoidal_Error(i) = abs(Trapezoidal_E(i) - E);
    Simpsons_Error(i) = abs(Simpsons_E(i) - E);
end

% Step 4: Plot of Energy vs N & Table
fprintf('\n\nPart 3, Table 1: Elastic energy at theta = 0.140 rad from the trapezoidal and Simpson''s rules vs. grid size\n');
fprintf('(N = nodes, h in rad, energies and errors in J)\n');
disp(table(NL', hV, Trapezoidal_E, Simpsons_E, Trapezoidal_Error, Simpsons_Error, ...
    'VariableNames', {'N','h','E_trap','E_simp','Err_trap','Err_simp'}));

fprintf('\nPart 3: Analytical reference energy\n');
fprintf('Analytical Energy: %.8f J\n\n', E);

figure; 
hold on; grid on;
plot(NL, Trapezoidal_E, 'o-');
plot(NL, Simpsons_E, 's-');
yline(E, 'k--');
xlabel('N'); 
ylabel('Energy (J)'); 
title('Elastic Energy'); 
legend('Trapezoidal', 'Simpson', 'Analytical');

% Step 5: Log-log error & Estimate
p_trap = polyfit(log(hV), log(Trapezoidal_Error), 1);
p_simp = polyfit(log(hV), log(Simpsons_Error), 1);
fprintf('Part 3: Observed order of accuracy (slope of log error vs. log h)\n');
fprintf('Trap slope: %.4f | Simp slope: %.4f\n\n', p_trap(1), p_simp(1));

figure; 
loglog(hV, Trapezoidal_Error, 'o-', hV, Simpsons_Error, 's-');
grid on;
xlabel('h (rad)'); 
ylabel('Absolute Error (J)');
title('Error Convergence');
legend('Trapezoidal', 'Simpson');

%% Part 4
[p4p1, p4p2, p4p3, p4p3later, p4p4, p4p4plot, p4p5ans] = part4(k0_analytical, dR_analytical);

t4 = p4p4plot(:,1);
gust = p4p4plot(:,2);
th20 = p4p4plot(:,3);
th30 = p4p4plot(:,4);

figure;

% Panel 1
subplot(2,1,1);
plot(t4, gust, 'k-', 'LineWidth', 1.2);
grid on;
ylabel('\alpha_g (rad)');
title('Prescribed Gust Angle');

% Panel 2
subplot(2,1,2);
plot(t4, th20, 'b-'); hold on
plot(t4, th30, 'r-');
grid on;
xlabel('t (s)');
ylabel('\theta (rad)');
title('Pitch Response, Tight Tolerances');
legend('20 m/s', '30 m/s');

a = p4p1';

T1 = table([20; 30], a(:,1), a(:,2), a(:,3), a(:,4), p4p4(:,2), p4p4(:,3), p4p4(:,4), ...
    'VariableNames', {'V', 'q', 'Ka', 'keff', 'fn', ...
    'PeakPitch', 'TimeOfPeak', 'Margin'});
fprintf("\n\nPart 4, Table 1: Aerodynamic quantities, peak pitch, and margin at each tunnel speed\n");
fprintf("(V in m/s, q in Pa, Ka and keff in N*m/rad, fn in Hz, PeakPitch and Margin in rad, TimeOfPeak in s)\n");
disp(T1);

T2 = table([20; 20; 30; 30], ["default"; "tight"; "default"; "tight"], ...
    p4p2(:,1), p4p2(:,2), p4p2(:,3), ...
    'VariableNames', {'V', 'Tolerance', 'MinStep', 'MeanStep', 'MaxStep'});
fprintf("\n\nPart 4, Table 2: ode45 step sizes (from consecutive entries of sol.x) for each speed and tolerance setting\n");
fprintf("(V in m/s, MinStep, MeanStep and MaxStep in s)\n");
disp(T2);

T3 = table(p4p3(1), p4p3(2), ...
    'VariableNames', {'MaxDiff_default_vs_tight_rad', 'MaxDiff_interp1_vs_deval_rad'});
fprintf("\n\nPart 4, Table 3: Maximum absolute pitch differences at 30 m/s (rad)\n");
fprintf("(default vs. tight tolerance, both with deval; interp1 vs. tight-tolerance deval)\n");
disp(T3);

T4 = table([20; 30], p4p4(:,2), p4p5ans', [k0_analytical; k0_analytical], ...
    100 * (p4p5ans' - k0_analytical) / k0_analytical, ...
    'VariableNames', {'V', 'PeakPitch', 'ktan_at_peak', ...
    'k0', 'PercentAboveK0'});
fprintf("\n\nPart 4, Table 4: Fitted tangent stiffness at the peak pitch compared with k0\n");
fprintf("(V in m/s, PeakPitch in rad, ktan_at_peak and k0 in N*m/rad, PercentAboveK0 in percent)\n");
disp(T4);


%% Part 5
t = p4p3later(1:5000);
thetaT = p4p3later(5001:10000);
[p5p3, p5p4plot, p5p5plot, p5p6] = part5(t, thetaT);

figure;
% Master (5000 pts, 500 Hz)
h1 = stem(-(1:length(p5p4plot{1,2})), p5p4plot{1,2}, '--rs', 'MarkerSize', 10); 
hold on
stem(0:length(p5p4plot{1,4})-1, p5p4plot{1,4}, '--rs', 'MarkerSize', 10);
%Dominant at k = +-15

% Every 100th (2N = 50, 5 Hz)
h2 = stem(-(1:length(p5p4plot{2,2})), p5p4plot{2,2}, '--bo'); 
stem(0:length(p5p4plot{2,4})-1, p5p4plot{2,4}, '--bo');
% Dominant at k = +-15

% Every 20th (2N = 250, 25 Hz)
h3 = stem(-(1:length(p5p4plot{3,2})), p5p4plot{3,2}, '--g^'); 
stem(0:length(p5p4plot{3,4})-1, p5p4plot{3,4}, '--g^');
%Dominant at k = +-15

% Every 5
h4 = stem(-(1:length(p5p4plot{4,2})), p5p4plot{4,2}, '--kd'); 
stem(0:length(p5p4plot{4,4})-1, p5p4plot{4,4}, '--kd');
%Dominant at k = +-15

xlim([-100 100]); ylim([-0.045 0.01]); 
grid on;
xlabel('<-- A_k          k          B_k -->');
title('Coefficient Comparison');
legend([h1 h2 h3 h4], 'Master (5000 points)', 'Every 100 (50 points)', ...
    'Every 20 (250 points)', 'Every 5 (1000 points)');

figure;

% Master
subplot(1,2,1);
stem(-(85:95), p5p4plot{1,2}(85:95), '--rs'); 
grid on;
ylabel('A_k (rad)'); 
title('Master, zoomed on k = 90');

subplot(1,2,2);
stem(-(5:16), p5p4plot{1,2}(5:16), 'rs'); 
hold on
stem(-(5:16), p5p4plot{2,2}(5:16), 'bo'); 
grid on;
xlabel('<-- A_k          k'); title('Zoomed on k = 10');
legend('Master', 'Every 100');

%Reconstruction
%step=100
figure;
plot(p5p5plot(:,1), p5p5plot(:,2), '-k'); 
hold on
plot(p5p5plot(:,1), p5p5plot(:,3), '--r');
plot(p5p5plot(1:100:end,1), p5p5plot(1:100:end,2), 'ob');
xlim([2 4]); 
grid on; xlabel('t (s)'); ylabel('\theta (rad)');
legend('Master', 'Reconstruction', 'Retained samples');
title("Reconstruction for every 100 points (50 total)")

% step=20
figure;
plot(p5p5plot(:,1), p5p5plot(:,2), '-k'); 
hold on
plot(p5p5plot(:,1), p5p5plot(:,4), '--r');
plot(p5p5plot(1:20:end,1), p5p5plot(1:20:end,2), 'ob');
xlim([2 4]); 
grid on; 
xlabel('t (s)'); ylabel('\theta (rad)');
legend('Master', 'Reconstruction', 'Retained samples');
title("Reconstruction for every 20 points (250 total)");

%step=5
figure;
plot(p5p5plot(:,1), p5p5plot(:,2), '-k'); 
hold on
plot(p5p5plot(:,1), p5p5plot(:,5), '--r');
plot(p5p5plot(1:5:end,1), p5p5plot(1:5:end,2), 'ob');
xlim([2 4]); 
grid on; 
xlabel('t (s)'); ylabel('\theta (rad)');
legend('Master', 'Reconstruction', 'Retained samples');
title("Reconstruction for every 5 points (1000 total)");

T5 = table(["Master"; "Every 100th"; "Every 20th"; "Every 5th"], ...
    p5p3(:,1), p5p3(:,3), p5p3(:,4), p5p3(:,5), [NaN; p5p6(:,3)], ...
    'VariableNames', {'Case', 'TwoN', 'dt_s', 'fs_Hz', 'HighestFreq_Hz', 'nRMSE_percent'});
fprintf("\n\nPart 5, Table 1: Sampling summary for the master signal and the three downsampled signals\n");
fprintf("(TwoN = number of samples, dt_s in s, fs_Hz and HighestFreq_Hz in Hz, nRMSE_percent in percent; the master is the reference, so its error is NaN)\n");
disp(T5);
fprintf("\n");