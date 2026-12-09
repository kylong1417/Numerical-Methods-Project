%Harry Fletcher
%AE 3581 Numerical Methods
%Final Project
%Problem 1
%problem1.m
%12-18-26

clc
clear
close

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

poly5 = A * poly5coeff;  %to plot we must first evaluate at all thetas
prostiff1 = p_fit(1) * u + p_fit(2) * sinh(p_fit(3)*u);
prostiff2 = p_fit_alt(1) * u + p_fit_alt(2) * sinh(p_fit_alt(3)*u);


tiledlayout(2,1)
%top plot
nexttile
scatter(u,R_meas)
plot(...
    u,poly5,...
    u, prostiff1,...
    u, prostiff2);

xlabel('Normalized Pitch, u (rad/rad)')
ylabel('Restoring Moment (N*m)')
title('Measured and Fitted Restoring Moments')
legend('Measured data',...
    'Fifth-order polynomial',...
    'Progressive-stiffening model 1',...
    'Progressive-stiffening model 2', 'Location','best')
grid on

% On a separate graph, plot the residuals for both models against
% the measured pitch angle, 𝜃 (rad). Calculate each residual as the measured restoring moment minus the predicted restoring moment. Report the fitted parameters for each model, compare their RMSE
% and R², and describe any systematic patterns in the residuals.
nexttile
plot(












%alternate draft of 5
% %% Part 5
% % Plot measured restoring moments and fitted curves.
% % Then plot residuals versus theta.
% 
% poly5 = A * poly5coeff;
% prostiff1 = p_fit(1) * u + p_fit(2) * sinh(p_fit(3) * u);
% prostiff2 = p_fit_alt(1) * u + p_fit_alt(2) * sinh(p_fit_alt(3) * u);
% 
% res_poly5 = R_meas - poly5;
% res_prostiff1 = R_meas - prostiff1;
% res_prostiff2 = R_meas - prostiff2;
% 
% tiledlayout(2,1)
% 
% nexttile
% scatter(u, R_meas, 'filled')
% hold on
% plot(u, poly5, 'b-', 'LineWidth', 1.5)
% plot(u, prostiff1, 'r--', 'LineWidth', 1.5)
% plot(u, prostiff2, 'g-.', 'LineWidth', 1.5)
% hold off
% 
% xlabel('Normalized Pitch, u')
% ylabel('Restoring Moment (N*m)')
% title('Measured and Fitted Restoring Moments')
% legend('Measured data', ...
%     'Fifth-order polynomial', ...
%     'Progressive-stiffening model 1', ...
%     'Progressive-stiffening model 2', ...
%     'Location', 'best')
% grid on
% 
% nexttile
% plot(theta, res_poly5, 'b-', 'LineWidth', 1.5)
% hold on
% plot(theta, res_prostiff1, 'r--', 'LineWidth', 1.5)
% plot(theta, res_prostiff2, 'g-.', 'LineWidth', 1.5)
% yline(0, 'k:')
% hold off
% 
% xlabel('\theta (rad)')
% ylabel('Residual (N*m)')
% title('Residuals vs. Pitch Angle')
% legend('Polynomial residuals', ...
%     'Progressive-stiffening residuals 1', ...
%     'Progressive-stiffening residuals 2', ...
%     'Zero line', ...
%     'Location', 'best')
% grid on
