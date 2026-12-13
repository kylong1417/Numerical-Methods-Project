% Kyle Long
% AE 3581 Numerical Methods
% Final Project
% Problem 2
% NumericalPART2.m
% 12-18-26

clc, clear, close all;

%% Part 2 Flexure Stiffness from Numerical Differentiation

run('problem1.m'); % Runs problem 1 Code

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
disp(table(NL', hV, max_error, err_locat, k0_numerical, 'VariableNames', {'N','h','MaxErr','Loc_rad','k0_num'}));
fprintf('Observed order: %.4f | k0_numerical(160): %.6f | k0_analytical: %.6f N*m/rad\n', slope_p2(1), k0_numerical(end), k0_analytical);

% Step 5: Plot Error
figure;
loglog(hV, max_error, 'bo-');
grid on;
xlabel('h (rad)');
ylabel('Max Error (N\cdotm/rad)');
title('Error Convergence');
