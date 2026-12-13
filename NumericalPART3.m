% Kyle Long
% AE 3581 Numerical Methods
% Final Project
% Problem 3
% NumericalPART3.m
% 12-18-26

clc, clear, close all;

%% Part 3 Flexure Energy from Numerical Integration

run('problem1.m');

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
disp(table(NL', hV, Trapezoidal_E, Simpsons_E, Trapezoidal_Error, Simpsons_Error, ...
    'VariableNames', {'N','h','E_trap','E_simp','Err_trap','Err_simp'}));

fprintf('Analytical Energy: %.8f J\n', E);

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
fprintf('Trap slope: %.4f | Simp slope: %.4f\n', p_trap(1), p_simp(1));

figure; 
loglog(hV, Trapezoidal_Error, 'o-', hV, Simpsons_Error, 's-');
grid on;
xlabel('h (rad)'); 
ylabel('Absolute Error (J)');
title('Error Convergence');
legend('Trapezoidal', 'Simpson');