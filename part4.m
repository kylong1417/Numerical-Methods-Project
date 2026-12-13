function [part4part1ans, part4part2ans, part4part3ans, ...
    part4part3uselater, part4part4ans, part4part4plot, part4part5ans] ...
= part4(k0, dR)

%For whatever reason, I got it in my head that we had to do everything as
%a function and drive and plot in run_all, so enjoy the hellhole of me
%shuttling a bunch of different arrays between the driver and the function
%    :)

fprintf("\n\nPart 4:\n\n");

%% Constants
theta_ref = 0.14;
I_theta = 0.11;
c_theta = 0.24;
rho = 1.2;
V1 = 20;
V2 = 30;
S = 0.55;
c = 0.3;
Cm_alpha = 0.16;
gust_alpha = @(t) 0.011*sin(2*pi*1.5*t) + 0.075*sin(2*pi*9*t);

%% Part 1, just plug into equations amd export answers
q1 = 0.5 * rho * V1^2;
q2 = 0.5 * rho * V2^2;

K_a1 = q1 * S * c * Cm_alpha;
K_a2 = q2 * S * c * Cm_alpha;

k_eff1 = k0 - K_a1;
k_eff2 = k0 - K_a2;


f_n1 = (sqrt(k_eff1 / I_theta)) / (2*pi);
f_n2 = (sqrt(k_eff2 / I_theta)) / (2*pi);

part4part1ans = [q1 q2; K_a1 K_a2; k_eff1 k_eff2; f_n1 f_n2];

%% Part 2

%Runs at 20
f42_1 = @(t,y) [y(2); ...
    (K_a1*gust_alpha(t) - c_theta*y(2) - k_eff1*y(1)) / I_theta];
sol1_a = ode45(f42_1, [0 10], [0; 0]);
sol1_b = ode45(f42_1, [0 10], [0; 0], ...
    odeset('RelTol', 1e-8, 'AbsTol', 1e-10));
g1_a = diff(sol1_a.x);
g1_b = diff(sol1_b.x);

%Find min, mean, max
min1_a = min(g1_a); mean1_a = mean(g1_a); max1_a = max(g1_a);
min1_b = min(g1_b); mean1_b = mean(g1_b); max1_b = max(g1_b);

%Runs at 30
f42_2 = @(t,z) [z(2); ...
    (K_a2*gust_alpha(t) - c_theta*z(2) - k_eff2*z(1)) / I_theta];
sol2_a = ode45(f42_2, [0 10], [0; 0]);
sol2_b = ode45(f42_2, [0 10], [0; 0], ...
    odeset('RelTol', 1e-8, 'AbsTol', 1e-10));
g2_a = diff(sol2_a.x);
g2_b = diff(sol2_b.x);

%Find min, mean, max
min2_a = min(g2_a); mean2_a = mean(g2_a); max2_a = max(g2_a);
min2_b = min(g2_b); mean2_b = mean(g2_b); max2_b = max(g2_b);

%Export min, mean, max
part4part2ans = [min1_a mean1_a max1_a; 
                 min1_b mean1_b max1_b; 
                 min2_a mean2_a max2_a; 
                 min2_b mean2_b max2_b];
%% Part 3, find maxDiffs and export
tt = (0:4999) / 500;
yD = deval(sol2_a, tt);
yT = deval(sol2_b, tt);

thetaD = yD(1,:);
thetaT = yT(1,:);

maxDiff = max(abs(thetaT - thetaD));
thetaT_2 = interp1(sol2_b.x, sol2_b.y(1,:), tt);
maxDiff2 = max(abs(thetaT_2 - thetaT));

part4part3ans = [maxDiff maxDiff2];

%Will need these values for Part 5
part4part3uselater = [tt(:) thetaT(:)];

%% Part 4
t4 = linspace(0, 10, 100000);
theta_lim = 0.055;

%Find margins
th1 = deval(sol1_b, t4, 1);
[pk1, idx1] = max(abs(th1));
tpk1 = t4(idx1);
margin1 = theta_lim - pk1;

th2 = deval(sol2_b, t4, 1);
[pk2, idx2] = max(abs(th2));
tpk2 = t4(idx2);
margin2 = theta_lim - pk2;

%Display what meets the margin criteria
if margin1 >= 0 && margin2 >= 0
    fprintf("\n\nBoth 20 and 30 meet the  limit.\n\n");
elseif margin1 >= 0
    fprintf("\n\nOnly 20 meets the limit.\n\n");
elseif margin2 >= 0
    fprintf("\n\nOnly 30 meets the  limit.\n");
else
    fprintf("\n\nNeither speed meets the  limit.\n");
end

part4part4ans = [V1 pk1 tpk1 margin1;
                 V2 pk2 tpk2 margin2];

%create variables to plot
ret41 = gust_alpha(t4);
ret42 = deval(sol1_b, t4, 1);
ret43 = deval(sol2_b, t4, 1);

part4part4plot = [t4(:) ret41(:) ret42(:) ret43(:)];

%% Part 5, find k_tan's and display if the exceed theta_Ref
if pk1 <= theta_ref
    ktan1 = dR(pk1);
else
    ktan1 = NaN;
    fprintf("\n\nktan1 = NaN\n\n");
end

if pk2 <= theta_ref
    ktan2 = dR(pk2);
else
    ktan2 = NaN;
    fprintf("\n\nktan2 = NaN\n\n");
end

part4part5ans = [ktan1 ktan2];

end