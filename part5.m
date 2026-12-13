function [part5part3ans, part5part4plot, part5part5plot, ...
    part5part6ans] = part5(t, thetaT)

%For whatever reason, I got it in my head that we had to do everything as
%a function and drive and plot in run_all, so enjoy the hellhole of me
%shuttling a bunch of different arrays between the driver and the function
%    :)

fprintf("\n\nPart 5:\n\n");

%% Constants
nu_2 = 9;
err_lim = 5;
ndouble_master = 5000;

%% Part 2
jump100 = 1:100:ndouble_master;
theta100 = thetaT(jump100);

jump20 = 1:20:ndouble_master;
theta20 = thetaT(jump20);

jump5 = 1:5:ndouble_master;
theta5 = thetaT(jump5);

%% Part 3
tau = 10;

%Determine fourier coefficients by a lot of lines of code :D
%Master
N_master = ndouble_master / 2;
dt_master = tau / ndouble_master;
fs_master = 1 / dt_master;
fhigh_master = N_master / tau;
F_master = fft(thetaT);
B_master = zeros(1, N_master+1);
A_master = zeros(1, N_master);
B_master(1) = real(F_master(1)) / ndouble_master;
B_master(2:N_master) = real(F_master(2:N_master)) / N_master;
B_master(N_master+1) = real(F_master(N_master+1)) / ndouble_master;
A_master(1:N_master-1) = -imag(F_master(2:N_master)) / N_master;

%100
ndouble100 = length(theta100);
N100 = ndouble100 / 2;
dt100 = tau / ndouble100;
fs100 = 1 / dt100;
fhigh100 = N100 / tau;
F100 = fft(theta100);
B100 = zeros(1, N100+1);
A100 = zeros(1, N100);
B100(1) = real(F100(1)) / ndouble100;
B100(2:N100) = real(F100(2:N100)) / N100;
B100(N100+1) = real(F100(N100+1)) / ndouble100;
A100(1:N100-1) = -imag(F100(2:N100)) / N100;

%20
ndouble20 = length(theta20);
N20 = ndouble20 / 2;
dt20 = tau / ndouble20;
fs20 = 1 / dt20;
fhigh20 = N20 / tau;
F20 = fft(theta20);
B20 = zeros(1, N20+1);
A20 = zeros(1, N20);
B20(1) = real(F20(1)) / ndouble20;
B20(2:N20) = real(F20(2:N20)) / N20;
B20(N20+1) = real(F20(N20+1)) / ndouble20;
A20(1:N20-1) = -imag(F20(2:N20)) / N20;

%5
ndouble5 = length(theta5);
N5 = ndouble5 / 2;
dt5 = tau / ndouble5;
fs5 = 1 / dt5;
fhigh5 = N5 / tau;
F5 = fft(theta5);
B5 = zeros(1, N5+1);
A5 = zeros(1, N5);
B5(1) = real(F5(1)) / ndouble5;
B5(2:N5) = real(F5(2:N5)) / N5;
B5(N5+1) = real(F5(N5+1)) / ndouble5;
A5(1:N5-1) = -imag(F5(2:N5)) / N5;


part5part3ans = [ndouble_master N_master dt_master fs_master fhigh_master;
                 ndouble100     N100     dt100     fs100     fhigh100;
                 ndouble20      N20      dt20      fs20      fhigh20;
                 ndouble5       N5       dt5       fs5       fhigh5];

%% Part 4
%9 Hz is the largest frequency, need to sample over it
nu_Ny = 2 * nu_2;

fA_master = (1:N_master) / tau;
fB_master = (0:N_master) / tau;
fA100 = (1:N100) / tau;
fB100 = (0:N100) / tau;
fA20 = (1:N20) / tau;
fB20 = (0:N20) / tau;
fA5 = (1:N5) / tau;
fB5 = (0:N5) / tau;

part5part4plot = {fA_master, A_master, fB_master, B_master;
                  fA100,     A100,     fB100,     B100;
                  fA20,      A20,      fB20,      B20;
                  fA5,       A5,       fB5,       B5};
%% Part 5
%Make variables to plot
tcol = t(:);

%100
arg100 = 2*pi*tcol*(1:N100) / tau;
rec100 = (B100(1) + sin(arg100)*A100' + cos(arg100)*B100(2:N100+1)')';

%20
arg20 = 2*pi*tcol*(1:N20) / tau;
rec20 = (B20(1) + sin(arg20)*A20' + cos(arg20)*B20(2:N20+1)')';

%5
arg5 = 2*pi*tcol*(1:N5) / tau;
rec5 = (B5(1) + sin(arg5)*A5' + cos(arg5)*B5(2:N5+1)')';

part5part5plot = [t(:) thetaT(:) rec100(:) rec20(:) rec5(:)];

%% Part 6
%Look at error and sampling frequency to determine if acceptable
%100
nrmse100 = 100 * sqrt(mean((rec100(:) - thetaT(:)).^2)) ...
/ sqrt(mean(thetaT(:).^2));
res100 = fs100 >= nu_Ny;
pass100 = res100 && (nrmse100 <= err_lim);

%20
nrmse20 = 100 * sqrt(mean((rec20(:) - thetaT(:)).^2)) ...
    / sqrt(mean(thetaT(:).^2));
res20 = fs20 >= nu_Ny;
pass20 = res20 && (nrmse20 <= err_lim);

%5
nrmse5 = 100 * sqrt(mean((rec5(:) - thetaT(:)).^2))...
    / sqrt(mean(thetaT(:).^2));
res5 = fs5 >= nu_Ny;
pass5 = res5 && (nrmse5 <= err_lim);


part5part6ans = [ndouble100 fs100 nrmse100 res100 pass100;
                 ndouble20  fs20  nrmse20  res20  pass20;
                 ndouble5   fs5   nrmse5   res5   pass5];

%Display what the lowest passing sampling rate is
if fs100 >= nu_Ny && nrmse100 <= err_lim
    fprintf("\n\nLowest passing sampling rate: %g Hz\n\n", fs100);
elseif fs20 >= nu_Ny && nrmse20 <= err_lim
    fprintf("\n\nLowest passing sampling rate: %g Hz\n\n", fs20);
elseif fs5 >= nu_Ny && nrmse5 <= err_lim
    fprintf("\n\nLowest passing sampling rate: %g Hz\n\n", fs5);
else
    fprintf("\n\nNo tested frequencies work.\n\n");
end

end