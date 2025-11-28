%% -----------------------------------------------------------
%  STOKES' SECOND PROBLEM (Oscillating Plate)
%  Plate at y=0 oscillates with u(0,t)=U0*sin(omega*t)
%  Fluid extends to y->infty 
%
%  Analytical solution:
%  u(y,t) = U0 * exp(-k*y) * sin(omega*t - k*y),   k = sqrt(omega/(2*nu))
%% -----------------------------------------------------------

clear; clc; close all;

%% ----- Parameters -----
U0     = 1.0;        
omega  = 200;        
nu     = 1e-6;       
Ny     = 600;        
eps_cut = 0.01;      

% Derived quantities
k = sqrt(omega / (2*nu));    
delta_s = 1 / k;             
y_eps = delta_s * log(1/eps_cut); 
ymax = max(8*delta_s, y_eps*1.2); 

% Vertical grid
y = linspace(0, ymax, Ny);

% Time instances to plot (fractions of one period)
T = 2*pi/omega;
t_frac = [0, 0.125, 0.25, 0.375, 0.5];   % fractions of period
t_list = t_frac * T;

%% ----- Compute profiles -----
% u(y,t) = U0 * exp(-k*y) * sin(omega*t - k*y)
nTimes = length(t_list);
U_profiles = zeros(nTimes, Ny);
for ii = 1:nTimes
    t = t_list(ii);
    U_profiles(ii, :) = U0 .* exp(-k * y) .* sin(omega * t - k * y);
end
amp_env = U0 .* exp(-k * y);  

%% ----- Plot velocity profiles -----
figure('Position',[100 100 650 550]); hold on;
colors = lines(nTimes);
legend_entries = cell(1, nTimes + 1);

for ii = 1:nTimes
    plot(U_profiles(ii, :), y, 'LineWidth', 1.8, 'Color', colors(ii,:));
    legend_entries{ii} = sprintf('t = %.3g T (%.3g s)', t_list(ii)/T, t_list(ii));
end

% plot amplitude envelopes
plot(amp_env, y, '--k', 'LineWidth', 1.2);
plot(-amp_env, y, '--k', 'LineWidth', 1.2);
legend_entries{end} = '\pm U_0 e^{-k y}';

% mark characteristic heights
plot([ -U0*1.05 U0*1.05 ], [ delta_s delta_s ], ':', 'Color',[0.2 0.2 0.2], 'LineWidth',1.2);
text(0.02*U0, delta_s, sprintf('  \\delta_s = %.3e m', delta_s), 'VerticalAlignment','bottom');

plot([ -U0*1.05 U0*1.05 ], [ y_eps y_eps ], ':', 'Color',[0.2 0.6 0.2], 'LineWidth',1.2);
text(0.02*U0, y_eps, sprintf('  y_{%.0f%%} = %.3e m', eps_cut*100, y_eps), 'VerticalAlignment','bottom');

plot([ -U0*1.05 U0*1.05 ], [ 4*delta_s 4*delta_s ], ':', 'Color',[0.6 0.2 0.2], 'LineWidth',1.2);
text(0.02*U0, 4*delta_s, sprintf('  4\\delta_s = %.3e m', 4*delta_s), 'VerticalAlignment','bottom');

xlabel('u(y,t) [m/s]');
ylabel('y [m]');
title(sprintf('Stokes'' Second Problem — u(y,t) at selected times (U_0=%.2g, \\omega=%.2g rad/s)', U0, omega));
legend(legend_entries, 'Location','northeast');
grid on; box on;
set(gca,'YDir','normal');

%% ----- Print numeric values -----
fprintf('Stokes Second Problem parameters:\n');
fprintf('  U0 = %.3g m/s, omega = %.3g rad/s, nu = %.3g m^2/s\n', U0, omega, nu);
fprintf('  k = sqrt(omega/(2 nu)) = %.3e 1/m\n', k);
fprintf('  delta_s (1/e) = %.3e m\n', delta_s);
fprintf('  y_{%.2g} (amplitude = %.2g U0) = %.3e m  (%.3f * delta_s)\n', eps_cut, eps_cut, y_eps, y_eps/delta_s);
fprintf('  4 * delta_s = %.3e m\n', 4*delta_s);
fprintf('\nInterpretation: amplitude decays as e^{-k y}; delta_s ~ sqrt(2 nu / omega).\nHigher omega -> smaller delta_s (thinner layer). Higher nu -> larger delta_s (deeper penetration).\n');

