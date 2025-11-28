% emptying_tank_linear_rk4_vs_ode45.m
% Solve dh/dt = - sqrt(2*g) * h / ((a/A)^2 - 1)
% Compare: RK4 (fixed-step), ode45, and analytical solution.

clear; close all; clc;

%% ----------------- USER PARAMETERS -----------------
g  = 9.81;      % gravity (m/s^2)
A  = 0.01;       % tank cross-sectional area (m^2)
a  = 0.5;       % outlet area (m^2)
h0 = 1;       % initial height (m)

% Time / numerical settings
t0 = 0;
tf = 2000;         % final time (s) - increase if needed to see more decay
dt = 1;      % RK4 time step (s) - reduce for higher accuracy
t  = (t0:dt:tf).';  % column vector

%% ----------------- DERIVED CONSTANT -----------------
den = (a/A)^2 - 1;
if abs(den) < 1e-12
    error('Denominator ( (a/A)^2 - 1 ) is zero (or extremely small). Choose different a or A.');
end

C = sqrt(2*g) / den;   % dh/dt = -C * h
fprintf('C = %.6g  (ODE: dh/dt = -C * h). If C>0 -> exponential decay.\n', C);

%% ----------------- Torricelli  -----------------
h_torricelli = ( sqrt(h0) - (A/a)*sqrt(g/2)*t ).^2;
h_torricelli(sqrt(h0) - (A/a)*sqrt(g/2)*t  < 0) = 0;
idx = sqrt(h0) - (A/a)*sqrt(g/2)*t  > 0;   % logical mask
%% ----------------- ANALYTICAL SOLUTION -----------------
h_analytic = h0 * exp(-C .* t);

%% ----------------- RK4 (fixed-step) -----------------
N = numel(t);
h_rk4 = zeros(N,1);
h_rk4(1) = h0;

for k = 1:N-1
    hk = h_rk4(k);
    k1 = -C * hk;
    k2 = -C * (hk + 0.5*dt*k1);
    k3 = -C * (hk + 0.5*dt*k2);
    k4 = -C * (hk +     dt*k3);
    h_next = hk + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
    h_rk4(k+1) = h_next;
end

%% ----------------- ode45 (adaptive) -----------------
odefun = @(tt, hh) -C * hh;
opts = odeset('RelTol',1e-8,'AbsTol',1e-10);
[tt45, hh45] = ode45(odefun, [t0 tf], h0, opts);
% interpolate ode45 results on RK4 grid for pointwise comparison
h_ode45_on_t = interp1(tt45, hh45, t, 'linear');

%% ----------------- ERRORS & METRICS -----------------
err_rk4 = h_rk4 - h_analytic;
err_ode45 = h_ode45_on_t - h_analytic;

rms_rk4 = sqrt(mean(err_rk4.^2));
rms_ode45 = sqrt(mean(err_ode45.^2));
max_rk4 = max(abs(err_rk4));
max_ode45 = max(abs(err_ode45));

fprintf('\nError metrics (over t=[%.3g, %.3g]):\n', t0, tf);
fprintf('RK4  : RMS = %.3e, max abs = %.3e\n', rms_rk4, max_rk4);
fprintf('ode45: RMS = %.3e, max abs = %.3e\n', rms_ode45, max_ode45);

% Characteristic time (1/e) for interpretation if C>0
if C>0
    tau = 1/C;
    fprintf('Characteristic time tau = 1/C = %.6g s\n', tau);
else
    fprintf('C <= 0, solution grows (no decay). Check physical parameters.\n');
end


%% ----------------- PLOTS -----------------
figure('Units','normalized','Position',[0.06 0.1 0.7 0.7]);

subplot(2,1,1);
plot(t, h_analytic, 'k-', 'LineWidth', 1.6); hold on;
plot(t, h_rk4,    'b--', 'LineWidth', 1.1);
plot(tt45, hh45,   'r-.', 'LineWidth', 1.2);
plot(t(idx), h_torricelli(idx), 'y--', 'LineWidth', 1.1);


xlabel('Time (s)'); ylabel('Height h(t) (m)');
legend('Analytical (exact)','RK4 (fixed-step)','ode45 (adaptive)','toricelli','Location','Best');
title(sprintf('Linear ODE: dh/dt = -C h  (C = %.6g)', C));
grid on;

subplot(2,1,2);
plot(t, err_rk4, 'b-', 'LineWidth', 1.0); hold on;
plot(t, err_ode45, 'r--', 'LineWidth', 1.0);
xlabel('Time (s)'); ylabel('Error (computed - analytic) (m)');
legend(sprintf('RK4 RMS=%.2e, max=%.2e', rms_rk4, max_rk4), ...
       sprintf('ode45 RMS=%.2e, max=%.2e', rms_ode45, max_ode45), ...
       'Location','Best');
grid on;

% optional semilogy inset to show relative errors (if desired)
figure('Units','normalized','Position',[0.78 0.1 0.3 0.3]);
semilogy(t, abs(err_rk4)+eps, 'b-'); hold on;
semilogy(t, abs(err_ode45)+eps, 'r--');
xlabel('Time (s)'); ylabel('Absolute error (log)'); legend('RK4','ode45'); grid on;
title('Absolute error (log scale)');

%% ----------------- SAMPLE TABLE (sparse) -----------------
idxs = round(linspace(1, N, min(200,N)));
T = table(t(idxs), h_analytic(idxs), h_rk4(idxs), h_ode45_on_t(idxs), ...
    'VariableNames', {'t','h_analytic','h_rk4','h_ode45'});
disp('Sample comparison (sparse):');
disp(T(1:min(20,height(T)),:));

%% ----------------- END -----------------
