% emptying_time_by_area_ratio.m
% Computes emptying time of a tank using the linear ODE:
%    dh/dt = -C h
% where C = sqrt(2*g) / ((A/a)^2 - 1)

clear; clc;

%% USER INPUTS
ratio = input('Enter ratio A/a (tank area divided by hole area): ');   % A/a
A = ratio;   % assume a = 1 for ratio (since only A/a matters)
a = 1;

g  = 9.81;   % gravity
h0 = 1;      % initial height
h_empty = 10^-6;  % threshold for "empty"

%% COMPUTE CONSTANT C
den = (A/a)^2 - 1;

if abs(den) < 1e-12
    error('Denominator (A/a)^2 - 1 is zero. Choose A/a > 1.');
end

C = sqrt(2*g) / den;

fprintf('Computed C = %.6f\n', C);

if C <= 0
    error('Tank will not drain (C <= 0). Condition requires (a/A) > 1.' );
end

%% ANALYTIC EMPTYING TIME
% Solve h(t) = h0*exp(-Ct) = h_empty
% => t = -(1/C) * ln(h_empty/h0)

t_empty = -(1/C) * log(h_empty / h0);

fprintf('Initial height h0 = %.2f m\n', h0);
fprintf('Tank considered empty at h = %.e m\n', h_empty);
fprintf('Emptying time = %.6f seconds\n', t_empty);

%% OPTIONAL: PLOT
t = linspace(0, t_empty, 500);
h = h0*exp(-C*t);

figure;
plot(t, h, 'LineWidth', 2);
xlabel('Time (s)');
ylabel('Height h(t)');
title('Exponential Decay Model: Tank Emptying Time');
grid on;

hold on;
plot(t_empty, h_empty, 'ro', 'MarkerSize', 10, 'LineWidth', 2);
text(t_empty, h_empty, sprintf('  Empty at %.4f s', t_empty));
