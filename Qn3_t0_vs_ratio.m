% t0_vs_a_over_A.m
% Plot t0 (time to reach h/h0 = 1e-16) versus r = a/A
% using C = sqrt(2*g) / ( (A/a)^2 - 1 ) with A/a = 1/r.

clear; close all; clc;

% parameters
g = 9.81;                      % m/s^2
target_frac = 1e-16;           % h/h0 target
L = -log(target_frac);         % ln(10^16)
r_min = 1e-3; r_max = 0.999;   % sweep r = a/A in (0,1) (avoid r=1)
Nr = 2000;
r = linspace(r_min, r_max, Nr).';   % column vector of a/A values

% preallocate
C = NaN(size(r));
t0 = NaN(size(r));

for i = 1:Nr
    ri = r(i);
    A_over_a = 1/ri;                 % A/a
    den = (A_over_a)^2 - 1;          % (A/a)^2 - 1 = 1/r^2 - 1
    if den <= 0
        C(i) = NaN;
        t0(i) = NaN;
    else
        C(i) = sqrt(2*g) / den;     % C positive for den>0 (here r<1)
        t0(i) = L / C(i);
    end
end

% Plot
figure('Color','w','Position',[200 200 900 480]);
plot(r, t0, 'b-', 'LineWidth', 1.6); hold on;
xline(1, 'k--', 'LineWidth', 1.0);    % singularity at r=1
xlabel('r = a / A (hole area / tank area)');
ylabel('t_0 (s) to reach h/h_0 = 10^{-16} / time taken to empty the tank');
title('t_0 vs r = a/A using C = sqrt(2g)/((A/a)^2 - 1)');
grid on;
set(gca,'YScale','log');              % time spans wide range -> log scale

% mark a few sample r values and print their t0
sample_r = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 0.9];
for k = 1:length(sample_r)
    rr = sample_r(k);
    if rr >= r_min && rr <= r_max
        tval = interp1(r, t0, rr, 'linear', NaN);
        if ~isnan(tval)
            plot(rr, tval, 'ro', 'MarkerFaceColor','r');
            text(rr*1.02, tval*1.2, sprintf('r=%.3g: t0=%.3g s', rr, tval), ...
                 'FontSize',8);
        end
    end
end
xlim([r_min r_max]);

% print sample table
fprintf('\nSample values (a/A , t0 (s) ): \n');
for rr = sample_r
    tval = interp1(r, t0, rr, 'linear', NaN);
    fprintf('  %8.4g   %12.6g\n', rr, tval);
end

% note about domain
fprintf('\nNote: This linear formula gives C>0 (draining) only when (A/a)^2 - 1 > 0\n');
fprintf('      i.e. when r = a/A < 1. At r -> 1 the denominator -> 0 (singularity).\n');
% overlay_t0_vs_a_over_A.m
% Overlay: linear-model t0 vs r=a/A and Torricelli t_tor vs r=a/A
% Using C = sqrt(2*g) / ( (A/a)^2 - 1 ) with A/a = 1/r.

clear; close all; clc;

% ---------------- PARAMETERS ----------------
g = 9.81;                 % gravity (m/s^2)
target_frac = 1e-16;      % target h/h0
L = -log(target_frac);    % = ln(10^16)
h0 = 1.0;                 % initial height (set to 1 if you want the simple form)

% sweep of r = a/A (hole/tank). Torricelli valid for r>0; linear valid where den>0.
r_min = 1e-4;
r_max = 0.999;            % keep below 1 to have (A/a)^2 - 1 > 0
Nr = 2000;
r = linspace(r_min, r_max, Nr).';   % column vector of a/A values

% preallocate
t0_linear = NaN(size(r));
t0_torricelli = NaN(size(r));
Cvals = NaN(size(r));

for i = 1:numel(r)
    ri = r(i);                 % a/A
    A_over_a = 1/ri;           % A/a
    
    % linear model: den = (A/a)^2 - 1
    den = (A_over_a)^2 - 1;
    if den > 0
        C = sqrt(2*g) / den;   % C positive -> draining in this linear formulation
        Cvals(i) = C;
        t0_linear(i) = L / C;  % t0 = -ln(target)/C
    else
        Cvals(i) = NaN;
        t0_linear(i) = NaN;    % invalid region for linear model
    end
    
    % Torricelli (sqrt) analytical emptying time:
    % t_tor = 2*sqrt(h0)/( (a/A)*sqrt(2g) )  -> rearrange:
    t0_torricelli(i) = (2*sqrt(h0)) / ( ri * sqrt(2*g) );
    % simplify: t0_torricelli = sqrt(2/g) * sqrt(h0) * (A/a)  since A/a = 1/ri
    % If h0=1, this reduces to sqrt(2/g)*(A/a).
end

% ---------------- PLOT ----------------
figure('Color','w','Position',[200 200 900 480]);
hL = plot(r, t0_linear, 'b-', 'LineWidth', 1.8); hold on;
hT = plot(r, t0_torricelli, 'r--', 'LineWidth', 1.8);

% mark singularity at r -> 1 (vertical reference)
xline(1, 'k:', 'LineWidth', 1);
xlabel('r = a / A (hole area / tank area)');
ylabel('Time (s)');
title(['t_0 vs r = a/A — Linear (blue) and Torricelli (red). h_0 = ' num2str(h0)]);
grid on;
set(gca,'YScale','log');   % log scale to show the wide range

legend([hL hT], {'Linear model: t_0 = ln(10^{16})/C', 'Torricelli: t_{tor} = sqrt(2/g)*sqrt(h_0)*(A/a)'}, ...
       'Location','northwest');

xlim([r_min r_max]);

% annotate a few sample points for reference
sample_r = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 0.9];
for k = 1:length(sample_r)
    rr = sample_r(k);
    if rr >= r_min && rr <= r_max
        t_lin_val = interp1(r, t0_linear, rr, 'linear', NaN);
        t_tor_val = interp1(r, t0_torricelli, rr, 'linear', NaN);
        if ~isnan(t_lin_val)
            plot(rr, t_lin_val, 'bo', 'MarkerFaceColor','b', 'MarkerSize',4);
            text(rr*1.02, t_lin_val*1.1, sprintf('L:%.3g', t_lin_val), 'FontSize',8, 'Color','b');
        end
        plot(rr, t_tor_val, 'rs', 'MarkerFaceColor','r', 'MarkerSize',4);
        text(rr*1.02, t_tor_val*1.1, sprintf('T:%.3g', t_tor_val), 'FontSize',8, 'Color','r');
    end
end

% ---------------- PRINT SAMPLE TABLE ----------------
fprintf('Sample values (r = a/A):\n');
fprintf('%8s %18s %18s\n','r','t0_linear(s)','t0_torricelli(s)');
for rr = sample_r
    t_lin_val = interp1(r, t0_linear, rr, 'linear', NaN);
    t_tor_val = interp1(r, t0_torricelli, rr, 'linear', NaN);
    fprintf('%8.4g %18.6g %18.6g\n', rr, t_lin_val, t_tor_val);
end

% ---------------- NOTES ----------------
fprintf('\nNotes:\n');
fprintf('- Linear model used: C = sqrt(2g)/((A/a)^2 - 1) with A/a = 1/r.\n');
fprintf('- Linear t0 only plotted where denominator > 0 (i.e., (A/a)^2 - 1 > 0 -> r < 1).\n');
fprintf('- Torricelli t_torricelli = sqrt(2/g)*sqrt(h0)*(A/a). For h0=1 this reduces to sqrt(2/g)*(A/a).\n');
