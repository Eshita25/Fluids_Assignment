%% 
% 
%
%  Analytical solution:
%  u(y,t) = u0*(1 - y/H) 
%           - (2*u0/pi) * sum_{n=1..∞} [ (1/n)*sin(n*pi*y/H) * exp(-n^2*pi^2*nu*t/H^2) ]
%% -----------------------------------------------------------

clear; clc; close all;

H      = 0.05;      
u0     = 1.0;       
nu     = 1e-6;      
Ny     = 400;      
Nterms = 600;       
y      = linspace(0,H,Ny);

% Characteristic diffusion time
tau = H^2 / (pi^2*nu);

% Times of plot
t_list = [1e-4, 1e-3, 1e-2, 1e-1, 0.5, 1] * tau;

%% ----- Precompute sine matrix -----
n = (1:Nterms)';                     % column vector
sinMat = sin( (n*pi/H) .* y );       % size: Nterms × Ny

u_steady = u0*(1 - y/H);

%% ----- Plot velocity profiles -----
figure('Position',[100 100 650 550]); hold on;
colors = lines(length(t_list));
legend_entries = cell(size(t_list));

for k = 1:length(t_list)
    t = t_list(k);

    
    decay = exp( - (n.^2) * (pi^2*nu*t)/(H^2) );   
    
    
    sum_term = ((decay./n)') * sinMat;           
    
    
    u = u_steady - (2*u0/pi)*sum_term;
    
    plot(u, y, 'LineWidth', 1.8, 'Color', colors(k,:));
    legend_entries{k} = sprintf('t = %.3g s', t);
end

xlabel('u(y,t)  [m/s]');
ylabel('y  [m]');
title('Stokes'' First Problem — Start-Up Couette Flow');
legend(legend_entries, 'Location', 'best');
grid on;
set(gca,'YDir','normal');

fprintf('Plot generated for Stokes'' First Problem using %d Fourier terms.\n', Nterms);
