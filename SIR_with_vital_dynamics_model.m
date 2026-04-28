clear; close all; clc; 
set(groot,'defaultAxesTickLabelInterpreter','latex'); 
set(groot,'defaulttextinterpreter','latex'); 
set(groot,'defaultLegendInterpreter','latex'); 

%==========================================================================        
% Parameters - parameter regimes for the project include:

% beta = 5
% gamma = 2

% beta = 1
% gamma = 2
%==========================================================================

beta = 5; % transmission rate
gamma = 2; % recovery rate
mu = 0.1; % when mu=0, we have the basic SIR model

y_0 = [0.90 0.1 0]; % [S0, I0, R0]

tspan = [0 70]; % Time interval 

[t, y] = ode45(@(t,y) SIR_vd_ODE(t, y, beta, gamma, mu), tspan, y_0);

%==========================================================================
% Plotting
%==========================================================================
figure(1)
plot(t, y, 'LineWidth', 1.5)
hold on

% Numerical I_max
[I_max_num, idx] = max(y(:,2));
plot(t(idx), I_max_num, 'ko', 'MarkerSize', 7.5, 'MarkerFaceColor', 'k')

% Marking S_c       
S_c = (gamma + mu)/beta; 
yline(S_c,'--','LineWidth',1.2)

%==========================================================================
% Axis, labels, and title
%==========================================================================
xlabel('Time (arbitrary units)','FontSize', 16);
ylabel('Proportion of Population','FontSize', 16);

R_0 = beta/(gamma + mu); % basic reproduction number
R_eff0 = R_0 * y_0(1); % initial effective reproduction number   

% Title
line1 = sprintf('SIR Model with Vital Dynamics for $\\mathcal{R}_0 = %.2f$, $\\mathcal{R}_{eff}(0)=%.2f,$', R_0, R_eff0);
line2 = sprintf('$\\beta=%g, \\gamma=%g, \\mu=%g$', beta, gamma, mu);   
title({line1, line2}, 'FontSize', 18);

legend('$S$','$I$','$R$','$I_{max}$','$S_c=\frac{\gamma + \mu}{\beta}$','FontSize', 12,'Location','best')

grid on

%==========================================================================
% function 
%==========================================================================
function dydt = SIR_vd_ODE(t, y, beta, gamma, mu)
dydt = zeros(3,1);
dydt(1) = mu - beta*y(1)*y(2) -mu*y(1);
dydt(2) = beta*y(1)*y(2) - (gamma + mu)*y(2);
dydt(3) = gamma*y(2) - mu*y(3);
end