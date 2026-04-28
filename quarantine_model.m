clear; close all; clc; 

set(groot,'defaultAxesTickLabelInterpreter','latex'); 
set(groot,'defaulttextinterpreter','latex'); 
set(groot,'defaultLegendInterpreter','latex'); 
%==========================================================================        
% Parameters
%==========================================================================
beta = 5; % transmission rate
gamma = 2; % recovery rate
q = 1; % quarantine rate
        
y_0 = [0.90 0.1 0]; % [S0, I0, R0]

tspan = [0 10]; % Time interval 
             
[t, y] = ode45(@(t,y) q_ODE(t, y, beta, gamma, q), tspan, y_0);

%==========================================================================
% Plotting
%==========================================================================
figure(1)
plot(t, y, 'LineWidth', 1.5)
hold on

% Numerical I_max
[I_max_num, idx] = max(y(:,2));
plot(t(idx), I_max_num, 'ko', 'MarkerSize', 6, 'MarkerFaceColor', 'k')

% Marking S_c       
S_c = (gamma + q)/beta;
yline(S_c,'--','LineWidth',1.2)

%==========================================================================
% Axis, labels, and title
%==========================================================================
xlabel('Time (arbitrary units)','FontSize', 16);
ylabel('Proportion of Population','FontSize', 16);

R_0 = beta/(gamma + q); % basic reproduction number
R_eff0 = R_0 * y_0(1); % initial effective reproduction number      

% Title
line1 = sprintf('SIR Model with Quarantine for $\\mathcal{R}_0 = %.2f$, $\\mathcal{R}_{eff}(0)=%.2f$,', R_0, R_eff0);
line2 = sprintf('$\\beta=%g, \\gamma=%g, q=%g$',beta, gamma, q);        
title({line1, line2}, 'FontSize', 18);
        
legend('$S$','$I$','$R$','$I_{max}$','$S_c=\frac{\gamma + q}{\beta}$','FontSize', 12,'Location','best')

grid on

%==========================================================================
% Function
%==========================================================================
function dydt = q_ODE(t, y, beta, gamma, q)
     dydt = zeros(3,1);
     dydt(1) = -beta*y(1)*y(2);
     dydt(2) = beta*y(1)*y(2) - (gamma + q)*y(2);
     dydt(3) = (gamma + q)*y(2);
end