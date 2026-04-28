clear; close all; clc; 
set(groot,'defaultAxesTickLabelInterpreter','latex'); 
set(groot,'defaulttextinterpreter','latex'); 
set(groot,'defaultLegendInterpreter','latex'); 
%==========================================================================        
% Parameters
%==========================================================================
alpha = 0.5; % vaccination rate
beta = 5; % transmission rate
gamma = 2; % recovery rate
sigma_1 = 0.1; % immunity loss rate
        
y_0 = [0.90 0.1 0 0]; % [S0, I0, V0, R0]

tspan = [0 10]; % Time interval 
             
[t, y] = ode45(@(t,y) SIVR_ODE(t, y, alpha, beta, gamma, sigma_1), tspan, y_0);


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
S_c = gamma/beta;
yline(S_c,'--','LineWidth',1.2)

%==========================================================================
% Axis, labels, and title
%==========================================================================
xlabel('Time (arbitrary units)','FontSize', 16);
ylabel('Proportion of Population','FontSize', 16);

R_0 = beta/gamma; % basic reproduction number
R_eff0 = R_0 * y_0(1); % initial effective reproduction number

% Title 
line1 = sprintf('SIVR Model for $\\mathcal{R}_0=%.2f$, $\\mathcal{R}_{\\mathrm{eff}}(0)=%.2f,$', R_0, R_eff0);
line2 = sprintf('$\\alpha=%g$, $\\beta=%g$, $\\gamma=%g$, $\\sigma_1=%g$', alpha, beta, gamma, sigma_1);  
title({line1, line2}, 'FontSize', 18);
        
legend('$S$','$I$','$V$','$R$','$I_{max}$','$S_c=\frac{\gamma}{\beta}$','FontSize', 12,'Location','best')

grid on

%==========================================================================
% function
%==========================================================================        
function dydt = SIVR_ODE(t, y, alpha, beta, gamma, sigma_1)
     dydt = zeros(4,1);
     dydt(1) = -beta*y(1)*y(2) - alpha*y(1) + sigma_1*y(3); 
     dydt(2) = beta*y(1)*y(2) - gamma*y(2);
     dydt(3) = alpha*y(1) - sigma_1*y(3); 
     dydt(4) = gamma*y(2); 
end