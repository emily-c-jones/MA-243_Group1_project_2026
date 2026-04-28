clear; close all; clc; 
set(groot,'defaultAxesTickLabelInterpreter','latex'); 
set(groot,'defaulttextinterpreter','latex'); 
set(groot,'defaultLegendInterpreter','latex'); 
        
%==========================================================================        
% Parameters
%==========================================================================
beta = 5; % transmission rate
gamma = 2; % recovery rate
epsilon = 0.33; % epsilon = 1.5 means the progression of flu is slow,
% epsilon = 3 means the progression of flu is fast.
        
y_0 = [0.85 0.05 0.1 0]; % [S0, E0, I0, R0] % E0 = 0.05 indicates hidden infections, which is more realistic. 

tspan = [0 10]; % Time interval 
             
[t, y] = ode45(@(t,y) SEIR_ODE(t, y, beta, gamma, epsilon), tspan, y_0);

%==========================================================================
% Plotting
%==========================================================================
figure(1)
plot(t, y, 'LineWidth', 1.5)
hold on

% Numerical I_max
[I_max_num, idx] = max(y(:,3));
plot(t(idx), I_max_num, 'ko', 'MarkerSize', 7.5, 'MarkerFaceColor', 'k')

% Marking S_c       
S_c = (gamma)/beta; 
yline(S_c,'--','LineWidth',1.2)

%==========================================================================
% Axis, labels, and title
%==========================================================================
xlabel('Time (arbitrary units)','FontSize', 16);
ylabel('Proportion of Population','FontSize', 16);

R_0 = beta/gamma; % basic reproduction number
R_eff0 = R_0 * y_0(1); % initial effective reproduction number     
        
% Title
line1 = sprintf('SEIR Model for $\\mathcal{R}_0 = %.2f$, $\\mathcal{R}_{eff}(0)=%.2f,$', R_0, R_eff0);
line2 = sprintf('$\\beta=%g, \\gamma=%g, \\varepsilon=%g$', beta, gamma, epsilon);   
title({line1, line2}, 'FontSize', 18);
        
legend('$S$','$E$','$I$','$R$','$I_{max}$','$S_c=\frac{\gamma}{\beta}$','FontSize', 12,'Location','best')

grid on

%==========================================================================
% function
%==========================================================================
function dydt = SEIR_ODE(t, y, beta, gamma, epsilon)
     dydt = zeros(4,1);
     dydt(1) = -beta*y(1)*y(3);
     dydt(2) = beta*y(1)*y(3) - epsilon*y(2);
     dydt(3) = epsilon*y(2) - gamma*y(3);
     dydt(4) = gamma*y(3);
end