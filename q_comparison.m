clear; close all; clc; 

set(groot,'defaultAxesTickLabelInterpreter','latex'); 
set(groot,'defaulttextinterpreter','latex'); 
set(groot,'defaultLegendInterpreter','latex'); 
%==========================================================================        
% Parameters
%==========================================================================
beta = 5; % transmission rate
gamma = 2; % recovery rate
q_vals = [0, 1, 2];   % multiple values
        
y_0 = [0.90 0.1 0]; % [S0, I0, R0]

tspan = [0 10]; % Time interval 
             
%==========================================================================
% Plotting
%==========================================================================
figure(1);
hold on

for q = q_vals
    [t, y] = ode45(@(t,y) q_compare_ODE(t, y, beta, gamma, q), tspan, y_0);
    
    plot(t, y(:,2), 'LineWidth', 1.8) 
end

xlabel('Time (arbitrary units)','FontSize', 16);
ylabel('Infected $I(t)$','FontSize', 16);

legend('$q=0$','$q=1$','$q=2$','FontSize', 16,'Location','northeast')

title({'Quarantine: Effect of Multiple $q$ on $I(t)$', '$\beta=5, \ \gamma=2$'}, 'FontSize', 18)

grid on

%==========================================================================
% function
%==========================================================================
function dydt = q_compare_ODE(t, y, beta, gamma, q)
     dydt = zeros(3,1);
     dydt(1) = -beta*y(1)*y(2);
     dydt(2) = beta*y(1)*y(2) - (gamma + q)*y(2);
     dydt(3) = (gamma + q)*y(2);
end