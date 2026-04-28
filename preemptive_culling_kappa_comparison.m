clear; close all; clc; 

set(groot,'defaultAxesTickLabelInterpreter','latex'); 
set(groot,'defaulttextinterpreter','latex'); 
set(groot,'defaultLegendInterpreter','latex'); 
%==========================================================================        
% Parameters
%==========================================================================
beta = 5; % transmission rate
gamma = 2; % recovery rate
kappa_vals = [0, 1, 2]; % multiple values
        
y_0 = [0.90 0.1 0]; % [S0, I0, R0]

tspan = [0 10]; % Time interval 
             
%==========================================================================
% Plotting
%==========================================================================
figure(1);
hold on

for kappa = kappa_vals
    [t, y] = ode45(@(t,y) preemp_cull_ODE(t, y, beta, gamma, kappa), tspan, y_0);
    
    plot(t, y(:,2), 'LineWidth', 1.8) 
end

xlabel('Time (arbitrary units)','FontSize', 16);
ylabel('Infected $I(t)$','FontSize', 16);

legend('$\kappa=0$','$\kappa=1$','$\kappa=2$','FontSize', 16,'Location','northeast')

title({'Pre-emptive Culling: Effect of Multiple $\kappa$ on $I(t)$','$\beta=5, \ \gamma=2$'}, 'FontSize', 18)

grid on

%==========================================================================
% Function
%==========================================================================
function dydt = preemp_cull_ODE(t, y, beta, gamma, kappa)
     dydt = zeros(3,1);
     dydt(1) = -beta*y(1)*y(2) - kappa*y(1);
     dydt(2) = beta*y(1)*y(2) - gamma*y(2);
     dydt(3) = gamma*y(2) + kappa*y(1);
end