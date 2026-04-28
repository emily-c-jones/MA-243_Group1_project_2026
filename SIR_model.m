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

% and for the appendix,

% beta = 3
% gamma = 1

% beta = 3
% gamma = 4
%==========================================================================

beta = 5; % transmission rate
gamma = 2; % recovery rate

y_0 = [0.90 0.1 0]; % [S0, I0, R0]

tspan = [0 10]; % Time interval 
             
[t, y] = ode45(@(t,y) SIR_ODE(t, y, beta, gamma), tspan, y_0);

%==========================================================================
% Plotting
%==========================================================================
figure(1)
plot(t, y, 'LineWidth', 1.5)
hold on
%ylim([0 2.5])

% Marking S_c       
S_c = gamma/beta;
yline(S_c,'--','LineWidth',1.2)

% Numerical I_max
[I_max_num, idx] = max(y(:,2));

% Analytical I_max
S0 = y_0(1);
I0 = y_0(2);
R_0 = beta / gamma; % basic reproduction number
R_eff0 = R_0 * y_0(1); % initial effective reproduction number

if R_0 <= 1
    I_max_ana = I0;
else
    % The formula for the peak of the I curve
    I_max_ana = I0 + S0 - S_c + S_c * log(S_c / S0);
end

% Mark Numerical I_max
plot(t(idx), I_max_num, 'ko', 'MarkerSize', 7.5, 'MarkerFaceColor', 'k')

% Mark Analytical I_max 
yline(I_max_ana, 'm--', 'LineWidth',1.2)

%==========================================================================
% Axis, labels, and title
%==========================================================================
xlabel('Time (arbitrary units)','FontSize', 16);
ylabel('Proportion of Population','FontSize', 16);

% Title       
line1 = sprintf('SIR Model for $\\mathcal{R}_0 = %.2f$, $\\mathcal{R}_{eff}(0)=%.2f,$', R_0, R_eff0);
line2 = sprintf('$\\beta=%g, \\gamma=%g$',beta, gamma);     
title({line1, line2}, 'FontSize', 18);
        
legend('$S$','$I$','$R$','$S_c=\frac{\gamma}{\beta}$','Numerical $I_{max}$','Analytical $I_{max}$ (value)','fontsize',12,'Location','best')

grid on

%==========================================================================
% function
%==========================================================================
function dydt = SIR_ODE(t, y, beta, gamma)
     dydt = zeros(3,1);
     dydt(1) = -beta*y(1)*y(2);
     dydt(2) = beta*y(1)*y(2) - gamma*y(2);
     dydt(3) = gamma*y(2);
end