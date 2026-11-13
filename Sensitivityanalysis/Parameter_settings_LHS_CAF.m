% PARAMETER BASELINE VALUES


%Fitted values
params =[0.001, 0.0397, 0.0001415, 0.221, 29.168, 0.0064, 0.0042,...
    0.016, 0.01, 4.18, 0.0417, 0.001, 7.617, 0.0125, 38.419, 3];

% Parameter Labels 
PRCC_var={'m_1', '$\hat{k}_1$', '\alpha_1', 'k_2', '\alpha_2', '\beta_c', '\mu_1',...
    'd_b', 'd_{ub,c}','c', 'd_{ub}', 'm_2',...
    '\alpha_3', '\mu_2', 'd_3', '$\hat{r}$'};%
y_var_label={'m_1', '$\hat{k}_1$', '\alpha_1', 'k_2', '\alpha_2', '\beta_c', '\mu_1',...
    'd_b', 'd_{ub,c}','c', 'd_{ub}', 'm_2',...
    '\alpha_3', '\mu_2', 'd_3', '$\hat{r}$','Interpreter','latex'};%

%% TIME SPAN OF THE SIMULATION
t_end=100; % length of the simulations
tspan=(0:1:t_end);   % time points where the output is calculated
time_points=[50, 90]; % time points of interest for the US analysis

% INITIAL CONDITION FOR THE ODE MODEL
y0  = [0.5, 1.3e-04, 0.000026, 1.5];

% Variables Labels
y_var_label={'T','ER','E2ER','F'};
