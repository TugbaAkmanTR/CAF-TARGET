% This is adapted from the code in the paper
% Marino, Simeone, et al. "A methodology for performing global 
%uncertainty and sensitivity analysis in systems biology." 
% Journal of theoretical biology 254.1 (2008): 178-196.
% The code can be found under the link:
% http://malthus.micro.med.umich.edu/lab/usadata/

clear all;
close all;

set(0, 'defaultaxesfontsize',12)

%% Sample size N
runs=1000;

%% LHS MATRIX  %%
Parameter_settings_LHS_CAF;

%Fitted values
params =[0.001, 0.0397, 0.0001415, 0.221, 29.168, 0.0064, 0.0042,...
    0.016, 0.01, 4.18, 0.0417, 0.001, 7.617, 0.0125, 38.419, 3];

m_1 = params(1);
k1_hat = params(2);
alpha_1 = params(3);
k_2 = params(4);
alpha_2 = params(5);
beta_c = params(6);
mu_1 = params(7);
d_b = params(8);
d_ubc = params(9);
c =params(10);
d_ub = params(11);
m_2 = params(12);
alpha_3 = params(13);
mu_2 = params(14);
d3 = params(15);
r = params(16);

m_1_LHS=LHS_Call(m_1*0.5, m_1, m_1*2, 0 ,runs,'unif'); 
k1_hat_LHS=LHS_Call(k1_hat*0.5, k1_hat, k1_hat*2, 0 ,runs,'unif'); 
alpha_1_LHS=LHS_Call(alpha_1*0.5, alpha_1, alpha_1*2, 0 ,runs,'unif'); 
k_2_LHS=LHS_Call(k_2*0.5, k_2, k_2*2, 0 ,runs,'unif');
alpha_2_LHS=LHS_Call(alpha_2*0.5, alpha_2, alpha_2*2, 0 ,runs,'unif');
beta_c_LHS=LHS_Call(beta_c*0.5, beta_c, beta_c*2, 0 ,runs,'unif');
mu_1_LHS=LHS_Call(mu_1*0.5, mu_1, mu_1*2, 0 ,runs,'unif');
d_b_LHS=LHS_Call(d_b*0.5, d_b, d_b*2, 0 ,runs,'unif');
d_ubc_LHS=LHS_Call(d_ubc*0.5, d_ubc, d_ubc*2, 0 ,runs,'unif');
c_LHS=LHS_Call(c*0.5, c, c*2, 0 ,runs,'unif');
d_ub_LHS=LHS_Call(d_ub*0.5, d_ub, d_ub*2, 0 ,runs,'unif');
m_2_LHS=LHS_Call(m_2*0.5, m_2, m_2*2, 0 ,runs,'unif');
alpha_3_LHS=LHS_Call(alpha_3*0.5, alpha_3, alpha_3*2, 0 ,runs,'unif');
mu_2_LHS=LHS_Call(mu_2*0.5, mu_2, mu_2*2, 0 ,runs,'unif');
d3_LHS=LHS_Call(d3*0.5, d3, d3*2, 0 ,runs,'unif');
r_LHS=LHS_Call(r*0.5, r, r*2, 0 ,runs,'unif');

%% LHS MATRIX and PARAMETER LABELS
LHSmatrix=[m_1_LHS k1_hat_LHS alpha_1_LHS k_2_LHS alpha_2_LHS...
    beta_c_LHS mu_1_LHS d_b_LHS d_ubc_LHS...
c_LHS d_ub_LHS m_2_LHS alpha_3_LHS mu_2_LHS d3_LHS r_LHS];

for x=1:runs %Run solution x times choosing different values
    f=@ODE_LHS_CAF;
    x
    %LHSmatrix(x,:);
    [t,y]=ode15s(@(t,y)f(t,y,LHSmatrix,x,runs),tspan,y0,[]); 
    A=[t y]; % [time y]
 
    
    %% Save only the outputs at the time points of interest [time_points]:
    %% MORE EFFICIENT
    T_lhs(:,x)=A(time_points+1,2);
    ER_lhs(:,x)=A(time_points+1,3);
    E2ER_lhs(:,x)=A(time_points+1,4);
    CAF_lhs(:,x)=A(time_points+1,5);
    
end

%% Save the workspace
save Model_LHS_CAF.mat;
% CALCULATE PRCC

% set( 0, 'DefaultTextFontName', 'times' );
% set( 0, 'DefaultAxesFontName', 'times' );
% set( 0, 'DefaultTextFontSize', [20] );
% set( 0, 'DefaultAxesFontSize', [20] );
% set( 0, 'DefaultLineLineWidth', [2] ); % default is 1
% set( 0, 'DefaultLineMarkerSize',[8] ); % default is 6


alphaa=0.5;
% PRCC for C(t)
%PRCC_PLOT(LHSmatrix, I2_lhs,4,PRCC_var,y_var_label(1))

for i=1:length(time_points)
    [prcc sign sign_label]=PRCC(LHSmatrix, T_lhs,i, PRCC_var,alphaa);
    prcc_multiple_T(i,:)=prcc;
    [prcc sign sign_label]=PRCC(LHSmatrix, ER_lhs,i, PRCC_var,alphaa);
    prcc_multiple_ER(i,:)=prcc;
    [prcc sign sign_label]=PRCC(LHSmatrix, E2ER_lhs,i, PRCC_var,alphaa);
    prcc_multiple_E2ER(i,:)=prcc;
    [prcc sign sign_label]=PRCC(LHSmatrix, CAF_lhs,i, PRCC_var,alphaa);
    prcc_multiple_CAF(i,:)=prcc;
end

figure(22)
set(0, 'defaultaxesfontsize',12)
colormap(sky);
b = bar(prcc_multiple_T);
legend('m_1', 'k_1^{hat}', '\alpha_1', 'k_2', '\alpha_2', '\beta_c', '\mu_1',...
    'd_b', 'd_{ub,c}','c', 'd_{ub}', 'm_2',...
    '\alpha_3', '\mu_2', 'd_3', 'r'...
    ,'Location','southoutside','Orientation','horizontal')
%xlabel('Time points')
%xt = get(gca, 'XTick');
%set(gca, 'XTick', xt, 'XTickLabel',  {'Day 40' 'Day 80' })
%yd = get(hBar, 'YData');
ylabel('PRCC - T(t)')
%colormap summer
%colormap lines
%view([90 -90])
grid on
grid minor

%%

%% Sensitivity analysis bubble plot

% Sensitivities
S_time1 = [prcc_multiple_T(1,:);prcc_multiple_ER(1,:);...
    prcc_multiple_E2ER(1,:); prcc_multiple_CAF(1,:)];

S_time2 = [prcc_multiple_T(2,:);prcc_multiple_ER(2,:);...
    prcc_multiple_E2ER(2,:); prcc_multiple_CAF(2,:)];

% Variable and parameter labels
varNames = {'T','ER','E2ER','F'};


paramNames = {'$m_1$', '$\hat{k}_1$', '$\alpha_1$', '$k_2$', ...
    '$\alpha_2$', '$\beta_c$', '$\mu_1$', '$d_b$', ...
    '$d_{ub,c}$', '$c$', '$d_{ub}$', '$m_2$', ...
    '$\alpha_3$', '$\mu_2$', '$d_3$', '$\hat{r}$'};

% Coordinates
[nVars,nParams] = size(S_time1 );
[X,Y] = meshgrid(1:nParams,1:nVars);

% Bubble sizes
bubbleSize = 200 + 400*abs(S_time1)/max(abs(S_time1(:)));

% Create figure
figure('Color','w','Position',[100 100 1200 400]);

subplot(2,1,1)
scatter(X(:),Y(:),bubbleSize(:),S_time2(:),'filled');

% Colormap and colorbar
colormap(jet);
cb = colorbar;
clim([-1 1]);
ylabel(cb,'Sensitivities');

% Axes formatting
set(gca,'YDir','reverse',...
    'XTick',1:nParams,...
    'XTickLabel',paramNames,...
    'YTick',1:nVars,...
    'YTickLabel',varNames,...
    'TickLabelInterpreter','latex',...
    'FontSize',18,...
    'LineWidth',1);

xtickangle(45);
xlim([0.5 nParams+0.5]);
ylim([0.5 nVars+0.5]);

xlabel('Parameters', 'FontSize',18);
ylabel('Model variables', 'FontSize',18);
text(-0.12, 1.06, 'a)', 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold')
%title(sprintf('Sensitivity analysis via PRCC at time point t = %d', time_points(1)));

grid on;
box on;

subplot(2,1,2)
%figure('Color','w','Position',[100 100 1200 400]);
scatter(X(:),Y(:),bubbleSize(:),S_time2(:),'filled');

% Colormap and colorbar
colormap(jet);
cb = colorbar;
clim([-1 1]);
ylabel(cb,'Sensitivities');

% Axes formatting
set(gca,'YDir','reverse',...
    'XTick',1:nParams,...
    'XTickLabel',paramNames,...
    'YTick',1:nVars,...
    'YTickLabel',varNames,...
    'TickLabelInterpreter','latex',...
    'FontSize',18,...
    'LineWidth',1);

xtickangle(45);
xlim([0.5 nParams+0.5]);
ylim([0.5 nVars+0.5]);

xlabel('Parameters', 'FontSize',18);
ylabel('Model variables', 'FontSize',18);
text(-0.12, 1.06, 'b)', 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold')
%title(sprintf('Sensitivity analysis via PRCC at time point t = %d', time_points(2)));

grid on;
box on;
set(gcf, 'Units', 'centimeters', 'Position', [2 2 30 10])
exportgraphics(gcf, 'Figure_17.pdf', 'ContentType', 'vector')
