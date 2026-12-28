%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Script to simulate constant CAF-targeted treatment
%
% Author: Tuğba Akman Date: Nov 2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Data are taken from
% Reid, S. E., Pantaleo, J., Bolivar, P., Bocci, M., Sjölund, J., Morsing,
% M., ... & Pietras, K. (2024). %Cancer-associated fibroblasts rewire
% the estrogen receptor response in luminal breast cancer, enabling
%estrogen independence. Oncogene, 43(15), 1113-1126.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function main()

close all
clear
clc
format long

set(0, 'defaultaxesfontsize',16)

global Eq

% Get parameters and the data
Eq = get_parameters();

% Initial conditions
%r_choices= [ 1/3, 1, 2, 4];
r_choices = 3;
for jjj=1:1

    r = r_choices(jjj);

    ss = 0.99; %strength of treatment

    Eq.init_CAF = Eq.init_Tumor/r;
    initx = [Eq.init_Tumor, Eq.init_ER, Eq.init_E2ER, Eq.init_CAF];
    
    % Time discretization
    t0=0;                   % initial time
    tf = 160;                % final time
    Interval=tf*4;           % Number of subintervals
    dt = (tf-t0)/Interval; % Temporal increment
    Tu=t0:(1*dt):tf;        % ınterpolation points
    options = odeset('RelTol',1e-6,'AbsTol',1e-6);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Uncontrolled case - No treatment
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    i=1; % one mouse only
    % Allocate
    u1=zeros(size(Tu))';
    u2=zeros(size(Tu))';
    u3=zeros(size(Tu))';

    % Solve the ODE
    [~,X] = ode15s(@(t,x) stateEq_highE2(t,x,u1,u2,u3,Tu), Tu, initx, options);

    MCF7_with_CAF2_high_dose(:,i) = X(:,1);
    ER_with_CAF2_high_dose(:,i) = X(:,2);
    E2ER_with_CAF2_high_dose(:,i) = X(:,3);
    CAF2_with_CAF2_high_dose(:,i) = X(:,4);

    %% Get ready for treatment
    % Find the first nonzero volume in the data to start treatment
    vec = Eq.y_data_with_CAF2_high_dose(i,:) ;
    first_nonzero_idx = find(vec~= 0, 1, 'first'); % Returns the first index where vec is nonzero
    first_nonzero_val = vec(first_nonzero_idx); % Get the value

    Eq.threshold(i) = first_nonzero_val;

    % Time discretization for intervention
    %index_treatment(i) = min(find(MCF7_with_CAF2_high_dose(:,i) >= Eq.threshold(i) ))
    index_treatment(i) = min(find(Tu == 45));
    t0_treatment = Tu(index_treatment(i));

    %index_treatment(i) = first_nonzero_idx;
    %t0_treatment  = t_data_high_dose(first_nonzero_idx);
    t0=t0_treatment;                   % initial time

    tf = 160;                % final time
    Interval=tf*4;           % Number of subintervals
    dt = (tf-t0)/Interval; % Temporal increment
    Tu_treatment(:,i)=t0:(1*dt):tf;        % ınterpolation points
    Tu_treatment_on(:,i)=t0:(1*dt):60;     % ınterpolation points


    initx_treatment = [MCF7_with_CAF2_high_dose(index_treatment(i),i),ER_with_CAF2_high_dose(index_treatment(i),i),...
        E2ER_with_CAF2_high_dose(index_treatment(i),i),CAF2_with_CAF2_high_dose(index_treatment(i),i)];

    clear index_treatment %t0_treatment

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Type I
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % solve the state eqn forward
    u1=0*ones(size(Tu_treatment(:,i)))+ss;
    u2=0*ones(size(Tu_treatment(:,i)));
    u3=0*ones(size(Tu_treatment(:,i)));

    [TxCD,XCD] = ode15s(@(t,x)stateEq_highE2(t,x,u1,u2,u3,Tu), Tu_treatment(:,i), initx_treatment, options);

    MCF7_with_CAF2_high_dose_control_TypeI(:,i) = XCD(:,1);
    ER_with_CAF2_high_dose_control_TypeI(:,i) = XCD(:,2);
    E2ER_with_CAF2_high_dose_control_TypeI(:,i) = XCD(:,3);
    CAF2_with_CAF2_high_dose_control_TypeI(:,i) = XCD(:,4);

    u1_high_dose_control_TypeI(:,i) = u1;

    [Ju1,P1u1,P2u1]=cost_u1(TxCD,MCF7_with_CAF2_high_dose_control_TypeI,u1,u1);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Type II
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Allocate for uncontrolled case - MUST BE EQUAL TO ZERO!!!!
    u1=0*ones(size(Tu_treatment(:,i)));
    u2=0*ones(size(Tu_treatment(:,i)))+ss;
    u3=0*ones(size(Tu_treatment(:,i)));

    % solve the state eqn forward
    [~,XCD] = ode15s(@(t,x)stateEq_highE2(t,x,u1,u2,u3,Tu), Tu_treatment(:,i), initx_treatment, options);

    MCF7_with_CAF2_high_dose_control_TypeII(:,i) = XCD(:,1);
    ER_with_CAF2_high_dose_control_TypeII(:,i) = XCD(:,2);
    E2ER_with_CAF2_high_dose_control_TypeII(:,i) = XCD(:,3);
    CAF2_with_CAF2_high_dose_control_TypeII(:,i) = XCD(:,4);

    u2_high_dose_control_TypeII(:,i) = u2;

    [Ju2,P1u2,P2u2]=cost_u2(TxCD,MCF7_with_CAF2_high_dose_control_TypeII,u2,u2);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Type III
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Allocate for uncontrolled case - MUST BE EQUAL TO ZERO!!!!
    u1=0*ones(size(Tu_treatment(:,i)));
    u2=0*ones(size(Tu_treatment(:,i)));
    u3=0*ones(size(Tu_treatment(:,i)));
    u3(1:size(Tu_treatment_on(:,i))) = ss*ones(size(Tu_treatment_on(:,i)));

    % solve the state eqn forward
    [~,XCD] = ode15s(@(t,x)stateEq_highE2(t,x,u1,u2,u3,Tu), Tu_treatment(:,i), initx_treatment, options);

    MCF7_with_CAF2_high_dose_control_TypeIII(:,i) = XCD(:,1);
    ER_with_CAF2_high_dose_control_TypeIII(:,i) = XCD(:,2);
    E2ER_with_CAF2_high_dose_control_TypeIII(:,i) = XCD(:,3);
    CAF2_with_CAF2_high_dose_control_TypeIII(:,i) = XCD(:,4);

    u3_high_dose_control_TypeIII(:,i) = u3;

    [Ju3,P1u3,P2u3]=cost_u3(TxCD,MCF7_with_CAF2_high_dose_control_TypeIII,u3,u3);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Type I + III
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Allocate for uncontrolled case - MUST BE EQUAL TO ZERO!!!!
    u1=0*ones(size(Tu_treatment(:,i)))+ss;
    u2=0*ones(size(Tu_treatment(:,i)));
    u3=0*ones(size(Tu_treatment(:,i)));
    u3(1:size(Tu_treatment_on(:,i))) = ss*ones(size(Tu_treatment_on(:,i)));

    % solve the state eqn forward
    [~,XCD] = ode15s(@(t,x)stateEq_highE2(t,x,u1,u2,u3,Tu), Tu_treatment(:,i), initx_treatment, options);

    MCF7_with_CAF2_high_dose_control_TypeI_III(:,i) = XCD(:,1);
    ER_with_CAF2_high_dose_control_TypeI_III(:,i) = XCD(:,2);
    E2ER_with_CAF2_high_dose_control_TypeI_III(:,i) = XCD(:,3);
    CAF2_with_CAF2_high_dose_control_TypeI_III(:,i) = XCD(:,4);

    u1_high_dose_control_TypeI_III(:,i) = u1;
    u3_high_dose_control_TypeI_III(:,i) = u3;

    [Ju1u3,P1u1u3,P2u1u3]=cost_u1_u3(TxCD,MCF7_with_CAF2_high_dose_control_TypeI_III,u1,u3);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Type II + III
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Allocate for uncontrolled case - MUST BE EQUAL TO ZERO!!!!
    u1=0*ones(size(Tu_treatment(:,i)));
    u2=0*ones(size(Tu_treatment(:,i)))+ss;
    u3=0*ones(size(Tu_treatment(:,i)));
    u3(1:size(Tu_treatment_on(:,i))) = ss*ones(size(Tu_treatment_on(:,i)));

    % solve the state eqn forward
    [~,XCD] = ode15s(@(t,x)stateEq_highE2(t,x,u1,u2,u3,Tu), Tu_treatment(:,i), initx_treatment, options);

    MCF7_with_CAF2_high_dose_control_TypeII_III(:,i) = XCD(:,1);
    ER_with_CAF2_high_dose_control_TypeII_III(:,i) = XCD(:,2);
    E2ER_with_CAF2_high_dose_control_TypeII_III(:,i) = XCD(:,3);
    CAF2_with_CAF2_high_dose_control_TypeII_III(:,i) = XCD(:,4);

    [Ju2u3,P1u2u3,P2u2u3]=cost_u2_u3(TxCD,MCF7_with_CAF2_high_dose_control_TypeII_III,u2,u3);

    %%
    Percentage_change_TypeI = 100*(1/MCF7_with_CAF2_high_dose(end,1))* (MCF7_with_CAF2_high_dose(end,1)-MCF7_with_CAF2_high_dose_control_TypeI(end,1));
    Percentage_change_TypeII = 100*(1/MCF7_with_CAF2_high_dose(end,1))* (MCF7_with_CAF2_high_dose(end,1)-MCF7_with_CAF2_high_dose_control_TypeII(end,1));
    Percentage_change_TypeIII = 100*(1/MCF7_with_CAF2_high_dose(end,1))*(MCF7_with_CAF2_high_dose(end,1)- MCF7_with_CAF2_high_dose_control_TypeIII(end,1));
    Percentage_change_TypeI_III = 100*(1/MCF7_with_CAF2_high_dose(end,1))*(MCF7_with_CAF2_high_dose(end,1)- MCF7_with_CAF2_high_dose_control_TypeI_III(end,1));
    Percentage_change_TypeII_III = 100*(1/MCF7_with_CAF2_high_dose(end,1))* (MCF7_with_CAF2_high_dose(end,1)-MCF7_with_CAF2_high_dose_control_TypeII_III(end,1));

    % Treatment type in each row
    Jhigh = [Ju1; Ju2; Ju3; Ju1u3;Ju2u3];
    J1high = [P1u1; P1u2; P1u3; P1u1u3; P1u2u3];
    J2high = [P2u1; P2u2; P2u3; P2u1u3; P2u2u3];
    pct_change_high = [Percentage_change_TypeI, Percentage_change_TypeII, Percentage_change_TypeIII,...
        Percentage_change_TypeI_III,Percentage_change_TypeII_III];

    %%
    % Save to a .mat file
    sss = 100*ss;
    filename = sprintf('High_dose_constant_E2_results_r%s_strc%d_t0%d.mat', ...
        strrep(num2str(r),'.','p'), sss, t0_treatment);
    save(filename, 'J1high', 'J2high', 'Jhigh',...
        'pct_change_high')

    % Define type labels for output/tables
    types = {'Type I'; 'Type II'; 'Type III'; 'Type I+III'; 'Type II+III'};

    % Print
    fprintf('=============================================================\n');
    fprintf('--- Constant treatment ---\n');
    fprintf('=============================================================\n');
    fprintf('--- Inhibition: %d%%\n', 100*ss);
    fprintf('=============================================================\n');
    fprintf('--- HIGH DOSE of E2 ---\n');
    fprintf('=============================================================\n');
    fprintf('--- Day to start treatment is: %d\n', t0_treatment);
    fprintf('=============================================================\n');
    fprintf('The current value of r = T0/CAF0 is: %d\n', r);
    fprintf('=============================================================\n');
    fprintf('%-12s | %-10s | %-10s | %-10s | %-15s\n', 'Type', 'J1', 'J2', 'J', 'Percantange reduction (%)');
    fprintf('-------------------------------------------------------------\n');

    for i = 1:length(types)
        fprintf('%-12s | %10.3f | %10.3f | %10.3f | %15.4f\n', ...
            types{i}, J1high(i), J2high(i), Jhigh(i), pct_change_high(i));
    end
    fprintf('=============================================================\n\n');

end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Plots
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%
%%Treatment
figure(400)
plot(Tu,MCF7_with_CAF2_high_dose(:,1), '-b','LineWidth',5);
hold on
plot(Tu_treatment(:,1),MCF7_with_CAF2_high_dose_control_TypeI(:,1), '-o','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),MCF7_with_CAF2_high_dose_control_TypeII(:,1), '-s','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6,'LineWidth',2);
hold on
plot(Tu_treatment(:,1),MCF7_with_CAF2_high_dose_control_TypeIII(:,1), '-^','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6,'LineWidth',2);
hold on
plot(Tu_treatment(:,1),MCF7_with_CAF2_high_dose_control_TypeI_III(:,1), '-d','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6,'LineWidth',2);
hold on
plot(Tu_treatment(:,1),MCF7_with_CAF2_high_dose_control_TypeII_III(:,1), '-v','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6,'LineWidth',2);
hold on
xline(Tu_treatment(1,1), '--r', 'Treatment starts', 'LabelOrientation', 'horizontal', ...
    'LabelVerticalAlignment', 'top', 'LineWidth', 2);
xline(60, '-.b', 'E2 supply ends', 'LabelOrientation', 'horizontal', ...
    'LabelVerticalAlignment', 'middle', 'LineWidth', 1);
legend('No treatment','Treatment - Type I','Treatment - Type II','Treatment - Type III','Treatment - Type I+III', 'Treatment - Type II+III','location', 'northwest',  'FontSize', 12)
%title('T(t)','fontweight','normal','fontsize',18)
%sgtitle('Constant treatment - High dose E2','fontsize',16)
xlabel('t','fontweight','normal','fontsize',16)
ylabel('T(t)','fontweight','normal','fontsize',16)
grid on
xlim([0,160])
ylim([0,300])
fig = gcf;
fig.PaperPositionMode = 'auto';
fig_pos = fig.PaperPosition;
fig.PaperSize = [fig_pos(3) fig_pos(4)];


figure(412)
subplot(2,2,1)
plot(Tu,MCF7_with_CAF2_high_dose(:,1), '-b','LineWidth',5);
hold on
plot(Tu_treatment(:,1),MCF7_with_CAF2_high_dose_control_TypeI(:,1), '-o','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),MCF7_with_CAF2_high_dose_control_TypeII(:,1), '-s','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6,'LineWidth',2);
hold on
plot(Tu_treatment(:,1),MCF7_with_CAF2_high_dose_control_TypeIII(:,1), '-^','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6,'LineWidth',2);
hold on
plot(Tu_treatment(:,1),MCF7_with_CAF2_high_dose_control_TypeI_III(:,1), '-d','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6,'LineWidth',2);
hold on
plot(Tu_treatment(:,1),MCF7_with_CAF2_high_dose_control_TypeII_III(:,1), '-v','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6,'LineWidth',2);
hold on
xline(Tu_treatment(1,1), '--r', 'Treatment starts', 'LabelOrientation', 'horizontal', ...
    'LabelVerticalAlignment', 'top', 'LineWidth', 2);
xline(60, '-.b', 'E2 supply ends', 'LabelOrientation', 'horizontal', ...
    'LabelVerticalAlignment', 'middle', 'LineWidth', 1);
legend('No treatment','Treatment - Type I','Treatment - Type II','Treatment - Type III','Treatment - Type I+III', 'Treatment - Type II+III','location', 'northwest',  'FontSize', 10)
%sgtitle('Constant treatment - High dose E2','fontsize',18)
xlabel('t','fontweight','normal','fontsize',18)
ylabel('T(t)','fontweight','normal','fontsize',18)
grid on
xlim([0,160])
fig = gcf;
fig.PaperPositionMode = 'auto';
fig_pos = fig.PaperPosition;
fig.PaperSize = [fig_pos(3) fig_pos(4)];

subplot(2,2,2)
plot(Tu,ER_with_CAF2_high_dose(:,1), '-b','LineWidth',5);
hold on
plot(Tu_treatment(:,1),ER_with_CAF2_high_dose_control_TypeI(:,1), '-o','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),ER_with_CAF2_high_dose_control_TypeII(:,1), '-s','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),ER_with_CAF2_high_dose_control_TypeIII(:,1), '-^','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),ER_with_CAF2_high_dose_control_TypeI_III(:,1), '-d','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),ER_with_CAF2_high_dose_control_TypeII_III(:,1), '-v','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
xline(Tu_treatment(1,1), '--r', 'LineWidth', 2);
xline(60, '-.b', 'LineWidth', 1);
xlabel('t','fontweight','normal','fontsize',18)
ylabel('ER(t)','fontweight','normal','fontsize',18)
grid on
xlim([0,160])
fig = gcf;
fig.PaperPositionMode = 'auto';
fig_pos = fig.PaperPosition;
fig.PaperSize = [fig_pos(3) fig_pos(4)];

subplot(2,2,3)
plot(Tu,E2ER_with_CAF2_high_dose(:,1), '-b','LineWidth',5);
hold on
plot(Tu_treatment(:,1),E2ER_with_CAF2_high_dose_control_TypeI(:,1), '-o','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),E2ER_with_CAF2_high_dose_control_TypeII(:,1), '-s','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),E2ER_with_CAF2_high_dose_control_TypeIII(:,1), '-^','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),E2ER_with_CAF2_high_dose_control_TypeI_III(:,1), '-d','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),E2ER_with_CAF2_high_dose_control_TypeII_III(:,1), '-v','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
xline(Tu_treatment(1,1), '--r', 'LineWidth', 2);
xline(60, '-.b', 'LineWidth', 1);
xlabel('t','fontweight','normal','fontsize',18)
ylabel('E2ER(t)','fontweight','normal','fontsize',18)
grid on
xlim([0,160])
fig = gcf;
fig.PaperPositionMode = 'auto';
fig_pos = fig.PaperPosition;
fig.PaperSize = [fig_pos(3) fig_pos(4)];

subplot(2,2,4)
plot(Tu,CAF2_with_CAF2_high_dose(:,1), '-b','LineWidth',5);
hold on
plot(Tu_treatment(:,1),CAF2_with_CAF2_high_dose_control_TypeI(:,1), '-o','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),CAF2_with_CAF2_high_dose_control_TypeII(:,1), '-s','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),CAF2_with_CAF2_high_dose_control_TypeIII(:,1), '-^','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),CAF2_with_CAF2_high_dose_control_TypeI_III(:,1), '-d','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
hold on
plot(Tu_treatment(:,1),CAF2_with_CAF2_high_dose_control_TypeII_III(:,1), '-v','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
xline(Tu_treatment(1,1), '--r', 'LineWidth', 2);
xline(60, '-.b', 'LineWidth', 1);
xlabel('t','fontweight','normal','fontsize',18)
ylabel('F(t)','fontweight','normal','fontsize',18)
grid on
xlim([0,160])
fig = gcf;
fig.PaperPositionMode = 'auto';
fig_pos = fig.PaperPosition;
fig.PaperSize = [fig_pos(3) fig_pos(4)];

drawnow
ax = findall(gcf, 'Type', 'axes', 'Visible', 'on');
pos = vertcat(ax.Position);
[~, order] = sortrows([-round(pos(:,2),2), round(pos(:,1),2)]);
ax = ax(order);

for k = 1:numel(ax)
    text(ax(k), -0.14, 1.08, [char('a'+k-1) ')'], ...
        'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold')
end


end

%Sub-functions to compute J
function [Ju1u3,P1,P2]=cost_u1_u3(Tx,X,u1,u3)
global Eq

P1 = trapz(Tx,X(:,1));
P2 = Eq.weight1*0.5*trapz(Tx,u1.^2) + Eq.weight4*0.5*trapz(Tx,u1)...
    +Eq.weight3*0.5*trapz(Tx,u3.^2) + Eq.weight6*0.5*trapz(Tx,u3);
Ju1u3=P1 + P2;
end

function [Ju2u3,P1,P2]=cost_u2_u3(Tx,X,u2,u3)
global Eq

P1 = trapz(Tx,X(:,1));
P2 = Eq.weight2*0.5*trapz(Tx,u2.^2) + Eq.weight5*0.5*trapz(Tx,u2)...
    + Eq.weight3*0.5*trapz(Tx,u3.^2) + Eq.weight6*0.5*trapz(Tx,u3);
Ju2u3=P1 + P2;
end

function [Ju1,P1,P2]=cost_u1(Tx,X,u1,u2)
global Eq

P1 = trapz(Tx,X(:,1));
P2 = Eq.weight1*0.5*trapz(Tx,u1.^2) + Eq.weight4*0.5*trapz(Tx,u1);
Ju1=P1 + P2;
end

function [Ju2,P1,P2]=cost_u2(Tx,X,u2,u1)
global Eq

P1 = trapz(Tx,X(:,1));
P2 = Eq.weight2*0.5*trapz(Tx,u2.^2) + Eq.weight5*0.5*trapz(Tx,u2);
Ju2=P1 + P2;
end

function [Ju3,P1,P2]=cost_u3(Tx,X,u3,u1)
global Eq

P1 = trapz(Tx,X(:,1));
P2 = Eq.weight3*0.5*trapz(Tx,u3.^2) + Eq.weight6*0.5*trapz(Tx,u3);
Ju3=P1 + P2;
end
