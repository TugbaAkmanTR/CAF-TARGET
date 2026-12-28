%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Script to simulate optimal CAF-targeted treatment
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
clc
format long

set(0, 'defaultaxesfontsize',16)

global Eq

% Get parameters and the data
Eq = get_parameters();

% Initial conditions
r_choices= [ 1/3, 1, 2, 4];

for jjj=1:1
    r = r_choices(jjj);

    Eq.init_CAF = Eq.init_Tumor/r;
    initx = [Eq.init_Tumor, Eq.init_ER, Eq.init_E2ER, Eq.init_CAF];

    % Time discretization
    t0=0;                   % initial time
    tf = 160;                % final time
    Interval=tf*4;           % Number of subintervals
    dt = (tf-t0)/Interval; % Temporal increment
    Tu=t0:(1*dt):tf;        % ınterpolation points
    toll = 4e-5;
    options = odeset('RelTol',1e-6,'AbsTol',1e-6);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Uncontrolled case - No treatment
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    i = 1; % one mouse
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

    initx_treatment = [MCF7_with_CAF2_high_dose(index_treatment(i),i),ER_with_CAF2_high_dose(index_treatment(i),i),...
        E2ER_with_CAF2_high_dose(index_treatment(i),i),CAF2_with_CAF2_high_dose(index_treatment(i),i)];

    clear index_treatment

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Type I
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    options = odeset('RelTol',1e-6,'AbsTol',1e-6);

    initx=initx_treatment'; % IC for state
    initlambda=[0,0,0,0]';                  % FC for adjoint

    u1=0*ones(size(Tu_treatment(:,i)))+0;
    u2=0*ones(size(Tu_treatment(:,i)));
    u3=0*ones(size(Tu_treatment(:,i)));

    theta_convex=linspace(0.01,0.99,100);

    lambda1=zeros(size(Tu_treatment(:,i)));
    lambda2=zeros(size(Tu_treatment(:,i)));
    lambda3=zeros(size(Tu_treatment(:,i)));
    lambda4=zeros(size(Tu_treatment(:,i)));
    x1=zeros(size(Tu_treatment(:,i)));
    x2=zeros(size(Tu_treatment(:,i)));
    x3=zeros(size(Tu_treatment(:,i)));
    x4=zeros(size(Tu_treatment(:,i)));

    % Control constraints
    M1=0;    % Lower bound for control
    M2=0.99; % Upper bound for control

    nn=1; test = 11;
    while(test > toll)

        oldu1 = u1;
        oldx1=x1;
        oldx2=x2;
        oldx3=x3;
        oldx4=x4;
        oldlambda1=lambda1;
        oldlambda2=lambda2;
        oldlambda3=lambda3;
        oldlambda4=lambda4;

        % solve the state eqn forward
        [Tx,X] = ode15s(@(t,x)stateEq_highE2(t,x,u1,u2,u3,Tu), Tu_treatment(:,i), initx, options);

        % solve the adjoint eqn backward
        x1 = X(:,1); x2 = X(:,2); x3 = X(:,3); x4 = X(:,4);
        [Tlambda,Lambda] = ode15s(@(t,lambda) costateEqCD_highE2(t,lambda,u1,u2,u3,Tu_treatment(:,i),x1,x2,x3,x4,Tx), ...
            flip(Tu_treatment(:,i)), initlambda, options);
        lambda1 = Lambda(:,1); lambda2 = Lambda(:,2); lambda3 = Lambda(:,3);
        lambda4 = Lambda(:,4);

        % Interpolation
        lambda1 = interp1(Tlambda,lambda1,Tx);
        lambda2 = interp1(Tlambda,lambda2,Tx);
        lambda3 = interp1(Tlambda,lambda3,Tx);
        lambda4 = interp1(Tlambda,lambda4,Tx);


        % Optimality condition
        optCond11 = ((Eq.k1_hat/3).*lambda4.*x4.*(1-Eq.m2*x4).*x1.*(1./(Eq.alpha3 + x1)));
        optCond12 = - Eq.weight4/2;
        optCond1 = (optCond11 + optCond12)/Eq.weight1;

        % Project the control
        u1 = min(M2, max(M1, optCond1));

        % Update the control
        for dd=1:1:length(theta_convex)

            thetaa=theta_convex(dd);
            u1_convex_for_inside(:,dd) = (thetaa)*u1 + (1-thetaa)*oldu1;
            %u2_convex_for_inside(:,dd) = (thetaa)*u2 + (1-thetaa)*oldu2;
            %u3_convex_for_inside(:,dd) = (thetaa)*u3 + (1-thetaa)*oldu3;
            JCD_for_inside(dd)=cost_u1(Tx,X,u1_convex_for_inside(:,dd));

        end

        [JCD_min_for_inside_val, pos_min_for_inside] = min(JCD_for_inside);

        u1_convex_for_inside(:,pos_min_for_inside);
        u1 = u1_convex_for_inside(:,pos_min_for_inside);

        % Stopping criteria on relative error
        temp1 = norm((oldu1 - u1))/norm((u1));
        temp2 = norm((oldx1 - x1))/norm(x1);
        temp3 = norm((oldx2 - x2))/norm(x2);
        temp4 = norm((oldx3 - x3))/norm(x3);
        temp5 = norm((oldx4 - x4))/norm(x4);
        temp6 = norm((oldlambda1 - lambda1))/norm((lambda1));
        temp7 = norm((oldlambda2 - lambda2))/norm((lambda2));
        temp8 = norm((oldlambda3 - lambda3))/norm((lambda3));
        temp9 = norm((oldlambda4 - lambda4))/norm((lambda4));

        test = max(temp1, max(temp2, max( temp3, max( temp4, max(temp5,...
            max(temp6, max(temp7, max(temp8, temp9))))))));

        XCD=X; TxCD=Tx;
        JCD_new(nn)=cost_u1(TxCD,XCD,u1);

        nn=nn+1;

    end

    MCF7_with_CAF2_high_dose_control_TypeI(:,i) = XCD(:,1);
    ER_with_CAF2_high_dose_control_TypeI(:,i) = XCD(:,2);
    E2ER_with_CAF2_high_dose_control_TypeI(:,i) = XCD(:,3);
    CAF2_with_CAF2_high_dose_control_TypeI(:,i) = XCD(:,4);

    u1_high_dose_control_TypeI(:,i) = u1;

    [Ju1,P1u1,P2u1]=cost_u1(TxCD,MCF7_with_CAF2_high_dose_control_TypeI,u1,u1);
    %fprintf('Type I \n');
    %fprintf('J1 = %.3f, J2 = %.3f, J = %.3f \n', P1u1,P2u1,P1u1+P2u1);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Type II
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    options = odeset('RelTol',1e-6,'AbsTol',1e-6);

    initx=initx_treatment'; % IC for state
    initlambda=[0,0,0,0]';                  % FC for adjoint
    u1=0*ones(size(Tu_treatment(:,i)));
    u2=0*ones(size(Tu_treatment(:,i)))+0;
    u3=0*ones(size(Tu_treatment(:,i)));

    theta_convex=linspace(0.01,0.99,100);

    lambda1=zeros(size(Tu_treatment(:,i)));
    lambda2=zeros(size(Tu_treatment(:,i)));
    lambda3=zeros(size(Tu_treatment(:,i)));
    lambda4=zeros(size(Tu_treatment(:,i)));
    x1=zeros(size(Tu_treatment(:,i)));
    x2=zeros(size(Tu_treatment(:,i)));
    x3=zeros(size(Tu_treatment(:,i)));
    x4=zeros(size(Tu_treatment(:,i)));

    % Control constraints
    M1=0;    % Lower bound for control
    M2=0.99; % Upper bound for control

    nn=1; test = 11;
    while(test > toll)

        oldu2 = u2;
        oldx1=x1;
        oldx2=x2;
        oldx3=x3;
        oldx4=x4;
        oldlambda1=lambda1;
        oldlambda2=lambda2;
        oldlambda3=lambda3;
        oldlambda4=lambda4;

        % solve the state eqn forward
        [Tx,X] = ode15s(@(t,x)stateEq_highE2(t,x,u1,u2,u3,Tu), Tu_treatment(:,i), initx, options);

        % solve the adjoint eqn backward
        x1 = X(:,1); x2 = X(:,2); x3 = X(:,3); x4 = X(:,4);
        [Tlambda,Lambda] = ode15s(@(t,lambda) costateEqCD_highE2(t,lambda,u1,u2,u3,Tu_treatment(:,i),x1,x2,x3,x4,Tx), ...
            flip(Tu_treatment(:,i)), initlambda, options);

        lambda1 = Lambda(:,1); lambda2 = Lambda(:,2); lambda3 = Lambda(:,3);
        lambda4 = Lambda(:,4);

        % Interpolation
        lambda1 = interp1(Tlambda,lambda1,Tx);
        lambda2 = interp1(Tlambda,lambda2,Tx);
        lambda3 = interp1(Tlambda,lambda3,Tx);
        lambda4 = interp1(Tlambda,lambda4,Tx);

        % Optimality condition
        optCond21 = (lambda1.*Eq.k2.*x1.*(1-Eq.m1*x1).*x4.*(1./(Eq.alpha2+x4)));
        optCond22 = - Eq.weight5/2;
        optCond2 = (optCond21 + optCond22)/Eq.weight2;

        % Project the control
        u2 = min(M2, max(M1, optCond2));

        % Update the control
        for dd=1:1:length(theta_convex)

            thetaa=theta_convex(dd);
            u2_convex_for_inside(:,dd) = (thetaa)*u2 + (1-thetaa)*oldu2;
            JCD_for_inside(dd)=cost_u2(Tx,X,u2_convex_for_inside(:,dd));

        end

        [JCD_min_for_inside_val, pos_min_for_inside] = min(JCD_for_inside);

        u2_convex_for_inside(:,pos_min_for_inside);
        u2 = u2_convex_for_inside(:,pos_min_for_inside);

        % Stopping criteria on relative error
        temp10 = norm((oldu2 - u2))/norm((u2));
        temp2 = norm((oldx1 - x1))/norm(x1);
        temp3 = norm((oldx2 - x2))/norm(x2);
        temp4 = norm((oldx3 - x3))/norm(x3);
        temp5 = norm((oldx4 - x4))/norm(x4);
        temp6 = norm((oldlambda1 - lambda1))/norm((lambda1));
        temp7 = norm((oldlambda2 - lambda2))/norm((lambda2));
        temp8 = norm((oldlambda3 - lambda3))/norm((lambda3));
        temp9 = norm((oldlambda4 - lambda4))/norm((lambda4));

        test = max(temp10, max(temp2, max( temp3, max( temp4, max(temp5,...
            max(temp6, max(temp7, max(temp8, temp9))))))));

        XCD=X; TxCD=Tx;
        JCD_new(nn)=cost_u2(TxCD,XCD,u2);

        nn=nn+1;

    end

    MCF7_with_CAF2_high_dose_control_TypeII(:,i) = XCD(:,1);
    ER_with_CAF2_high_dose_control_TypeII(:,i) = XCD(:,2);
    E2ER_with_CAF2_high_dose_control_TypeII(:,i) = XCD(:,3);
    CAF2_with_CAF2_high_dose_control_TypeII(:,i) = XCD(:,4);

    u2_high_dose_control_TypeII(:,i) = u2;

    [Ju2,P1u2,P2u2]=cost_u2(TxCD,MCF7_with_CAF2_high_dose_control_TypeII,u2,u2);
    %fprintf('Type II \n');
    %fprintf('J1 = %.3f, J2 = %.3f, J = %.3f \n', P1u2,P2u2,P1u2+P2u2);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Type III
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    options = odeset('RelTol',1e-6,'AbsTol',1e-6);

    initx=initx_treatment'; % IC for state
    initlambda=[0,0,0,0]';                  % FC for adjoint
    %Allocate for uncontrolled case - MUST BE EQUAL TO ZERO!!!!
    u1=0*ones(size(Tu_treatment(:,i)));
    u2=0*ones(size(Tu_treatment(:,i)));
    u3=0*ones(size(Tu_treatment(:,i)))+0;

    theta_convex=linspace(0.01,0.99,100);

    lambda1=zeros(size(Tu_treatment(:,i)));
    lambda2=zeros(size(Tu_treatment(:,i)));
    lambda3=zeros(size(Tu_treatment(:,i)));
    lambda4=zeros(size(Tu_treatment(:,i)));
    x1=zeros(size(Tu_treatment(:,i)));
    x2=zeros(size(Tu_treatment(:,i)));
    x3=zeros(size(Tu_treatment(:,i)));
    x4=zeros(size(Tu_treatment(:,i)));

    % Control constraints
    M1=0;    % Lower bound for control
    M2=0.99; % Upper bound for control

    nn=1; test = 11;
    while(test > toll)

        oldu3 = u3;
        oldx1=x1;
        oldx2=x2;
        oldx3=x3;
        oldx4=x4;
        oldlambda1=lambda1;
        oldlambda2=lambda2;
        oldlambda3=lambda3;
        oldlambda4=lambda4;

        % solve the state eqn forward
        [Tx,X] = ode15s(@(t,x)stateEq_highE2(t,x,u1,u2,u3,Tu), Tu_treatment(:,i), initx, options);

        % solve the adjoint eqn backward
        x1 = X(:,1); x2 = X(:,2); x3 = X(:,3); x4 = X(:,4);
        [Tlambda,Lambda] = ode15s(@(t,lambda) costateEqCD_highE2(t,lambda,u1,u2,u3,Tu_treatment(:,i),x1,x2,x3,x4,Tx), ...
            flip(Tu_treatment(:,i)), initlambda, options);

        lambda1 = Lambda(:,1); lambda2 = Lambda(:,2); lambda3 = Lambda(:,3);
        lambda4 = Lambda(:,4);

        % Interpolation
        lambda1 = interp1(Tlambda,lambda1,Tx);
        lambda2 = interp1(Tlambda,lambda2,Tx);
        lambda3 = interp1(Tlambda,lambda3,Tx);
        lambda4 = interp1(Tlambda,lambda4,Tx);

        %Define E2
        ttt = flip(Tlambda);
        E2 = zeros(size(ttt));
        E2(ttt <= 60) = 0.5;

        % Optimality condition
        optCond31 = (Eq.c*lambda3-lambda2).*Eq.db.*E2.*x2;
        optCond32 = - Eq.weight6/2;
        optCond3 = (optCond31 + optCond32)/Eq.weight3;


        % Project the control
        u3 = min(M2, max(M1, optCond3));

        % Update the control
        for dd=1:1:length(theta_convex)

            thetaa=theta_convex(dd);
            u2_convex_for_inside(:,dd) = (thetaa)*u2 + (1-thetaa)*oldu2;
            u3_convex_for_inside(:,dd) = (thetaa)*u3 + (1-thetaa)*oldu3;
            JCD_for_inside(dd)=cost_u3(Tx,X,u3_convex_for_inside(:,dd));

        end

        [JCD_min_for_inside_val, pos_min_for_inside] = min(JCD_for_inside);

        u3_convex_for_inside(:,pos_min_for_inside);
        u3 = u3_convex_for_inside(:,pos_min_for_inside);


        % Stopping criteria on relative error
        temp11 = norm((oldu3 - u3))/norm((u3));
        temp2 = norm((oldx1 - x1))/norm(x1);
        temp3 = norm((oldx2 - x2))/norm(x2);
        temp4 = norm((oldx3 - x3))/norm(x3);
        temp5 = norm((oldx4 - x4))/norm(x4);
        temp6 = norm((oldlambda1 - lambda1))/norm((lambda1));
        temp7 = norm((oldlambda2 - lambda2))/norm((lambda2));
        temp8 = norm((oldlambda3 - lambda3))/norm((lambda3));
        temp9 = norm((oldlambda4 - lambda4))/norm((lambda4));

        test = max(temp2, max( temp3, max( temp4, max(temp5,...
            max(temp6, max(temp7, max(temp8, max(temp9,temp11))))))));

        XCD=X; TxCD=Tx;
        JCD_new(nn)=cost_u3(TxCD,XCD,u3);

        nn=nn+1;

    end

    MCF7_with_CAF2_high_dose_control_TypeIII(:,i) = XCD(:,1);
    ER_with_CAF2_high_dose_control_TypeIII(:,i) = XCD(:,2);
    E2ER_with_CAF2_high_dose_control_TypeIII(:,i) = XCD(:,3);
    CAF2_with_CAF2_high_dose_control_TypeIII(:,i) = XCD(:,4);

    u3_high_dose_control_TypeIII(:,i) = u3;

    [Ju3,P1u3,P2u3]=cost_u3(TxCD,MCF7_with_CAF2_high_dose_control_TypeIII,u3,u3);
    %fprintf('Type III \n');
    %fprintf('J1 = %.3f, J2 = %.3f, J = %.3f \n', P1u3,P2u3,P1u3+P2u3);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Type I + III
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    options = odeset('RelTol',1e-6,'AbsTol',1e-6);

    initx=initx_treatment'; % IC for state
    initlambda=[0,0,0,0]';                  % FC for adjoint

    u1=0*ones(size(Tu_treatment(:,i)))+0;
    u2=0*ones(size(Tu_treatment(:,i)));
    u3=0*ones(size(Tu_treatment(:,i)))+0;

    theta_convex=linspace(0.01,0.99,100);

    lambda1=zeros(size(Tu_treatment(:,i)));
    lambda2=zeros(size(Tu_treatment(:,i)));
    lambda3=zeros(size(Tu_treatment(:,i)));
    lambda4=zeros(size(Tu_treatment(:,i)));
    x1=zeros(size(Tu_treatment(:,i)));
    x2=zeros(size(Tu_treatment(:,i)));
    x3=zeros(size(Tu_treatment(:,i)));
    x4=zeros(size(Tu_treatment(:,i)));

    % Control constraints
    M1=0;    % Lower bound for control
    M2=0.99; % Upper bound for control

    nn=1; test = 11;
    while(test > toll)

        oldu1 = u1;
        oldu3 = u3;
        oldx1=x1;
        oldx2=x2;
        oldx3=x3;
        oldx4=x4;
        oldlambda1=lambda1;
        oldlambda2=lambda2;
        oldlambda3=lambda3;
        oldlambda4=lambda4;

        % solve the state eqn forward
        [Tx,X] = ode15s(@(t,x)stateEq_highE2(t,x,u1,u2,u3,Tu), Tu_treatment(:,i), initx, options);

        % solve the adjoint eqn backward
        x1 = X(:,1); x2 = X(:,2); x3 = X(:,3); x4 = X(:,4);
        [Tlambda,Lambda] = ode15s(@(t,lambda) costateEqCD_highE2(t,lambda,u1,u2,u3,Tu_treatment(:,i),x1,x2,x3,x4,Tx), ...
            flip(Tu_treatment(:,i)), initlambda, options);

        lambda1 = Lambda(:,1); lambda2 = Lambda(:,2); lambda3 = Lambda(:,3);
        lambda4 = Lambda(:,4);

        % Interpolation
        lambda1 = interp1(Tlambda,lambda1,Tx);
        lambda2 = interp1(Tlambda,lambda2,Tx);
        lambda3 = interp1(Tlambda,lambda3,Tx);
        lambda4 = interp1(Tlambda,lambda4,Tx);

        % Estrogen
        %Define E2
        ttt = flip(Tlambda);
        E2 = zeros(size(ttt));
        E2(ttt <= 60) = 0.5;

        % Optimality condition
        optCond11 = ((Eq.k1_hat/3).*lambda4.*x4.*(1-Eq.m2*x4).*x1.*(1./(Eq.alpha3 + x1)));
        optCond12 = - Eq.weight4/2;
        optCond1 = (optCond11 + optCond12)/Eq.weight1;
        optCond31 = (Eq.c*lambda3-lambda2).*Eq.db.*E2.*x2;
        optCond32 = - Eq.weight6/2;
        optCond3 = (optCond31 + optCond32)/Eq.weight3;

        % Project the control
        u1 = min(M2, max(M1, optCond1));
        u3 = min(M2, max(M1, optCond3));

        % Update the control
        for dd=1:1:length(theta_convex)

            thetaa=theta_convex(dd);
            u1_convex_for_inside(:,dd) = (thetaa)*u1 + (1-thetaa)*oldu1;
            u3_convex_for_inside(:,dd) = (thetaa)*u3 + (1-thetaa)*oldu3;
            JCD_for_inside(dd)=cost_u1_u3(Tx,X,u1_convex_for_inside(:,dd),u3_convex_for_inside(:,dd));

        end

        [JCD_min_for_inside_val, pos_min_for_inside] = min(JCD_for_inside);

        u1_convex_for_inside(:,pos_min_for_inside);
        u1 = u1_convex_for_inside(:,pos_min_for_inside);
        u3_convex_for_inside(:,pos_min_for_inside);
        u3 = u3_convex_for_inside(:,pos_min_for_inside);

        % Stopping criteria on relative error
        temp1 = norm((oldu1 - u1))/norm((u1));
        temp11 = norm((oldu3 - u3))/norm((u3));
        temp2 = norm((oldx1 - x1))/norm(x1);
        temp3 = norm((oldx2 - x2))/norm(x2);
        temp4 = norm((oldx3 - x3))/norm(x3);
        temp5 = norm((oldx4 - x4))/norm(x4);
        temp6 = norm((oldlambda1 - lambda1))/norm((lambda1));
        temp7 = norm((oldlambda2 - lambda2))/norm((lambda2));
        temp8 = norm((oldlambda3 - lambda3))/norm((lambda3));
        temp9 = norm((oldlambda4 - lambda4))/norm((lambda4));

        test = max(temp1, max(temp2, max( temp3, max( temp4, max(temp5,...
            max(temp6, max(temp7, max(temp8, max(temp9,temp11)))))))));

        XCD=X; TxCD=Tx;
        JCD_new(nn)=cost_u1_u3(TxCD,XCD,u1,u3);

        nn=nn+1;

    end

    MCF7_with_CAF2_high_dose_control_TypeI_III(:,i) = XCD(:,1);
    ER_with_CAF2_high_dose_control_TypeI_III(:,i) = XCD(:,2);
    E2ER_with_CAF2_high_dose_control_TypeI_III(:,i) = XCD(:,3);
    CAF2_with_CAF2_high_dose_control_TypeI_III(:,i) = XCD(:,4);

    u1_high_dose_control_TypeI_III(:,i) = u1;
    u3_high_dose_control_TypeI_III(:,i) = u3;

    [Ju1u3,P1u1u3,P2u1u3]=cost_u1_u3(TxCD,MCF7_with_CAF2_high_dose_control_TypeI_III,u1,u3);
    %fprintf('Type I+III \n');
    %fprintf('J1 = %.3f, J2 = %.3f, J = %.3f \n', P1u1u3,P2u1u3,P1u1u3+P2u1u3);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Type II+III
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    options = odeset('RelTol',1e-6,'AbsTol',1e-6);

    initx=initx_treatment'; % IC for state
    initlambda=[0,0,0,0]';                  % FC for adjoint

    u1=0*ones(size(Tu_treatment(:,i)));
    u2=0*ones(size(Tu_treatment(:,i)))+0;
    u3=0*ones(size(Tu_treatment(:,i)))+0;

    theta_convex=linspace(0.01,0.99,100);

    lambda1=zeros(size(Tu_treatment(:,i)));
    lambda2=zeros(size(Tu_treatment(:,i)));
    lambda3=zeros(size(Tu_treatment(:,i)));
    lambda4=zeros(size(Tu_treatment(:,i)));
    x1=zeros(size(Tu_treatment(:,i)));
    x2=zeros(size(Tu_treatment(:,i)));
    x3=zeros(size(Tu_treatment(:,i)));
    x4=zeros(size(Tu_treatment(:,i)));

    % Control constraints
    M1=0;    % Lower bound for control
    M2=0.99; % Upper bound for control

    nn=1; test = 11;
    while(test > toll)

        oldu2 = u2;
        oldu3 = u3;
        oldx1=x1;
        oldx2=x2;
        oldx3=x3;
        oldx4=x4;
        oldlambda1=lambda1;
        oldlambda2=lambda2;
        oldlambda3=lambda3;
        oldlambda4=lambda4;

        % solve the state eqn forward
        [Tx,X] = ode15s(@(t,x)stateEq_highE2(t,x,u1,u2,u3,Tu), Tu_treatment(:,i), initx, options);

        % solve the adjoint eqn backward
        x1 = X(:,1); x2 = X(:,2); x3 = X(:,3); x4 = X(:,4);
        [Tlambda,Lambda] = ode15s(@(t,lambda) costateEqCD_highE2(t,lambda,u1,u2,u3,Tu_treatment(:,i),x1,x2,x3,x4,Tx), ...
            flip(Tu_treatment(:,i)), initlambda, options);

        lambda1 = Lambda(:,1); lambda2 = Lambda(:,2); lambda3 = Lambda(:,3);
        lambda4 = Lambda(:,4);

        % Interpolation
        lambda1 = interp1(Tlambda,lambda1,Tx);
        lambda2 = interp1(Tlambda,lambda2,Tx);
        lambda3 = interp1(Tlambda,lambda3,Tx);
        lambda4 = interp1(Tlambda,lambda4,Tx);

        % Estrogen
        %Define E2
        ttt = flip(Tlambda);
        E2 = zeros(size(ttt));
        E2(ttt <= 60) = 0.5;

        % Optimality condition
        optCond31 = (Eq.c*lambda3-lambda2).*Eq.db.*E2.*x2;
        optCond32 = - Eq.weight6/2;
        optCond3 = (optCond31 + optCond32)/Eq.weight3;
        optCond21 = (lambda1.*Eq.k2.*x1.*(1-Eq.m1*x1).*x4.*(1./(Eq.alpha2+x4)));
        optCond22 = - Eq.weight5/2;
        optCond2 = (optCond21 + optCond22)/Eq.weight2;

        % Project the control
        u2 = min(M2, max(M1, optCond2));
        u3 = min(M2, max(M1, optCond3));

        % Update the control
        for dd=1:1:length(theta_convex)

            thetaa=theta_convex(dd);
            u2_convex_for_inside(:,dd) = (thetaa)*u2 + (1-thetaa)*oldu2;
            u3_convex_for_inside(:,dd) = (thetaa)*u3 + (1-thetaa)*oldu3;
            JCD_for_inside(dd)=cost_u2_u3(Tx,X,u2_convex_for_inside(:,dd),u3_convex_for_inside(:,dd));

        end

        [JCD_min_for_inside_val, pos_min_for_inside] = min(JCD_for_inside);

        u2_convex_for_inside(:,pos_min_for_inside);
        u2 = u2_convex_for_inside(:,pos_min_for_inside);
        u3_convex_for_inside(:,pos_min_for_inside);
        u3 = u3_convex_for_inside(:,pos_min_for_inside);

        % Stopping criteria on relative error
        temp10 = norm((oldu2 - u2))/norm((u2));
        temp11 = norm((oldu3 - u3))/norm((u3));
        temp2 = norm((oldx1 - x1))/norm(x1);
        temp3 = norm((oldx2 - x2))/norm(x2);
        temp4 = norm((oldx3 - x3))/norm(x3);
        temp5 = norm((oldx4 - x4))/norm(x4);
        temp6 = norm((oldlambda1 - lambda1))/norm((lambda1));
        temp7 = norm((oldlambda2 - lambda2))/norm((lambda2));
        temp8 = norm((oldlambda3 - lambda3))/norm((lambda3));
        temp9 = norm((oldlambda4 - lambda4))/norm((lambda4));

        test = max(temp11, max(temp2, max( temp3, max( temp4, max(temp5,...
            max(temp6, max(temp7, max(temp8, max(temp9,temp10)))))))));

        XCD=X; TxCD=Tx;
        JCD_new(nn)=cost_u2_u3(TxCD,XCD,u2,u3);

        nn=nn+1;

    end

    MCF7_with_CAF2_high_dose_control_TypeII_III(:,i) = XCD(:,1);
    ER_with_CAF2_high_dose_control_TypeII_III(:,i) = XCD(:,2);
    E2ER_with_CAF2_high_dose_control_TypeII_III(:,i) = XCD(:,3);
    CAF2_with_CAF2_high_dose_control_TypeII_III(:,i) = XCD(:,4);

    u2_high_dose_control_TypeII_III(:,i) = u2;
    u3_high_dose_control_TypeII_III(:,i) = u3;

    [Ju2u3,P1u2u3,P2u2u3]=cost_u2_u3(TxCD,MCF7_with_CAF2_high_dose_control_TypeII_III,u2,u3);
    %fprintf('Type II+III \n');
    %fprintf('J1 = %.3f, J2 = %.3f, J = %.3f \n', P1u2u3,P2u2u3,P1u2u3+P2u2u3);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Plots
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    h = zeros(1,7);
    figure(930)
    subplot(3,2,1)
    h(1)=plot(Tu_treatment(:,i),u1_high_dose_control_TypeI_III(:,i),'k-o','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
    hold on
    h(2)=plot(Tu_treatment(:,i),u3_high_dose_control_TypeI_III(:,i),'r-','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
    grid on
    legend('u_1','u_3','Location','NorthWest')
    xlabel('t')
    ylabel('u_1(t), u_3(t)')
    xlim([24,tf])
    ylim([0,1])
    %sgtitle('High dose of E2 - Control functions - u_1(t) (circle), u_2(t) (diamond) , u_3(t) (square)');

    subplot(3,2,2)
    h(3)=plot(Tu_treatment(:,i),u2_high_dose_control_TypeII_III(:,i),'b-d','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
    hold on
    h(4)=plot(Tu_treatment(:,i),u3_high_dose_control_TypeII_III(:,i),'r-','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
    grid on
    legend('u_2','u_3','Location','NorthWest')
    xlabel('t')
    ylabel('u_2(t), u_3(t)')
    xlim([24,tf])
    ylim([0,1])

    subplot(3,2,3)
    h(5)=plot(Tu_treatment(:,i),u1_high_dose_control_TypeI(:,i),'k-o','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
    grid on
    xlabel('t')
    ylabel('u_1(t)')
    xlim([24,tf])
    ylim([0,1])

    subplot(3,2,4)
    h(6)=plot(Tu_treatment(:,i),u2_high_dose_control_TypeII(:,i),'b-d','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
    grid on
    xlabel('t')
    ylabel('u_2(t)')
    xlim([24,tf])
    ylim([0,1])

    subplot(3,2,5)
    h(7)=plot(Tu_treatment(:,i),u3_high_dose_control_TypeIII(:,i),'r-','MarkerIndices', 1:50:length(Tu), 'MarkerSize', 6, 'LineWidth',2);
    grid on
    xlabel('t')
    ylabel('u_3(t)')
    xlim([24,tf])
    ylim([0,1])
    %sgtitle('Control functions - High dose E2 (with CAF)','fontsize',18)

    drawnow
    ax = findall(gcf, 'Type', 'axes', 'Visible', 'on');
    pos = vertcat(ax.Position);
    [~, order] = sortrows([-round(pos(:,2),2), round(pos(:,1),2)]);
    ax = ax(order);

    for k = 1:numel(ax)
        text(ax(k), -0.14, 1.12, [char('a'+k-1) ')'], ...
            'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold')
    end

    %exportgraphics(gcf, 'Figure_8.pdf', 'ContentType', 'vector')

    %%
    %%Treatment
    figure(412)
    subplot(2,2,1)
    plot(Tu,MCF7_with_CAF2_high_dose(:,1), '-b','LineWidth',3);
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
    legend('No treatment','Treatment - Type I','Treatment - Type II',...
        'Treatment - Type III','Treatment - Type I+III', ...
        'Treatment - Type II+III','location', 'northwest',  'FontSize', 14)
    %sgtitle('Optimal treatment - High dose E2','fontsize',18)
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

    %%
    Percentage_change_TypeI = 100*(1/MCF7_with_CAF2_high_dose(end,1))* (MCF7_with_CAF2_high_dose(end,1)-MCF7_with_CAF2_high_dose_control_TypeI(end,1));
    Percentage_change_TypeII = 100*(1/MCF7_with_CAF2_high_dose(end,1))* (MCF7_with_CAF2_high_dose(end,1)-MCF7_with_CAF2_high_dose_control_TypeII(end,1));
    Percentage_change_TypeIII = 100*(1/MCF7_with_CAF2_high_dose(end,1))*(MCF7_with_CAF2_high_dose(end,1)- MCF7_with_CAF2_high_dose_control_TypeIII(end,1));
    Percentage_change_TypeI_III = 100*(1/MCF7_with_CAF2_high_dose(end,1))*(MCF7_with_CAF2_high_dose(end,1)- MCF7_with_CAF2_high_dose_control_TypeI_III(end,1));
    Percentage_change_TypeII_III = 100*(1/MCF7_with_CAF2_high_dose(end,1))* (MCF7_with_CAF2_high_dose(end,1)-MCF7_with_CAF2_high_dose_control_TypeII_III(end,1));


    %%
    % Treatment type in each row
    Jhigh = [Ju1; Ju2; Ju3; Ju1u3;Ju2u3];
    J1high = [P1u1; P1u2; P1u3; P1u1u3; P1u2u3];
    J2high = [P2u1; P2u2; P2u3; P2u1u3; P2u2u3];
    pct_change_high = [Percentage_change_TypeI, Percentage_change_TypeII, Percentage_change_TypeIII,...
        Percentage_change_TypeI_III,Percentage_change_TypeII_III];
    %%
    % Save to a .mat file
    filename = sprintf('High_dose_E2_results_r%s_t0%d.mat', ...
        strrep(num2str(r),'.','p'), t0_treatment);
    save(filename, 'J1high', 'J2high', 'Jhigh',...
        'pct_change_high')

    % Define type labels for output/tables
    types = {'Type I'; 'Type II'; 'Type III'; 'Type I+III'; 'Type II+III'};

    % Print
    fprintf('=============================================================\n');
    fprintf('--- Optimal control problem ---\n');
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
