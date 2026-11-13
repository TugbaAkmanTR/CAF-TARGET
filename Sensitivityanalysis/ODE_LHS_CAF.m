function dy=ODE_LHS_CAF(t,y,LHSmatrix,x,runs)
%% PARAMETERS %%
Parameter_settings_LHS_CAF;

m1=LHSmatrix(x,1);
k1_hat=LHSmatrix(x,2);
alpha1=LHSmatrix(x,3);
k2=LHSmatrix(x,4);
alpha2 = LHSmatrix(x,5);
beta_c=LHSmatrix(x,6);
mu1=LHSmatrix(x,7);
db=LHSmatrix(x,8);
dub_c=LHSmatrix(x,9);
c=LHSmatrix(x,10);
dub=LHSmatrix(x,11);
m2=LHSmatrix(x,12);
alpha3=LHSmatrix(x,13);
mu2=LHSmatrix(x,14);
d3=LHSmatrix(x,15);
r=LHSmatrix(x,16);

T1  = y(1);
ER1  = y(2);
E2ER1 = y(3);
CAF21  = y(4);

dy = zeros(4,1);

E2 = 0.5;%high E2

if t<=60
  RHS2 = beta_c*(1/(1+d3*CAF21)) - mu1*ER1 - db*E2*ER1 + dub_c*E2ER1; %high
  RHS3 = -mu2*E2ER1 + db*c*E2*ER1 - dub*E2ER1;
else
  RHS2 = beta_c*(1/(1+d3*CAF21)) - mu1*ER1 + dub_c*E2ER1;
  RHS3 = -mu2*E2ER1 - dub*E2ER1;
end

dy(1) = T1*(1-(m1*T1))*(k1_hat*(E2ER1/(alpha1 + E2ER1)) + k2*(CAF21/(alpha2 + CAF21)));
dy(2) = RHS2;
dy(3) = RHS3;
dy(4) = (k1_hat/r)*CAF21*(1-(m2*CAF21))*(T1/(alpha3 + T1));

