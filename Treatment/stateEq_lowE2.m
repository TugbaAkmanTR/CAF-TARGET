%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% State equation 
%
% Author: Tuğba Akman Date: Nov 2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function dy = stateEq_lowE2(t,y,u1,u2,u3,Tu,E2)

global Eq

dy = zeros(4,1);

u1 = interp1(Tu,u1,t); 
u2 = interp1(Tu,u2,t); 
u3 = interp1(Tu,u3,t); 

T1 = y(1);
ER1 = y(2);
E2ER1 = y(3);
CAF21 = y(4);

E2 = 0.025;%low E2

if t<=60
  RHS2 = Eq.beta_c*(1/(1+Eq.d3*CAF21)) - Eq.mu1*ER1 - (1-u3)*Eq.db*E2*ER1 + Eq.dub_c*E2ER1; %high
  RHS3 = -Eq.mu2*E2ER1 + (1-u3)*Eq.db*Eq.c*E2*ER1 - Eq.dub*E2ER1;
else
  RHS2 = Eq.beta_c*(1/(1+Eq.d3*CAF21)) - Eq.mu1*ER1 + Eq.dub_c*E2ER1;
  RHS3 = -Eq.mu2*E2ER1 - Eq.dub*E2ER1;
end

dy(1) = T1*(1-(Eq.m1*T1))*(Eq.k1_hat*(E2ER1/(Eq.alpha1 + E2ER1)) + (1-u2)*Eq.k2*(CAF21/(Eq.alpha2 + CAF21)));
dy(2) = RHS2;
dy(3) = RHS3;
dy(4) = (1-u1)*(Eq.k1_hat/3)*CAF21*(1-(Eq.m2*CAF21))*(T1/(Eq.alpha3 + T1));

end
%%

