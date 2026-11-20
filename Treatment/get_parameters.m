%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Script to simulate CAF-targeted treatment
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

function Eq = get_parameters()

% Obtained via Monolix 
Eq.init_Tumor = 0.5;
Eq.init_ER = 1.300000e-04 ;
Eq.init_E2ER = 0.000026;

Eq.k1_hat = 0.0397;
Eq.alpha1 = 0.0001415 ;
Eq.beta_c = 0.0064;
Eq.db = 0.016;
Eq.c = 4.18;
Eq.dub = 0.0417;
Eq.dub_c = Eq.dub/Eq.c;

Eq.m1=0.001;
Eq.m2=0.001;
Eq.mu1=0.0042;
Eq.mu2=0.0125;
Eq.k2 = 0.221;
Eq.alpha2 = 29.168;
Eq.d3 = 38.419;
Eq.alpha3 = 7.617;
Eq.weight1 = 1; 
Eq.weight2 = 1; 
Eq.weight3 = 1; 
Eq.weight4 = 1; 
Eq.weight5 = 1; 
Eq.weight6 = 1; 

%[Data]

%High E2
y_data_with_CAF2_high_dose_mice1 = [0,0,0,0,3.8,4.4,4.4,3.8,4,5.8,8.5,14.6,21.8,52.7,62.7,88.5];
y_data_with_CAF2_high_dose_mice2 = [0,0,0,0,0,0,0,4.4,5.1,8.7,9.5,11.9,12.8,14.1,8.8,8.8];
y_data_with_CAF2_high_dose_mice3 = [0,0,0,4,4.2,5.1,9.9,8.8,14.1,14.4,20.4,23.7,72.3,162,239.8,263];
y_data_with_CAF2_high_dose_mice4 = [0,4.2,4.4,9.6,9.9,9.9,13.2,16.6,19.4,27.2,39.3,60.4,177.8,443.5,663.5,692.4];
y_data_with_CAF2_high_dose_mice5 = [0,0,0,4.4,4.8,5.1,5.8,7.5,9.9,16,24.5,32.2,62.8,106.1,154.8,206.4];

Eq.y_data_with_CAF2_high_dose = [y_data_with_CAF2_high_dose_mice1; y_data_with_CAF2_high_dose_mice2; y_data_with_CAF2_high_dose_mice3;...
    y_data_with_CAF2_high_dose_mice4; y_data_with_CAF2_high_dose_mice5];

%Low E2
y_data_with_CAF2_low_dose_mice1 = [0,0,0,0,0,0,0,6.3,7.2,15.1,21.2,31.5,88.7,107.6,116.2,116.2,123.9];
y_data_with_CAF2_low_dose_mice2 = [0,0,0,0,0,0,8,13.2,20.6,33,37,62.5,82.4,120.6,131.3,184.7,182.2];
y_data_with_CAF2_low_dose_mice3 = [0,0,0,0,0,0,0,8.7,14.2,24.1,66.7,96.8,136.1,294.4,294.9,487.5,491.7];
y_data_with_CAF2_low_dose_mice4 = [0,0,0,0,0,0,0,4.2,5.3,9.6,11.1,20.5,21.7,34.4,46.2,41.6,49.1];
y_data_with_CAF2_low_dose_mice5 = [0,0,0,0,0,0,0,0,0,13.6,19.4,26.5,49.8,96.6,169.4,183.9,200];

Eq.y_data_with_CAF2_low_dose = [y_data_with_CAF2_low_dose_mice1; y_data_with_CAF2_low_dose_mice2; y_data_with_CAF2_low_dose_mice3;...
    y_data_with_CAF2_low_dose_mice4; y_data_with_CAF2_low_dose_mice5];

% Medium E2
y_data_with_CAF2_med_dose_mice1 = [0,0,0,0,0,0,0,6.6,12.3,14.8,8.1,13.4,18.4,23.6,32.6,35.11,43.8,50.6,66,117.5,137.9];
y_data_with_CAF2_med_dose_mice2 = [0,0,0,0,0,0,0,0,0,8.3,10.6,8.4,8.7,10.3,10.3,8.83,13.6,15.5,11.1,14.1,14.1];
y_data_with_CAF2_med_dose_mice3 = [0,0,0,0,0,0,0,4.3,5.8,6.6,5.4,6.4,7.2,27.2,12.6,29.04,35.1,43.6,56.9,83.1,100.7];
y_data_with_CAF2_med_dose_mice4 = [0,0,0,0,0,0,9,10.3,18.8,22.1,24.7,27.9,33.3,47.6,82.4,75.48,59.7,75.6,83.6,134.4,232.3];
y_data_with_CAF2_med_dose_mice5 = [0,0,0,0,0,5.1,4.8,6.3,6.9,8.4,8.1,12.7,14.1,29,33.9,35.11,51.7,62.1,73.9,84.8,120.4];

Eq.y_data_with_CAF2_med_dose = [y_data_with_CAF2_med_dose_mice1; y_data_with_CAF2_med_dose_mice2; y_data_with_CAF2_med_dose_mice3;...
    y_data_with_CAF2_med_dose_mice4; y_data_with_CAF2_med_dose_mice5];



end

