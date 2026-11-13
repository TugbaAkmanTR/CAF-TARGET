# Targeting cancer-associated fibroblasts for treatment of ER+ breast cancer: A mathematical modeling perspective and optimization of treatment strategies

Authors: Tuğba Akman, Kristian Pietras, A Köhn-Luque and Ahmet Acar.

Codes and data to reproduce the results and figures in the preprint published in bioRxiv ([https://doi.org/10.1007/s11538-023-01253-1](https://doi.org/10.64898/2026.03.27.714662) are provided in this repository. 

# Practical guide

## identifiability/ (Structural identifiability)

  Run the code CAF_TARGET_Model_1_high_med_low_with_c.jl for Model (1). 

## Monolix_after_Dec2025/ (Parameter estimation)
  Monolix 2024R1 has been used for model calibration (https://monolixsuite.slp-software.com/getting-started/2024R1/download). 
  
  Model_MCF7_wo_CAF2_high_med_low.txt and Data_MCF7_wo_CAF2_high_med_low_v2.txt, Model_MCF7_with_CAF2_high_med_low.txt and Data_MCF7_with_CAF2_high_med_low.txt must be uploaded for model 1 and 5, respectively. Adjust the parameter intervals and decide the fixed and random effects. Then, run the codes. 
  
  Model_wo_CAF_high_med_low_with_c.mlxtran and Model_with_CAF_high_med_low_with_c.mlxtran are the setup files to run the codes in Monolix. Calibration is performed in two steps: First, Model_wo_CAF_high_med_low_with_c.mlxtran is run to obtain the parameter values of  k1_hat, alpha1, beta_c, db, ER0, E2ER0,c in model without CAFs. Average of the conditional modes per individual are obtained and substituted into the model with CAFs. Second, Model_with_CAF_high_med_low_with_c.mlxtran is run to obtain the values of k2, alpha2, d3, alpha3. Then, average of the conditional modes per individual are computed. 
  
  The parameter values found via Monolix are then substituted into the MATLAB code (get_parameters.m) for treatment modelling.
  
## Sensitivityanalysis/ (Sensitivity Analysis)
  Global sensitivity analysis is performed. The code main.m must be run.
  
## Boxplots/ (Boxplots)
  Boxplots for conditional mean/mode results per individual (with/wo CAFs) can be reproduced by running the R file. The Word files (contain the parameter values) should be saved in the same directory as the R code.

## Treatment/ (Constant treatment & an optimal control problem)
  For both constant and optimal treatment for three different E2 levels, main_OCP_xxx.m must be run.

  D, E and F refer to high, low and medium dose of E2.


  
