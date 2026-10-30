# Targeting cancer-associated fibroblasts for treatment of ER+ breast cancer: A mathematical modeling perspective and optimization of treatment strategies

Authors: Tuğba Akman, Kristian Pietras, A Köhn-Luque and Ahmet Acar.

Codes and data to reproduce the results and figures in the preprint published in bioRxiv ([https://doi.org/10.1007/s11538-023-01253-1](https://doi.org/10.64898/2026.03.27.714662) are provided in this repository. 

# Practical guide

## identifiability/ (Structural identifiability)

1. To run the codes working with GenSSI 2.0 software toolbox (https://github.com/genssi-developer/GenSSI):
      Copy and paste the folders to the folder "Example" under "GENSSI-master". Then, type runExample('CAF_TARGET_Model_1_high_med_low') for Model (1), runExample('CAF_TARGET_Model_5_high_med_low') for Model (5) in the manuscript to perform structural identifiability analysis in MATLAB, and press Enter. Results are stored in the folder run1 and presented in the Appendix.
   
3. To run the codes working with Julia:
      Run the code CAF_TARGET_Model_1_high_med_low.jl for Model (1). Results are presented in the Appendix.

## Monolix_after_Dec2025/ (Parameter estimation)
  Monolix 2024R1 has been used for model calibration (https://monolixsuite.slp-software.com/getting-started/2024R1/download). Model_MCF7_wo_CAF2_high_med_low.txt and Data_MCF7_wo_CAF2_high_med_low_v2.txt, Model_MCF7_with_CAF2_high_med_low.txt and Data_MCF7_with_CAF2_high_med_low.txt must be uploaded for model 1 and 5, respectively. Adjust the parameter intervals and decide the fixed and random effects. Then, run the code. The parameter values found here are then substituted into the MATLAB code for treatment modelling.

## Boxplots/ (Boxplots)
  Boxplots for conditional mean/mode results per individual (with/wo CAFs) can be reproduced by running the R file. The Word files (contain the parameter values) should be saved in the same directory as the R code.

## Treatment/ (Constant treatment & an optimal control problem)
  For both constant and optimal treatment for three different E2 levels, main_OCP_xxx.m must be run.

  D, E and F refer to high, low and medium dose of E2.


  
