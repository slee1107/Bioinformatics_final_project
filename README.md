# Bioinformatics_final_project
MR analysis of GERD -> Diaphragmatic Hernia

## Pipeline Overview
First part of the code is doing data preprocessing to (1) Filter SNPs by p value < 5e-8 associated with GERD (exposure data from MVP dataset) to find candidate SNPs and then (2) perform LD clumping to find instrumental variables and subsequently (3) Find overlapping SNPs between exposure GERD and outcome (MVP and Finngen). Next, allele harmonization is performed, excluding palindromic sequences.

The second part of the code runs a proof of concept, using the harmonised data, to run an inverse-variance weighted (IVW) MR to understand how to calculate the odds-ratio and 95% CI from the beta and standard error (SE).

Several functions were created to be able to organize obtaining results from the 4 methods of MR, namely IVW, weighted median, weighted mode, and MR-Egger. The function _run_mr_methods_ is used to run the MR analysis iterating through these 4 methods, and returns the OR and 95% CI for each. Based on the t-based distribution that the p-value is reported for the MR-Egger intercept, this function also calculates the OR and 95% CI based on the t-based distribution to be able to directly interpret the slope and intercept on the same scale. Another function _pool_one_method_ was created further down in the code to pool beta and SE between the outcome variable pulled from differing datasets to perform a meta-analysis of the MR results, stratified by method.

Plots were generated using ggplot, where the results of _run_mr_methods_ and _pool_one_method_ are reported in Figure 1 and Figure 2, respectively. 

## Main analyses
Two main analyses were performed: (1) MVP GERD -> MVP Diaphragmatic Hernia (2) MVP GERD -> FinnGen Diaphragmatic Hernia where the results were subsequently meta-analyzed and stratified based on methodology. 
