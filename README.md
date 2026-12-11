# Bioinformatics_final_project
MR analysis of GERD -> Diaphragmatic Hernia

## Pipeline Overview
First part of the code is doing data preprocessing to (1) Filter SNPs by p value < 5e-8 associated with GERD (exposure data from MVP dataset) to find candidate SNPs and then (2) perform LD clumping to find instrumental variables and subsequently (3) Find overlapping SNPs between exposure GERD and outcome (MVP and Finngen). Next, allele harmonization is performed, excluding palindromic sequences.

Please note that you have to first update the path to where you have cloned the repo in the following code section:

#**Change this one line to point to the path of the locally cloned repo.**

repo_root <- normalizePath("~/Documents/Bioinformatics/final_project", mustWork = TRUE)

The second part of the code runs a proof of concept, using the harmonised data, to run an inverse-variance weighted (IVW) MR to understand how to calculate the odds-ratio and 95% CI from the beta and standard error (SE).

Several functions were created to be able to organize obtaining results from the 4 methods of MR, namely IVW, weighted median, weighted mode, and MR-Egger. The function _run_mr_methods_ is used to run the MR analysis iterating through these 4 methods, and returns the OR and 95% CI for each. Based on the t-based distribution that the p-value is reported for the MR-Egger intercept, this function also calculates the OR and 95% CI based on the t-based distribution to be able to directly interpret the slope and intercept on the same scale. Another function _pool_one_method_ was created further down in the code to pool beta and SE between the outcome variable pulled from differing datasets to perform a meta-analysis of the MR results, stratified by method.

Plots were generated using ggplot, where the results of _run_mr_methods_ and _pool_one_method_ are reported in Figure 1 and Figure 2, respectively. 

## Main analyses
Two main analyses were performed: (1) MVP GERD -> MVP Diaphragmatic Hernia (2) MVP GERD -> FinnGen Diaphragmatic Hernia where the results were subsequently meta-analyzed and stratified based on methodology. 

## Data sources

After downloading the SNP summary stats from each dataset, please place them in the repo's /data folder.

**Alternatively, the data and reference files are located in my CoCalc account under the P001_Final_Project_Data/.**

### Million Veteran Program
The MVP summary statistics for the two phenotypes (exposure: GERD, phecode 530.11, outcome: diaphragmatic hernia, phecode 550.2) using the following in the terminal:

url='https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs002453/analyses/GIA/phs002453.MVP_R4.1000G_AGR.GIA.PheCodes_DigestiveSystem_batch1.analysis-PI.MULTI.tar'

#GERD, phecode 530.11

curl -fL --range 137350226944-137927808654 --max-filesize 577581711 \
  -o mvp_gerd_eur.tsv.gz "$url" &&
  gzip -t mvp_gerd_eur.tsv.gz && echo "GERD download verified"

#Diaphragmatic hernia, phecode 550.2

curl -fL --range 144890681856-145480419896 --max-filesize 589738041 \
  -o mvp_diaphragmatic_hernia_eur.tsv.gz "$url" &&
  gzip -t mvp_diaphragmatic_hernia_eur.tsv.gz && echo "Hernia download verified"

### FinnGen
After creating an account with the website: https://elomake.helsinki.fi/lomakkeet/124935/lomake.html, the summary statistics for the two phenotypes (exposure: K11_REFLUX, outcome: K11_DIAHER) were downloaded from this link: https://console.cloud.google.com/storage/browser/finngen-public-data-r13/summary_stats;tab=objects.

### LD References for MR analysis
This repo provides linkage disequilibrium (LD) reference panels for the 5 major 1000 Genomes project superpopulations: https://zenodo.org/records/21422694.

To be able to cross compare results against the Chen et al. study (https://pmc.ncbi.nlm.nih.gov/articles/PMC12419424/), only the LD reference from European ancestry was used. To untar only the EUR files, run the following in the terminal:

mkdir -p 1kg_EUR

tar -xvzf "1kg.v3 (1).tgz" -C 1kg_EUR \
  --include='*EUR.bed' \
  --include='*EUR.bim' \
  --include='*EUR.fam'

**Please place the above LD reference files in the ref/ folder in this repo if you are separately downloading the EUR files**

**LD clumping requires PLINK 1.9**. For CoCalc, download the Linux build from the official PLINK download page (https://www.cog-genomics.org/plink/1.9/#download), place the executable at tools/plink, and run chmod +x tools/plink. If running local, then download the Mac equivalent PLINK.

The reference files are in the ref/ folder located on CoCalc (EUR.bed, EUR.bim, and EUR.fam). Run the analysis from the repository root with plink_bin = "tools/plink" and bfile = "ref/EUR".

**Please note that the plink executable should already be downloaded under the P00_Final_Project_data/tools and the ref/ files are present in the same P00_Final_Project_data folder**
