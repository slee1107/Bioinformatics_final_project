#Install packages for MR analysis
install.packages(c("data.table", "R.utils"), repos = "https://cloud.r-project.org")
install.packages(
  "TwoSampleMR",
  repos = c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org")
)
install.packages("dplyr")

library(dplyr)
library(data.table)
library(TwoSampleMR)

# Change this one line to point to your local clone.
repo_root <- normalizePath("~/Documents/Bioinformatics/final_project", mustWork = TRUE)

data_dir  <- file.path(repo_root, "data")
ref_dir   <- file.path(repo_root, "ref")
tools_dir <- file.path(repo_root, "tools")

mvp_gerd_path <- file.path(data_dir, "mvp_gerd_eur.tsv.gz")
mvp_hh_path   <- file.path(data_dir, "mvp_diaphragmatic_hernia_eur.tsv.gz")

# Use the exact FinnGen filename you placed in data/.
finn_gerd_path <- file.path(data_dir, "summary_stats_finngen_R13_K11_REFLUX.gz")
finn_hh_path <- file.path(data_dir, "summary_stats_finngen_R13_K11_DIAHER.gz")

# Shared prefix for EUR.bed, EUR.bim, and EUR.fam.
bfile <- file.path(ref_dir, "EUR")

# Use the path to the executable within tools/.
plink_bin_path <- file.path(tools_dir, "plink")

#Check contents of files
mvp_gerd <- read.csv(mvp_gerd_path, sep="\t")

#Filter GERD file for candidate instruments
#Cutoff pval < 5e-8, yielding 4557 rows out of original 19,707,129
mvp_gerd_instruments <- mvp_gerd %>% filter(pval < 5e-8)
head(mvp_gerd_instruments, n=5)
nrow(mvp_gerd_instruments)

#LD-clump candidates to get indpendent instruments
#First rename columns in summary stats to expected col names in clump_data function
gerd_for_clump <- rename(
  mvp_gerd_instruments,
  SNP = SNP_ID,
  pval.exposure = pval,
  chr_name = chrom,
  chrom_start = pos
)

#Naming for clump_data function s/t all rows belong to one GERD GWAS
gerd_for_clump$id.exposure <- "MVP_GERD_EUR"

#Clumping, yields 78 lead SNPs after LD clumping
#EUR reference panel had 4087/4557 SNPs (470 SNPs missing from ref panel)
#Need to refer to bfile and plink file locally due to an error accessing OpenGWAS

bfile <- path.expand(bfile)
plink_bin <- path.expand(plink_bin_path)
file.exists(plink_bin_path)
mvp_gerd_clumped <- clump_data(
  gerd_for_clump,
  pop = "EUR",
  clump_kb = 10000,
  clump_r2 = 0.001,
  clump_p1 = 5e-8,
  bfile = bfile,
  plink_bin = plink_bin
)

nrow(mvp_gerd_clumped)

#Find lead GERD SNPs in the HH file
mvp_hh <- read.csv(mvp_hh_path, sep="\t")

mvp_shared_snps <- mvp_hh %>% filter(SNP_ID %in% mvp_gerd_clumped$SNP)

#Count unique matches and list any GERD SNPs without an outcome row
#All 78 SNPs shared in HH dataset
length(unique(mvp_shared_snps$SNP_ID))
setdiff(mvp_gerd_clumped$SNP, mvp_shared_snps$SNP_ID)
nrow(mvp_shared_snps)

#Allele harmonization

#Create columns needed for allele harmonization (i.e., beta, SE)
#Also select for columns needed from original summary stats (i.e., SNP, ea)
library(data.table)

#Prepare gerd table
mvp_gerd_prepared <- mvp_gerd_clumped

#Calculate gerd beta
mvp_gerd_prepared$beta <- log(mvp_gerd_prepared$or)

#Calculate gerd SE
gerd_ci <- tstrsplit(mvp_gerd_prepared$ci, ",")

#Cast str to num
mvp_gerd_prepared$ci_lower <- as.numeric(gerd_ci[[1]])
mvp_gerd_prepared$ci_upper <- as.numeric(gerd_ci[[2]])

mvp_gerd_prepared$se <- (
  log(mvp_gerd_prepared$ci_upper) - log(mvp_gerd_prepared$ci_lower)
) / 3.92
head(mvp_gerd_prepared[, c("SNP", "ci", "beta", "se")], 5)

#Prepare table for HH with calculated beta, SE
mvp_hh_prepared <- mvp_shared_snps
mvp_hh_prepared$beta <- log(mvp_hh_prepared$or)

hh_ci <- tstrsplit(mvp_hh_prepared$ci, ",")
mvp_hh_prepared$ci_lower <- as.numeric(hh_ci[[1]])
mvp_hh_prepared$ci_upper <- as.numeric(hh_ci[[2]])

mvp_hh_prepared$se <- (
  log(mvp_hh_prepared$ci_upper) - log(mvp_hh_prepared$ci_lower)
) / 3.92

head(mvp_hh_prepared[, c("SNP_ID", "ci", "beta", "se")], 5)

#Add other allele column to both gerd and HH tables
mvp_gerd_prepared$other_allele <- with(
  mvp_gerd_prepared,
  case_when(ea == ref ~ alt, ea == alt ~ ref)
)

mvp_hh_prepared$other_allele <- with(
  mvp_hh_prepared,
  case_when(ea == ref ~ alt, ea == alt ~ ref)
)

#Format columns so that the data harmonization function knows which columns
#in our dataset correspond to its expected cols

#Effect allele frequency is left blank, MR analysis excludes palindromic SNPs
mvp_gerd_prepared$eaf <- NA_real_
mvp_hh_prepared$eaf <- NA_real_

mvp_gerd_exposure <- format_data(
  as.data.frame(mvp_gerd_prepared),
  type = "exposure",
  snp_col = "SNP",
  effect_allele_col = "ea",
  pval_col = "pval.exposure"
)

mvp_hh_outcome <- format_data(
  as.data.frame(mvp_hh_prepared),
  type = "outcome",
  snp_col = "SNP_ID",
  effect_allele_col = "ea",
  pval_col = "pval"
)

#Rename exposure and outcome to be more specific
mvp_gerd_exposure$exposure <- "MVP GERD"
mvp_hh_outcome$outcome <- "MVP diaphragmatic hernia"

#Harmonize data
#65 of the 78 SNPs can be used for MR
mvp_gerd_hh_harmonised <- harmonise_data(
  mvp_gerd_exposure,
  mvp_hh_outcome,
  action = 3
)

table(mvp_gerd_hh_harmonised$mr_keep)

#Run inverse-variance weighted MR analysis
#Using 65 SNPs, beta=0.96, p=1.53e-29
mvp_gerd_hh_ivw <- mr(
  mvp_gerd_hh_harmonised,
  method_list = "mr_ivw"
)

mvp_gerd_hh_ivw

#Reporting MVP OR and 95% CI derived from ivw results
#Corresponding OR GERD 2.61 [2.21-3.09], p=1.53e-29
b <- mvp_gerd_hh_ivw$b
se <- mvp_gerd_hh_ivw$se

mvp_gerd_hh_ivw$or <- exp(b)
mvp_gerd_hh_ivw$or_lower <- exp(b - 1.96 * se)
mvp_gerd_hh_ivw$or_upper <- exp(b + 1.96 * se)

mvp_gerd_hh_ivw[, c("nsnp", "or", "or_lower", "or_upper", "pval")]

##########
## FinnGen Analysis
## Finding SNPs shared with MVP GERD instrument SNPs from earlier
## No instruments with Finn GERD met cutoff of pval < 5e-8, min pval 7.91e-8
finn_gerd <- read.csv(finn_gerd_path, sep="\t")
min(finn_gerd$pval, na.rm = TRUE)

finn_hh <- read.csv(finn_hh_path, sep="\t")

#Filter finn HH file for matching SNPs in MVP GERD
#71 matching SNPs found in Finn HH
finn_hh_matched <- filter(
  finn_hh,
  rsids %in% mvp_gerd_exposure$SNP
)

length(unique(finn_hh_matched$rsids))
setdiff(mvp_gerd_exposure$SNP, finn_hh_matched$rsids)

#Found collision of alt alleles after there was 1 incompatible allele after harmonization
#Before formatting, need to fix collision of two alterate alleles at rsid rs4943172
#Need to preserve the row with T/C allele pairing to match T/C allele pair in MVP exposure
subset(finn_hh, rsids == "rs4943172", select = c(rsids, ref, alt, beta))
subset(
  mvp_gerd_clumped,
  SNP == "rs4943172",
  select = c(SNP, ref, alt, ea)
)

finn_hh_matched <- filter(
  finn_hh_matched,
  rsids != "rs4943172" | (ref == "T" & alt == "C")
)

#Format Finn HH dataset to match expected cols with the existing cols
#Finn dataset already has beta and SE calculated
finn_hh_outcome <- format_data(
  as.data.frame(finn_hh_matched),
  type = "outcome",
  snp_col = "rsids",
  beta_col = "beta",
  se_col = "sebeta",
  effect_allele_col = "alt",
  other_allele_col = "ref",
  eaf_col = "af_alt",
  pval_col = "pval"
)

#Rename outcome column to be specific to dataset
finn_hh_outcome$outcome <- "FinnGen R13 diaphragmatic hernia"

#Harmonize alleles, once again not accounting for palindromic sequences
#After harmonization, 59 SNPs/71 remain
#12 excluded were palindromic
mvp_gerd_finn_hh_harmonised <- TwoSampleMR::harmonise_data(
  mvp_gerd_exposure, finn_hh_outcome, action = 3
)

table(mvp_gerd_finn_hh_harmonised$mr_keep)

#Perform MR between MVP GERD and Finngen HH outcome
mvp_gerd_finn_hh_ivw <- mr(
  mvp_gerd_finn_hh_harmonised,
  method_list = "mr_ivw"
)

#Calculate OR with 95% CI derived from beta and SE results of MR
#Corresponding OR GERD 1.79 [1.50-2.15], p=2.54e-10
b <- mvp_gerd_finn_hh_ivw$b
se <- mvp_gerd_finn_hh_ivw$se

mvp_gerd_finn_hh_ivw$or <- exp(b)
mvp_gerd_finn_hh_ivw$or_lower <- exp(b - 1.96 * se)
mvp_gerd_finn_hh_ivw$or_upper <- exp(b + 1.96 * se)

mvp_gerd_finn_hh_ivw[, c("nsnp", "or", "or_lower", "or_upper", "pval")]

#Now that we have shown MR calculated via IVW, will create functions to run all 4 methods of MR
#Run the four MR methods for one harmonised exposure–outcome pair.
run_mr_methods <- function(harmonised_data, outcome_label) {
  #Run the MR methods
  results <- mr(
    harmonised_data,
    method_list = c(
      "mr_ivw",
      "mr_weighted_median",
      "mr_weighted_mode",
      "mr_egger_regression"
    )
  )
  
  #Add OR and 95% CI
  results <- generate_odds_ratios(results)
  
  #Use a t-based 95% CI for the MR-Egger slope to match the t-based distribution of the pval reported for intercept
  egger <- results$method == "MR Egger"
  critical <- qt(0.975, df = results$nsnp[egger] - 2)
  
  results$lo_ci[egger] <- results$b[egger] - critical * results$se[egger]
  results$up_ci[egger] <- results$b[egger] + critical * results$se[egger]
  results$or_lci95[egger] <- exp(results$lo_ci[egger])
  results$or_uci95[egger] <- exp(results$up_ci[egger])
  
  #Label each row with the dataset used for the hernia outcome
  results$outcome_label <- outcome_label
  
  return(results)
}

#Set seed to make results reproducible for SE
set.seed(42)

#Run MVP GERD -> MVP HH analysis
mvp_results <- run_mr_methods(mvp_gerd_hh_harmonised, "MVP")

#Run MVP GERD -> FinnGen HH analysis
finngen_results <- run_mr_methods(mvp_gerd_finn_hh_harmonised, "FinnGen")

#Obtain the intercept of MR-Egger with p-val for both outcome from 2 datasets
mvp_egger <- mr_pleiotropy_test(mvp_gerd_hh_harmonised)
finngen_egger <- mr_pleiotropy_test(mvp_gerd_finn_hh_harmonised)

mvp_egger$outcome_dataset <- "MVP"
finngen_egger$outcome_dataset <- "FinnGen"

egger_intercepts <- rbind(mvp_egger, finngen_egger)
egger_intercepts[, c("outcome_dataset", "egger_intercept", "se", "pval")]

#Stack result tables for plotting
mr_results_total <- rbind(mvp_results, finngen_results)

#Show columns from analysis
mr_results_total[, c("outcome_label", "method", "nsnp", "b", "se",
                     "or", "or_lci95", "or_uci95", "pval")]

#Plotting results of MR results total
library(ggplot2)
plot_data <- mr_results_total

#Put MVP and FinnGen next to each other within each method.
method_order <- c(
  "Inverse variance weighted",
  "Weighted median",
  "Weighted mode",
  "MR Egger"
)

row_order <- paste(
  rep(method_order, each = 2),
  rep(c("MVP", "FinnGen"), times = length(method_order)),
  sep = " — "
)

plot_data$plot_row <- factor(
  paste(plot_data$method, plot_data$outcome_label, sep = " — "),
  levels = rev(row_order)
)

# Format the text printed to the right of each row.
plot_data$estimate_label <- with(
  plot_data,
  sprintf("%.2f (%.2f–%.2f), p = %.3g", or, or_lci95, or_uci95, pval)
)

#Plot Figure 1 with MR results stratified by outcome dataset
ggplot(plot_data, aes(x = or, y = plot_row, colour = outcome_label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(
    aes(xmin = or_lci95, xmax = or_uci95),
    orientation = "y",
    width = 0.15
  ) +
  geom_point(size = 2.8) +
  geom_text(
    aes(label = estimate_label),
    x = Inf, hjust = -0.1, size = 3.5, colour = "black"
  ) +
  scale_colour_manual(values = c("MVP" = "#0072B2", "FinnGen" = "#D55E00")) +
  scale_x_log10() +
  coord_cartesian(clip = "off") +
  labs(
    title = "Genetically predicted GERD and diaphragmatic hernia",
    subtitle = "Values on the right are odds ratios with 95% confidence intervals",
    x = "Hernia OR per one-unit increase in genetically predicted GERD log odds",
    y = NULL
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    plot.margin = margin(t = 10, r = 185, b = 10, l = 10)
  )

#Plot Figure 2 with pooled MR results stratified by MR method

#Create list of the methods to stratify by
method_order <- c(
  "Inverse variance weighted",
  "Weighted median",
  "Weighted mode",
  "MR Egger"
)

#Function that pools results by inputted method
#Input method name, returns a dataframe with pooled beta and SE
pool_one_method <- function(method_name) {
  rows <- subset(
    mr_results_total,
    method == method_name & outcome_label %in% c("MVP", "FinnGen")
  )
  
  stopifnot(nrow(rows) == 2, length(unique(rows$outcome_label)) == 2)
  
  weights <- 1 / rows$se^2
  pooled_b <- weighted.mean(rows$b, weights)
  pooled_se <- sqrt(1 / sum(weights))
  
  data.frame(method = method_name, b = pooled_b, se = pooled_se)
}

#Run the pooling calculation once per method
#Then calculate OR for the new pooled restuls
pooled_results <- do.call(rbind, lapply(method_order, pool_one_method))
pooled_results <- generate_odds_ratios(pooled_results)

#4 rows in the table pooling per method with OR and 95% CI bounds
pooled_results[, c("method", "or", "or_lci95", "or_uci95")]

#Plot Figure 2 with pooled meta-analysis results
pooled_results$method <- factor(
  pooled_results$method,
  levels = rev(method_order)
)

#Calculate pval for pooled results
pooled_results$pval <- with(pooled_results, 2 * pnorm(-abs(b / se)))

pooled_results$estimate_label <- with(
  pooled_results,
  sprintf("%.2f (%.2f–%.2f), p = %.3g", or, or_lci95, or_uci95, pval)
)

ggplot(pooled_results, aes(x = or, y = method)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(
    aes(xmin = or_lci95, xmax = or_uci95),
    orientation = "y",
    width = 0.15
  ) +
  geom_point(size = 2.8) +
  geom_text(aes(label = estimate_label), x = Inf, hjust = -0.1, size = 3.5) +
  scale_x_log10() +
  coord_cartesian(clip = "off") +
  labs(
    title = "Pooled MR estimates by method",
    subtitle = "Exploratory fixed-effect summaries of MVP and FinnGen",
    x = "Hernia OR per one-unit increase in genetically predicted GERD log odds",
    y = NULL
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    plot.margin = margin(t = 10, r = 185, b = 10, l = 10)
  )


