#Code for Mendelian Randomisation Analyses Using R Script on R version 4.3.2
#############################################################################
##This script follows the two-sample MR analysis plan template. 
#Created by Alex Monson & Robyn Wootton, July 2025
#MR PRESSO analyses were carried out using the computational facilities 
# of the Advanced Computing Research Centre, University of Bristol 
# - http://www.bristol.ac.uk/acrc/
################################################################################
## Contents
# Load required packages 
# Data structure for TwoSampleMR package
# 3. Strength of the genetic instrument
# 7. Harmonising Exposure and Outcome Data 
# 8/9. The MR Analysis
# 10. MR Egger Sensitivity Checks
# 11. Tests for Pleiotropy 
# 14. Test for reverse causation
# 12. Visual Inspection
# 16. Multivariable MR

##############################################################################
#########                       Load packages                     ############
##############################################################################
install.packages("devtools")
install.packages("MRPRESSO")
remotes::install_github("WSpiller/MVMR")
install.packages("simex")
remotes::install_github('MRCIEU/TwoSampleMR')
install.packages("ggplot2")
install.packages("dplyr")

library(ggplot2)#to create plots
library(dplyr)
library(devtools)
library(TwoSampleMR)#version 0.6.2
library(MRPRESSO)#version 1.0
library(MVMR)#version 0.4.2
library(simex)#version 1.8

#############################################################################
#########                  Data Structure                        ############
#############################################################################
#The data structure for the two-sample MR package is explained here:
# https://mrcieu.github.io/TwoSampleMR/articles/index.html

## Here is an example of the required column headers. 
# Phenotype 	  SNP 	 		 effect_allele.exposure 	other_allele.exposure 	eaf.exposure    beta.exposure 	 se.exposure		  pval.exposure
# Adult_BMI 	rs1000000 		A 				                 G 					          0.22190          0.0001            0.0021        	9.6e-01


#Reading in data files (note alternative methods are possible)
##################################################
#####            For Exposures:             ######
##################################################

#Adult BMI
exp_dat <- read_exposure_data(
  filename = "[NAME OF YOUR DATA FILE]",
  sep = "\t",
  snp_col = "SNP",
  beta_col = "BETA",
  se_col = "SE",
  effect_allele_col = "Tested_Allele",
  other_allele_col = "Other_Allele",
  eaf_col = "Freq_Tested_Allele_in_HRS",
  pval_col = "P",
  samplesize_col = "N"
)


#Child Body Size
exp_dat <- read_exposure_data(
  filename="[NAME OF YOUR DATA FILE]",
  sep = "\t",
  snp_col = "ID",
  beta_col = "B",
  se_col = "SE",
  eaf_col = "Effect_AF",
  effect_allele_col = "ALT",
  other_allele_col = "REF",
  pval_col = "P",
)



#Adult Body Size (for MVMR)
exp_dat <- read_exposure_data(
  filename="[NAME OF YOUR DATA FILE]",
  sep = "\t",
  snp_col = "SNP",
  beta_col = "BETA",
  se_col = "SE",
  eaf_col = "A1FREQ",
  effect_allele_col = "ALLELE1",
  other_allele_col = "ALLELE0",
  pval_col = "P_LINREG",
)


# MDD Exposure: top 10k SNP hits Adams et al. 2025
exp_dat <- read_exposure_data(
  filename = "[NAME OF YOUR DATA FILE]",
  sep = "\t",
  snp_col = "ID",
  beta_col = "BETA",
  se_col = "SE",
  effect_allele_col = "EA",
  other_allele_col = "NEA",
  eaf_col = "FCAS",
  pval_col = "PVAL"
)


#Bipolar disorder overall Exposure: PGC Tophits (note. comma delimited for csv files)
exp_dat <- read_exposure_data(
  filename = "[NAME OF YOUR DATA FILE]",
  sep = ",",
  phenotype_col = "BD",
  snp_col = "SNP",
  beta_col = "OR",
  se_col = "SE",
  effect_allele_col = "A1",
  other_allele_col = "A2",
  eaf_col = "HRC_FRQ_A1",
  pval_col = "P"
)


#Schizophrenia GWAS used in LDSC
#for new PGC Schizophrenia European ancestry only
#filename="PGC.W3.SZ.EUR.tsv"


#converting odds ratios to log odds (if GWAS only reports OR) for analyses.
#Note this was only implemented for our bipolar exposure
#exp_dat$beta.exposure <- log(exp_dat$beta.exposure)

#restricting snps to subset below genome-wide significance threshold at p < 5x10^-8
exp_dat <- subset(exp_dat,pval.exposure <=5*10^-8)

#################################################################
########		             For Outcomes				            #########
#################################################################



#MDD 
#(23and me removed, UKB removed) 
# N = 357,636 cases and 1,281936 controls

out_dat<- read_outcome_data(snps = exp_dat$SNP, 
                            filename = "[NAME OF YOUR DATA FILE]", 
                            sep = "\t", 
                            snp_col = "ID",
                            beta_col = "BETA",
                            se_col = "SE",
                            effect_allele_col = "EA", 
                            other_allele_col = "NEA",
                            eaf_col = "FCAS",
                            pval_col = "PVAL")



#Bipolar disorder overall
out_dat <- read_outcome_data(
  snps = exp_dat$SNP,
  filename = "[NAME OF YOUR DATA FILE]",
  sep = " ",
  snp_col = "SNP",
  beta_col = "OR",
  se_col = "SE",
  effect_allele_col = "A1",
  other_allele_col = "A2",
  eaf_col = "HRC_FRQ_A1",
  pval_col = "P"
)
out_dat$beta.outcome <- log(out_dat$beta.outcome)




#for BDI
out_dat <- read_outcome_data(
  snps = exp_dat$SNP,
  filename = "[NAME OF YOUR DATA FILE]",
  sep = "\t",
  snp_col = "ID",
  beta_col = "BETA",
  se_col = "SE",
  effect_allele_col = "A1",
  other_allele_col = "A2",
  eaf_col = "FCAS",
  pval_col = "PVAL"
)


#for BDII
out_dat <- read_outcome_data(
  snps = exp_dat$SNP,
  filename = "[NAME OF YOUR DATA FILE]",
  sep = "\t",
  snp_col = "ID",
  beta_col = "BETA",
  se_col = "SE",
  effect_allele_col = "A1",
  other_allele_col = "A2",
  eaf_col = "FCAS",
  pval_col = "PVAL"
)


#Mania - derived from GWAS by subtraction
exp_dat <- read_exposure_data(
  filename = "[NAME OF YOUR DATA FILE]",
  sep = "\t",
  snp_col = "SNP",
  beta_col = "est",
  se_col = "SE",
  effect_allele_col = "A1",
  other_allele_col = "A2",
  pval_col = "Pval_Estimate"
)


#Subthreshold mania

out_dat <- read_outcome_data(
  filename = "[NAME OF YOUR DATA FILE]",
  snps = exp_dat$SNP,
  sep = "\t",
  snp_col = "variant_id",
  beta_col = "beta",
  se_col = "standard_error",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  eaf_col = "effect_allele_frequency",
  pval_col = "p_value",
)


#Deppressive symptoms

out_dat <- read_outcome_data(
  filename="[NAME OF YOUR DATA FILE]",
  snps = exp_dat$SNP,
  sep = "\t",
  snp_col = "ID",
  beta_col = "B",
  se_col = "SE",
  eaf_col = "Effect_AF",
  effect_allele_col = "ALT",
  other_allele_col = "REF",
  pval_col = "P",
)

#Adult BMI (outcome for reverse analyses)
out_dat <- read_outcome_data(
  filename = "[NAME OF YOUR DATA FILE]",
  snps = exp_dat$SNP,
  sep = "\t",
  snp_col = "SNP",
  beta_col = "BETA",
  se_col = "SE",
  effect_allele_col = "Tested_Allele",
  other_allele_col = "Other_Allele",
  eaf_col = "Freq_Tested_Allele_in_HRS",
  pval_col = "P",
  samplesize_col = "N"
)


#converting odds ratios to betas for outcome GWASs if required
#Note this was only implemented for our bipolar overall outcome 
#out_dat$beta.outcome <- log(out_dat$beta.outcome)


################################################################################
#########         3. Strength of the genetic instrument             ############
################################################################################
##Restrict the exposure data to independent SNPs only
exp_dat <- clump_data(exp_dat, clump_r2 = 0.01, clump_kb = 1000)


## Calculate the F statistic for the exposure
#General rule of thumb is that F>10 is not a weak instrument
BetaXG <- exp_dat$beta.exposure
seBetaXG <- exp_dat$se.exposure

BXG = abs(BetaXG)         # gene--exposure estimates are positive  

F   = BXG^2/seBetaXG^2    # calculates F per SNP
mF  = mean(F)             # calculates mean F for the whole instrument


## Calculate the exposure R2 from the sumstats
#Note. This will be an over estimate due to winner's curse
#If you have variance explained in an independent sample then this will be a better estimate

N <-#GWAS sample size
  
  exp_dat$r2 <- (2*(exp_dat$beta^2)* exp_dat$eaf*(1-exp_dat$eaf))/
  (2*(exp_dat$beta^2)* exp_dat$eaf*(1-exp_dat$eaf)+(exp_dat$se^2)*2*N* exp_dat$eaf*(1-exp_dat$eaf))


#total variance explained by the instrument:
sum(exp_dat$r2)
sum(exp_dat$r2)*100

################################################################################
#########      7. Harmonising Exposure and Outcome Data             ############
################################################################################

# harminising data (NOTE: action 2 means check palindromes using EAF)
data <- harmonise_data( 
  exposure_dat = exp_dat ,
  outcome_dat = out_dat,
  action = 2
)


################################################################################
#########                8 and 9. The MR Analysis                   ############
################################################################################

#to see which methods you can include use mr_method_list()
results<- mr(data, method_list=c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode"))

#to generate confidence intervals and odds ratios for binary outcomes
results_or<- generate_odds_ratios(results)


################################################################################
#########              10. MR Egger Sensitivity Checks             	############
################################################################################

##Regression Dilution Isquared
#Are MR Egger estimates valid? 
#Isq >0.9 = ok to report normal MR Egger estimate
#0.6<Isq>0.9 = perform SIMEX correction corrects to estimate test stats at no measurement error 
#ask if this gives corrected treatment effects for SNPs with measurement error and pot pleiotropy removed?
#Isq<0.6 do not report MR Egger at all

# I-squared function
Isq <- function(y,s){
  k          = length(y)
  w          = 1/s^2; sum.w  = sum(w)
  mu.hat     = sum(y*w)/sum.w  
  Q          = sum(w*(y-mu.hat)^2)
  Isq        = (Q - (k-1))/Q
  Isq        = max(0,Isq)
  return(Isq)
}
# I2 is measure of ratio between study heterogeneity of treatment effect (TE) divided by between study het of TE
# and (added with) est within study variability 
#W is a function of the weight of treatment effect for each study with var. i.e., inverse of 
#estimated TE for study added with est var of distribution of TE for study j
#Q should not be sig  n higher than K-1 (i.e., df for no. studies/snps)


#Calculate the regression dilution Isq. 
BetaXG   = data$beta.exposure
seBetaXG = data$se.exposure 
seBetaYG <- data$se.outcome

# gene--exposure estimates are positive  
BXG  = abs(BetaXG)  

Isq_weighted <- Isq((BXG/seBetaYG),(seBetaXG/seBetaYG)) #weighted

Isq_unweighted <- Isq(BXG,seBetaXG) #unweighted


## SIMEX Correction
# If the Isquared is between 0.6 and 0.9, conduct a SIMEX correction

BetaXG   = data$beta.exposure
BetaYG <- data$beta.outcome
seBetaXG = data$se.exposure
seBetaYG <- data$se.outcome

BYG <- BetaYG*sign(BetaXG) # Pre-processing steps to ensure all gene--exposure estimates are positive
BXG <- abs(BetaXG)  # gene--exposure estimates are positive  

# MR-Egger regression (weighted) 
Fit1 <- lm(BYG ~ BXG,weights=1/seBetaYG^2,x=TRUE,y=TRUE)

# MR-Egger regression (unweighted)
Fit2 <- lm(BYG~BXG,x=TRUE,y=TRUE) 

# Simulation extrapolation 
mod.sim1 <- simex(Fit1,B=10000, measurement.error = seBetaXG, SIMEXvariable="BXG",fitting.method ="quad",asymptotic="FALSE") 
mod.sim2 <- simex(Fit2,B=10000, measurement.error = seBetaXG, SIMEXvariable="BXG",fitting.method ="quad",asymptotic="FALSE") 
mod1<-summary(mod.sim1)
mod2<-summary(mod.sim2)


#calculate 95% confidence intervals
sqrt(mod.sim1$variance.jackknife["BXG", "BXG"])
beta <- mod.sim1$coefficients["BXG"]
se_beta <- sqrt(mod.sim1$variance.jackknife["BXG", "BXG"])
ci <- c(beta - 1.96 * se_beta, beta + 1.96 * se_beta)


#inputting simex corrected mr egger values
simex1<- as.data.frame(mod1$coefficients)
simex2<-as.data.frame(mod2$coefficients)

#Replacing raw MR Egger values with SIMEX corrected values in results dataframe
results$b[results$method == "MR Egger"] <- simex1["BXG", "jackknife.Estimate"]
results$se[results$method == "MR Egger"] <- simex1["BXG", "jackknife.Std..Error"]
results$pval[results$method == "MR Egger"]<- simex1["BXG", "jackknife.Pr...t.."]


#################################################################
########	          11. Tests for Pleiotropy            #########
#################################################################

##Estimating heterogeneity
mr_het <- mr_heterogeneity(data)


##MR Egger Intercept
# Estimate the degree of bias due to directional horizontal pleiotropy
mr_egger_int <- mr_pleiotropy_test(data)

#########################################################
######	     14. Test for reverse causation      ########
#########################################################

## Steiger filtering
#continuous exposures/outcomes must contain: samplesize and units="SD"
#binary exposures/outcomes must contain: samplesize, ncase, ncontrol, prevalence and units="log odds"

#Sample sizes for GWAS datasets
#Exposures
# Adult BMI N 681,275
#Child Body size and Adult Body size N 453169


#Outcomes
#MDD
#N cases = 357636  n controls = 1281936 n total = 1639572
# BD
#N cases = 57833 n controls = 722909 n total = 780742
#BDI
# N cases = 25060 n controls = 449978 n total = 475038
#BDII
#N cases =6781  n controls =364075 n total = 370856
#EM
#N cases =8449  n controls =138388 n total = 146837
#Depressive symptoms
#N 161,460 

#Note. Prevalence for exposures or outcomes are based off of epidemiological papers. They were inputted as such:

#MDD = 0.15
#BD = 0.02
#BDI = 0.01
#BDII = 0.01
#Ever Manic = 0.1


#e.g. for a binary exposure...
data$samplesize.exposure<-
  data$ncase.exposure<-
  data$ncontrol.exposure<-
  data$units.exposure<-"log odds"
data$prevalence.exposure<-#inputted from list above
  
  
  #for continuous exposure 
  data$samplesize.exposure <-
  data$units.exposure<-"SD"

# For a binary outcome
data$samplesize.outcome <- 
  data$ncase.outcome <- 
  data$ncontrol.outcome <- 
  data$units.outcome<- "log odds"
data$prevalence.outcome<-
  
  #and e.g. for a continuous outcome...
  data$samplesize.outcome<-
  data$units.outcome<-"SD"


#Run Steiger filtering
analysis_df <- subset(data, data$mr_keep==TRUE)
steiger <- steiger_filtering(analysis_df)

#Reporting of number of false and true snps and percentage true
false <- length(steiger$steiger_dir[steiger$steiger_dir == FALSE])
true <- length(steiger$steiger_dir[steiger$steiger_dir == TRUE])
percent <- (true/(true+false))*100


#calculate MR results for filtered snps if proportion of true snps is below 90%
#Filtering to only snps r2 values greater in exposure than outcome -> 'true SNPs'
true_snps <- subset(steiger, steiger$steiger_dir == T)

#Rerun MR analysis with only 'true snps'
results_steiger_filtered<- mr(true_snps, method_list=c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode"))
results_or_steiger<- generate_odds_ratios(results_steiger_filtered)



################################################################################
#########               12. Visual Inspection                   			  ########
################################################################################
library(ggplot2)
library(devtools)

## Scatter Plot
# Shows the distribution of the SNP-exposure effects against the SNP-outcome effects
# Includes the main MR methods plotted
p1 <- mr_scatter_plot(results, data)
ggsave(p1[[1]], file="Scatter_plot.png", width=7, height=7)

## Leave-one-out Analysis
# Re-runs the IVW analysis, leaving one SNP out at a time
# Check effects are not driven by a single SNP, estimate should stay relatively consistent 
res_loo <- mr_leaveoneout(data)
p2 <- mr_leaveoneout_plot(res_loo)
ggsave(p2[[1]], file="LOO_plot.png", width=7, height=10)


## Single SNP Analysis
# Calculates a Wald ratio for each individual SNP
# Check for outlier SNPs, estimates should stay relatively consistent across SNPs
res_single <- mr_singlesnp(data, all_method=c("mr_ivw","mr_egger_regression", "mr_weighted_median", "mr_weighted_mode"))
p3 <- mr_forest_plot(res_single)
ggsave(p3[[1]], file="Single_SNP_plot.png", width=7, height=10)



###########################################
######        MR PRESSO              ######
###########################################
library(MRPRESSO)

#Run MR PRESSO
mr_presso_result <- mr_presso(
  BetaOutcome = "beta.outcome",
  BetaExposure = "beta.exposure",
  SdOutcome = "se.outcome",
  SdExposure = "se.exposure",
  OUTLIERtest = TRUE,
  DISTORTIONtest = TRUE,
  data = data,
  NbDistribution = 7000,#can change depending on the sensitivity you wish to have
  SignifThreshold = 0.05   
)

#View the results

#distortion and outlier tests
print(mr_presso_result)
#MR IVW analyses with all snps then with significant outliers removed  
print(mr_presso_result$`Main MR results`)

#####################################################
#########         16. MVMR               ############
####################################################



#read in Child Body Size Full Summary Stats
exp_dat <- read_exposure_data(
  filename="[CHILD BODY SIZE FILE NAME]",
  sep = "\t",
  snp_col = "ID",
  beta_col = "B",
  se_col = "SE",
  eaf_col = "Effect_AF",
  effect_allele_col = "ALT",
  other_allele_col = "REF",
  pval_col = "P",
)



#Adult Body Size 
exp2_dat <- read_exposure_data(
  filename="[ADULT BODY SIZE FILE NAME]",
  sep = "\t",
  snp_col = "SNP",
  beta_col = "BETA",
  se_col = "SE",
  eaf_col = "A1FREQ",
  effect_allele_col = "ALLELE1",
  other_allele_col = "ALLELE0",
  pval_col = "P_LINREG",
)

#restrict snps in both exposures to below genome-wide significance
exp_dat <- subset(exp_dat, exp_dat$pval.exposure<5e-8)
exp2_dat <- subset(exp2_dat, exp2_dat$pval.exposure<5e-8)

#label exposures 1 and 2
exp_dat$id.exposure<- 1
exp2_dat$id.exposure<- 2

#Merge the dataframes
exposures <- rbind(exp_dat, exp2_dat)

#Check for overlaping SNPs
n_occur <- data.frame(table(exposures$SNP))
freq_table<-table(n_occur$Freq)
# freq_table: report no. duplicated snps as frequency of 2
#21 SNPs from finalised merged datasets


#keep only one of the duplicated SNPs
exposures<-distinct(exposures,SNP)


#Extract both sets of instruments from the exposure 1 GWAS

exp1_MV <- read_outcome_data(snps = exposures$SNP, filename = "[CHILD BODY SIZE FILE NAME]", sep = "\t", snp_col = "ID",
                             beta_col = "B",
                             se_col = "SE",
                             effect_allele_col = "ALT",
                             other_allele_col = "REF",
                             pval_col = "P",
                             eaf_col = "Effect_AF",) 
exp1_MV$id.outcome <- 1
exp1_MV$Phenotype<- "child body size"


#ensuring that exposure 2 (Adult BS) only contains snps that are present in the exposure 1 (Child BS) gwas
t_exp_dat1<-exp2_dat[exp2_dat$SNP %in% exp1_MV$SNP, ]

#New adult BS dataset with independent snps also in child BS GWAS 
adult_bs_pure<-clump_data(t_exp_dat1, clump_kb = 1000, clump_r2 = 0.01)



#Extract the instruments from the second exposure
exp2_MV<- read_outcome_data(snps = exposures$SNP, filename = "[ADULT BODY SIZE FILE NAME]", sep = "\t",snp_col = "SNP",
                            beta_col = "BETA",
                            se_col = "SE",
                            effect_allele_col = "ALLELE1",
                            other_allele_col = "ALLELE0",
                            eaf_col = "A1FREQ",
                            pval_col = "P_LINREG")
exp2_MV$id.outcome<- 2
exp2_MV$Phenotype<- "adult body size"



#ensuring that exposure 1 (Child BS) only contains snps that are present in the exposure 2 (Adult BS) GWAS
t_exp_dat2<-exp_dat[exp_dat$SNP %in% exp2_MV$SNP, ]

#New child BS dataset with independent snps also in adult BS GWAS 
child_bs_pure <-clump_data(t_exp_dat2, clump_kb = 1000, clump_r2 = 0.01)

#reassigning exposure dataframes to ensure they contain only overlapping, independent snps
exp_dat<- child_bs_pure
exp2_dat <- adult_bs_pure

#label exposures 1 and 2
# 1 = child BS
# 2 = Adult BS
exp_dat$id.exposure<- 1
exp2_dat$id.exposure<- 2

#Merge the dataframes
exposures <- rbind(exp_dat, exp2_dat)

#Check for overlaping SNPs
n_occur <- data.frame(table(exposures$SNP))
freq_table<-table(n_occur$Freq)
#around 4 were duplicated (freq=2)


#keep only one of the duplicated SNPs
exposures<-distinct(exposures,SNP)


#Extract both sets of instruments from the exposure 1 GWAS

exp1_MV <- read_outcome_data(snps = exposures$SNP, filename = "[CHILD BODY SIZE FILE NAME]", sep = "\t", snp_col = "ID",
                             beta_col = "B",
                             se_col = "SE",
                             effect_allele_col = "ALT",
                             other_allele_col = "REF",
                             pval_col = "P",
                             eaf_col = "Effect_AF",) 
exp1_MV$id.outcome <- 1
exp1_MV$Phenotype<- "child body size"


#Extract the instruments from the second exposure
exp2_MV<- read_outcome_data(snps = exposures$SNP, filename = "[ADULT BODY SIZE FILE NAME]", sep = "\t",snp_col = "SNP",
                            beta_col = "BETA",
                            se_col = "SE",
                            effect_allele_col = "ALLELE1",
                            other_allele_col = "ALLELE0",
                            eaf_col = "A1FREQ",
                            pval_col = "P_LINREG")
exp2_MV$id.outcome<- 2
exp2_MV$Phenotype<- "adult body size"


#Merge them to extract from outcome
exposures <- rbind(exp1_MV, exp2_MV)

#Turn outcome to exposure to clump
names(exposures) <- gsub("outcome", "exposure", names(exposures))

#Clump the data
exposures$id.exposure[exposures$id.exposure == "2"] <- "1"
exposures<- clump_data(exposures, clump_r2=0.01, clump_kb = 1000)


#Split again to harmonise based on exposure id
exposures$id.exposure[exposures$Phenotype=="child body size"] <- 1
exposures$id.exposure[exposures$Phenotype=="adult body size"] <- 2
exp1 = split(exposures, exposures$id.exposure)[['1']]
exp2 = split(exposures, exposures$id.exposure)[['2']]

#Harmonise exposure1 on exposure 2
#To ensure that the SNPs are aligned correctly
names(exp2) <- gsub("exposure", "outcome", names(exp2))

exposures<- harmonise_data(exp1, exp2)

subset(exposures, exposures$mr_keep==F)

#Keep only snps MrKeep= TRUE
exposures<- exposures[exposures$mr_keep== TRUE, ]


#Split the tables
exp1_H<- subset(exposures, id.exposure== id.exposure[1], 
                select= c(SNP, exposure, id.exposure, effect_allele.exposure, 
                          other_allele.exposure, beta.exposure,eaf.exposure, se.exposure, pval.exposure))
#Split the tables
exp2_H<- subset(exposures, id.outcome== id.outcome[2], 
                select= c(SNP, outcome, id.outcome, effect_allele.outcome, 
                          other_allele.outcome, beta.outcome,eaf.exposure, se.outcome, pval.outcome))

#Turn outcome column header to exposure to merge the exposure datasets
names(exp2_H) <- gsub("outcome", "exposure", names(exp2_H))


#Merge the harmonised datasets
Exposures_H<- rbind(exp1_H, exp2_H)
Exposures_H["Phenotype"]<- NA
Exposures_H$Phenotype[Exposures_H$id.exposure == 1] <- "child body size"
Exposures_H$Phenotype[Exposures_H$id.exposure == 2] <- "adult body size"


#Extract from the outcome. Use to the specific names of columns for each outcome as outlined in reading in data section
outcome<- read_outcome_data(snps = Exposures_H$SNP, filename = "[MDD FILE NAME]", sep = "\t", snp_col = "ID",
                            beta_col = "BETA",
                            se_col = "SE",
                            effect_allele_col = "EA",
                            other_allele_col = "NEA",
                            eaf_col = "FCAS",
                            pval_col = "PVAL")



#harmonise the exposures and outcome
mv_data<- harmonise_data(Exposures_H, outcome)

#Keep only rows where mr keep = True i.e., quality control

mv_data<- mv_data[mv_data$mr_keep== TRUE, ]


#format to analyse with MVMR package
bX1<- c(mv_data$beta.exposure[mv_data$id.exposure== 1])
bX2<- c(mv_data$beta.exposure[mv_data$id.exposure== 2])
bY<- c(mv_data$beta.outcome[mv_data$id.exposure== 1])
bYse<- c(mv_data$se.outcome[mv_data$id.exposure== 1])
bXse1<- c(mv_data$se.exposure[mv_data$id.exposure== 1])
bXse2<- c(mv_data$se.exposure[mv_data$id.exposure== 2])


#Merge them into one dataframe
df<- data.frame(bX1, bXse1, bX2, bXse2, bY, bYse)

df_mvmr<- format_mvmr(df[, c(1, 3)], df[,5], df[,c(2, 4)], df[, 6])


# Compute covariance matrix
covEX <- cov(cbind(bX1, bX2))

# Extract elements
varX1  <- covEX[1, 1]
varX2  <- covEX[2, 2]
cov12  <- covEX[1, 2]

# Build gencov list. If exposures are highly covaried then consider not applying MVMR Egger
gencov_list <- list(
  c(varX1, cov12),   # covariances for child body size
  c(cov12, varX2)    # covariances for adult body size
)


###############################################################
#######        Run the MV analysis IVW method        ##########
###############################################################

# Run IVW MVMR with covariance specified
res <- ivw_mvmr(df_mvmr, gencov = gencov_list)


mv_data <- mv_data$id.exposure

#Conditional F statistic estimation
Fstat<- strength_mvmr(df_mvmr, gencov= 0)

#Test for horizontal pleiotropy - Q statistic
ptr<-pleiotropy_mvmr(df_mvmr, gencov=0)

#format as df
MVMR_IVW_res<-as.data.frame(res)

# add column with odds ratio converted from betas
MVMR_IVW_res$OR <- exp(res[,1])

#Calculate the 95% confidence interval (CI) IVW
MVMR_IVW_res$LCI <- exp(MVMR_IVW_res[,1] - 1.96 * MVMR_IVW_res[,2])
MVMR_IVW_res$UCI <- exp(MVMR_IVW_res[,1] + 1.96 * MVMR_IVW_res[,2])

#display results
cat("
MVMR IVW results - (exp1), (exp2)
")
print(MVMR_IVW_res)
