#################################################################
# Running LDSC Genetic corrleation analyses
# Project title: Symptom and Age Dependent Casual Effects of Body Size on Bipolar Disorder: A Mendelian Randomisation Study
# Author: Alex Monson
# Last date accessed: 03/12/2000
#################################################################


#install packages/ setup
install.packages("devtools")
library(devtools)
pak::pak("GenomicSEM/GenomicSEM")
pkgbuild::check_build_tools(debug = TRUE)
require(GenomicSEM)

package_version("GenomicSEM")

package_
##########################################
# Calculating Effective N for case control GWAS
#
#########################################

#SNP-wise Efeective N (Neff) was used if available in the summary statistics


#If an Effective N is not provided in the GWAS summary statistics then Neff was estimated:


#For subthreshold mania MAF was not provided but we have case control N
#We follow code provided by the wiki of the Genomic SEM package:
#Please consult below for further details on the method:
#https://github.com/GenomicSEM/GenomicSEM/wiki/2.1-Calculating-Sum-of-Effective-Sample-Size-and-Preparing-GWAS-Summary-Statistics 


subthreshold_mania_sumstats<-fread("[file_name]",data.table=FALSE)
head(subthreshold_mania_sumstats)

#rename SNP column so it can be read by package
subthreshold_mania_sumstats<- subthreshold_mania_sumstats %>%
  rename(SNP = variant_id)

#read in reference pannel to obtain MAF
ref<-fread("reference.1000G.maf.0.005.txt",data.table=FALSE)

#subset reference file to just SNP and MAF
attach(ref)
ref<-data.frame(SNP,MAF)

#merge sumstats and reference file
subthreshold_mania_sumstats<-inner_join(subthreshold_mania_sumstats,ref,by="SNP")
head(subthreshold_mania_sumstats)

#Taken from hypothetical situation where EAF is not available and Neff must be calculated

#calculate effective sample size implied by GWAS summary statistics 
subthreshold_mania_sumstats$Neff<-4/((2*subthreshold_mania_sumstats$MAF*(1-subthreshold_mania_sumstats$MAF))*subthreshold_mania_sumstats$standard_error^2)

mean(subthreshold_mania_sumstats$Neff)

#calculate total effective N to cap backed out Neff
#i.e., capping based on their 'reported'effective sample size from their Ncase Ncontrol
#which is 31,851 for subthreshold mania
Ncases<-8449
Ncontrols<-138388
v<-Ncases/(Ncases+Ncontrols)
TotalNeff<-4*v*(1-v)*(Ncases+Ncontrols)

#cap at 1.1 of total effective N
subthreshold_mania_sumstats$Neff<-ifelse(subthreshold_mania_sumstats$Neff > 1.1*TotalNeff, 1.1*TotalNeff, subthreshold_mania_sumstats$Neff)

#lower limit of 0.5 of total effective N
subthreshold_mania_sumstats$Neff<-ifelse(subthreshold_mania_sumstats$Neff < 0.5*TotalNeff, 0.5*TotalNeff, subthreshold_mania_sumstats$Neff)

summary(subthreshold_mania_sumstats$Neff)
' Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
  15926   27611   30725   29273   32284   35037 '

###############################
#For Mania

#As this was derived from a GWAS by subtraction relying on case control numbers as for subthreshold mania could potentially be misleading
#Therefore we cap Neff by the 1st and 99th percentile

Mania_sumstats$Neff <-4/((2*Mania_sumstats$MAF*(1-Mania_sumstats$MAF))*Mania_sumstats$SE^2)
summary(Mania_sumstats$Neff)

#As the Ncases and Ncontrols is difficult to calculate with a GWAS by subtraction we will empirically cap
Mania_sumstats$Neff<- Mania_sumstats$Neff[is.finite(Mania_sumstats$Neff) & Mania_sumstats$Neff > 0]

# Calculate empirical caps: CURRENTLY THIS HAS BEEN USED TO MUNGE THE SUMSTATS
lower <- quantile(Mania_sumstats$Neff, 0.01)
upper <- quantile(Mania_sumstats$Neff, 0.99)


Mania_sumstats$Neff <- pmin(pmax(Mania_sumstats$Neff, lower), upper)

summary(Mania_sumstats$Neff)# Mean = 38260

#Note that when using the case control numbers from the derive Bipolar disorder GWAS by O'Connell et al. 
#and using the method specified on the Genomic SEM Github wiki, the Neff is relatively similar:
# Therefore these different approaches are unlikely to affect our results substantially
#Note that 38260 is used as the effective N during Steiger filtering analyses for Mania

Ncases<-27196
Ncontrols<-43792
v<-Ncases/(Ncases+Ncontrols)
TotalNeff<-4*v*(1-v)*(Ncases+Ncontrols)
#cap at 1.1 of total effective N
Mania_sumstats$Neff<-ifelse(Mania_sumstats$Neff > 1.1*TotalNeff, 1.1*TotalNeff, Mania_sumstats$Neff)

#lower limit of 0.5 of total effective N
Mania_sumstats$Neff<-ifelse(Mania_sumstats$Neff < 0.5*TotalNeff, 0.5*TotalNeff, Mania_sumstats$Neff)

summary(Mania_sumstats$Neff)# Neff mean is now 39824



#############################
#If MAF was not provided but EAF was
#MAF was calculated SNP-wise from EAF e.g., 

#calculate MAF for munge filtering
Adult_BMI_sumstats$MAF <- pmin(
  Adult_BMI_sumstats$EAF,
  1 - Adult_BMI_sumstats$EAF
)


#For all other summary statiscs SNP-wise Neff was provided

#####################################
#If MAF and EAF is not provided but allele frequencies and sample sizes for cases and controls respectively
#were provided then MAF was calculated as such:


sumstats_list <-c("sz_sumstats", "BD_II_sumstats", "BD_I_sumstats", "BD_sumstats","Mania_sumstats", "MDD_sumstats", "subthreshold_mania_sumstats")
sumstats_dfs <- mget(sumstats_list)

#derive directly from GWAS if folowing are all present
MAF_columns <- c("FCAS", "FCON", "NCAS", "NCON")

#calculate EAF when only reported in cases and controls
sumstats_dfs <- lapply(sumstats_dfs, function(df) {
  
  # Only calculate EAF this way if all four columns are present
  if (all(MAF_columns %in% names(df))) {
    
    # Calculate weighted effect allele frequency
    EAF <- (df$FCAS * df$NCAS + df$FCON * df$NCON) /
      (df$NCAS + df$NCON)
    df$EAF <-EAF
  }
  
  df
})


#Load these dfs back into your environment
list2env(sumstats_dfs, envir = .GlobalEnv)

#Compute MAF from EAF

sumstats_dfs <- lapply(sumstats_dfs, function(df) {
  
  if ("EAF" %in% names(df)) {
    df$MAF <- pmin(df$EAF, 1 - df$EAF)
  }
  df
})

sumstats_dfs <- lapply(sumstats_dfs, function(df) {
  df$N <- df$Neff
  df
})

list2env(sumstats_dfs, envir = .GlobalEnv)


#check column names and MAF
for (i in seq_along(sumstats_dfs)) {
  print(colnames(sumstats_dfs[[i]]))
  print(summary(sumstats_dfs[[i]]$MAF))
}


#remove N column and other unwanted columns which may be misread as Neff in munge 
#(we dont need N as we have derived all our Neff)
#NOTE THAT N is read during munging so only delete N column if an Neff column is provided

for (i in seq_along(sumstats_dfs)) {
  sumstats_dfs[[i]]$N <- NULL
  sumstats_dfs[[i]]$NEFFDIV2 <- NULL
  sumstats_dfs[[i]]$Neff_half <- NULL
}

##############
#Save summary statistics

#Ensure there are readable N OR Neff columns and MAF columns alonside a SNP column and A1 and A2
#Unconventional naming may result in files not being read properly.

#We provide naming conversions for common column names into readable names below:
sumstats_list <-c("sz_sumstats", "BD_II_sumstats", "BD_I_sumstats", "BD_sumstats","Mania_sumstats", "MDD_sumstats","Depp_sumstats", "subthreshold_mania_sumstats", "Adult_BMI_sumstats", "Child_BS_sumstats", "Adult_BS_sumstats")

sumstats_dfs <- mget(sumstats_list)

#sumstats_list <-c("Adult_BMI_sumstats", "adult_bs_sumstats", "child_bs_sumstats", "depp_sumstats")

# List of old and new column names
rename_pairs <- list(
  "ID" = "SNP",
  "variant_id" = "SNP",
  "RS" = "SNP",
  "POS" = "BP",
  "base_pair_location" = "BP",
  "#CHROM" = "CHR",
  "CHROM" = "CHR",
  "chromosome" = "CHR",
  "effect_Size" = "BETA",
  "est" = "BETA",
  "B" = "BETA",
  "beta" = "BETA",
  "effect_allele_frequency" = "EAF",
  "eaf" = "EAF",
  "HRC_FRQ_A1" = "EAF",
  "HRC_FRQ_A1" = "EAF",
  "A1FREQ" = "EAF",
  "PVAL" = "P",
  "p_value" = "P",
  "P_LINREG" = "P",
  "Pval_Estimate" = "P",
  "n" = "N",
  "effect_allele" = "A1",
  "other_allele" = "A2",
  "Tested_Allele" = "A1",
  "Other_Allele" = "A2",
  "ALLELE1" = "A1",
  "ALLELE0" = "A2",
  "ALT" = "A1",
  "REF" = "A2",
  "EA" = "A1",
  "NEA" = "A2",
  "standard_error" = "SE",
  "Freq_Tested_Allele_in_HRS" = "EAF",
  "Effect_AF" = "EAF"
)

sumstats_dfs <- lapply(sumstats_dfs, function(var) {
  
  for (old_name in names(rename_pairs)) {
    new_name <- rename_pairs[[old_name]]
    
    if (old_name %in% names(var)) {
      data.table::setnames(var, old_name, new_name)
    }
  }
  
  return(var)
})





###############
#Now the files have been prepared save them to your working directory

sumstats_dfs <- mget(sumstats_list)

#save files as data.frame name .txt
files <- file.path(getwd(), paste0(names(sumstats_dfs), ".txt"))

for (i in seq_along(sumstats_dfs)) {
  write.table(sumstats_dfs[[i]],
              files[i],
              sep = "\t",
              row.names = FALSE,
              quote = FALSE)
}



##############################################
#Munge summary statistics
##############################################


#Munge sumstats
files1 <-c("sz_sumstats", "BD_II_sumstats", "BD_I_sumstats", "BD_sumstats","Mania_sumstats", "MDD_sumstats","Depp_sumstats", "subthreshold_mania_sumstats", "Adult_BMI_sumstats", "Adult_BS_sumstats", "Child_BS_sumstats")
files <- paste0(files1, ".txt")
files1<-NULL


#Sample size is listed here
#We have prepared or used Neff for all dfs so can set N to NA and use Neff instead
#If traits are continuous and N is already provided then also set to NA

N = rep(NA, length(files))
#N=NA
#definte the imputation quality filter (only filters if INFO provided)
info.filter=0.9

#define the MAF filter
maf.filter=0.01


#define the reference file being used to allign alleles across summary stats
#here we are using hapmap3
hm3<-"eur_w_ld_chr/w_hm3.snplist"

#name the traits 
#Make sure this is same order as files vector
trait.names<-c("Sz","BD_II","BD_I", "BD","Man", "MDD","Depp", "SM", "Adult_BMI", "Adult_BS", "Child_BS")

#This will munge the sumstats and create sumstats.gz files used by LDSC
munge(
  files = files,
  hm3 = hm3,
  trait.names = trait.names,
  N = N,
  info.filter = info.filter,
  maf.filter = maf.filter
)

#########################################
#Run the LDSC analyses
#
#######################################

#Create filenames vector for LDSC
traits <- paste0(trait.names, ".sumstats.gz")

#for case controls if Neff is provided then set this to .5. For continuous traits set this to NA
sample.prev <- c(rep(.5, 7), rep(NA, 4))

#For case control traits base prevalence on epidemiological estimates from underlying population. For continuous set to NA
population.prev <- c(
  .01, .015, .015, .03, .03, .15, .05,
  NA, NA, NA, NA
)

#the folder of LD scores
ld<-"eur_w_ld_chr/"

#the folder of LD weights [typically the same as folder of LD scores]
wld<-"eur_w_ld_chr/"

#Run the LDSC
LDSCoutput <- GenomicSEM::ldsc(
  traits = traits,
  sample.prev = sample.prev,
  population.prev = population.prev,
  ld = ld,
  wld = wld,
  trait.names = trait.names,
  stand = TRUE
)

##############################################
# Estimate genetic correlation matrix using appropriate measures of uncertainty for genetic correlations 
# Note the rgs should be relatively unchanged from multivariable LDSC above, but SEs should be different
# See https://rpubs.com/JaFuente/rgmodel for details

RG_output <- GenomicSEM::rgmodel(LDSCoutput)

####################################
# Extract results

###################


R <- RG_output$R
V_R <- RG_output$V_R

# Assign phenotype names
dimnames(R) <- list(trait.names, trait.names)

# Identify all unique trait pairs
pair_idx <- which(lower.tri(R), arr.ind = TRUE)

# Extract corresponding SEs
SE <- sqrt(diag(V_R))

# Check that the ordering matches
stopifnot(length(SE) == nrow(pair_idx))

# Extract correlations
rg <- R[pair_idx]

# Calculate Z and p-values
Z <- rg / SE
P <- 2 * pnorm(abs(Z), lower.tail = FALSE)

# Calculate confidence intervals
CI_lower <- rg - 1.96 * SE
CI_upper <- rg + 1.96 * SE

# Combine into dataframe
pairwise_results <- data.frame(
  variable = rownames(R)[pair_idx[, 1]],
  var1 = colnames(R)[pair_idx[, 2]],
  rg = rg,
  SE = SE,
  Z = Z,
  P = P,
  CI_lower = CI_lower,
  CI_upper = CI_upper
)

# View results
pairwise_results
