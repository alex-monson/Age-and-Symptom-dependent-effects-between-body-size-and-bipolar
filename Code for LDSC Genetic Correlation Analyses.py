#Code for LDSC Genetic Correlation Analyses in Python ldsc package version 2.0.1
##########################################################
#Created by Alex Monson, Robyn Wootton, February 2025
#LDSC analyses were carried out using the computational facilities 
# of the Advanced Computing Research Centre, University of Bristol 
# - http://www.bristol.ac.uk/acrc/.
#Note. LDSC Correlations were rain pairwise for all our phenotypes
#with the addition of schizophrenia. Data is derived from GWAS summary statistics
##########################################################

#load packages and language into environment (if needed i.e., if using shell scripts)
module load languages/python/ldsc-2.0.1

#########################
#PREPARE PHENOTYPE 1
#get total N for PHENOTYPE 1
# E.g., adult BMI = 681275

#munge the sumstats
#merge function restricts SNPs to match a predefined reference panel 
# e.g., hapmap3 SNPS according to the European 1000 Genomes LD reference panel
munge_sumstats.py \
--sumstats [PHENOTYPE 1 FILE NAME] \
--N [PHENOTYPE 1 TOTAL SAMPLE SIZE] \
--out [NAME OF PHENOTYPE 1] \
--merge-alleles eur_w_ld_chr/w_hm3.snplist
--ignore Z
#Note ignore Z is optional. Only use if a Z column is specified in your dataset

#########################
#PREPARE PHENOTYPE 2
#get total N for PHENOTYPE 2

#munge the sumstats
munge_sumstats.py \
--sumstats [PHENOTYPE 2 FILE NAME] \
--N [PHENOTYPE 2 TOTAL SAMPLE SIZE] \
--out [NAME OF PHENOTYPE 2] \
--merge-alleles eur_w_ld_chr/w_hm3.snplist
--ignore Z
#will output a file name in format .sumstats.gz
########################
# Run the LD Score Regression
ldsc.py \
--rg [NAME OF PHENOTYPE 1.sumstats.gz], [NAME OF PHENOTYPE 2.sumstats.gz] \
--ref-ld-chr eur_w_ld_chr/ \
--w-ld-chr eur_w_ld_chr/ \
--out [NAME OF OUTPUT]
less [NAME OF OUTPUT].log #read the output