## Age-and-Symptom-dependent-effects-between-body-size-and-bipolar features
This contains the code used to analyse results for the study titled:
"Symptom and Age Dependent Casual Effects of Body Size  on Bipolar Disorder: A Mendelian Randomisation Study"

Authors: Alex Monson, Grace Power, Claire Haworth, Robyn Wootton

**Preprint:** ![Blue](https://img.shields.io/badge/Important-0070C0-blue) Monson A, Power G, Haworth CM, Wootton RE. Symptom and Age Dependent Casual Effects of Body Size on Bipolar: A Mendelian Randomisation Study. medRxiv. 2026 Mar 27:2026-03.

## Contents
- LDSC_from_Genomic_SEM_package.r
- Code for Mendelian Randomisation Analys.r
- Code for LDSC Genetic Correlation Analyses.py
  Note that the LDSC python script was used for the older LDSC analyses and is not reported in the manuscript
  
## Background
Mendelian Randomisation is a method used to estimate causal relationships between an exposure and outcome using genetic variants (single nucleotide polymorphisms (SNPs)) as instrument proxies for an exposure. Using genetic instruments attempts to mitigate from confounding by third variables but a causal effect between the exposure and outcome can only be inferred in various core conditions are met
We use Summary level, two sample Mendelian randomisation obtaining SNP instruments of robustly asscoiated variants with our exposures from publicly available Genome-wide association studies (GWASs). We assess potential bidirectional causal effects between body size and bipolar features and assess whether these associations differ across ages and subtypes/symptom components of bipolar.

