# Modeling directed evolution data with ESM-2 to phenotype novel genomic variants of interest
This repository contains all scripts used in the paper "Combining Directed Evolution with Machine Learning Enables Accurate Genotype-to-Phenotype Predictions".

## Data
Source data can be found on Zenodo (DOI:10.5281/zenodo.24174238). To reproduce our modeling/figures, download our data directories from Zenodo and place the contents of each directory in the following locations:
* Pik1_DEFT_Source_Data.zip in Data/Source/ (only include contents of the unzipped directory)
* YSD_Analysis_Source_Data.zip in YSD_Analysis/Source/ (only include contents of the unzipped directory)

The original source NUDT15 MAVE data collected by [Suiter *et al.*, 2020](https://www.pnas.org/doi/suppl/10.1073/pnas.1915680117) can be found under the [Supporting Information](https://www.pnas.org/doi/suppl/10.1073/pnas.1915680117#supplementary-materials) section of their paper as "Dataset_S01 (XLSX)". A copy of this file is included in the Pik1_DEFT_Source_Data.zip folder to ensure the replicability of our scripts/modeling.

## Analysis
All analyses were completed in R or Python. RStudio was used to run the R scripts and Google Collab (T4 GPU) was used to run the Python scripts.

## Outputs
Model embeddings, weights, and figures can be found at Zenodo (DOI:10.5281/zenodo.24174238). To collect these script outputs, download our data from Zenodo and place in the following directories:
* Pik1_DEFT_Outputs.zip in Output/ (only include contents of the unzipped directory)
* YSD_Analysis_Outputs.zip in YSD_Analysis/Output/ (only include contents of the unzipped directory)

## Overview
1. [Pik-1 variant calling](https://github.com/alexanderjhoward/Pik1-DE-FT/tree/main/3kRGP): The 3,000 Rice Genomes Project dataset was searched for uncharacterized variants of the Pik-1 HMA domain to phenotype with our modeling.
2. [Model directed evolution data](https://github.com/alexanderjhoward/Pik1-DE-FT/tree/main/Pik1_DE-FT.ipynb): The protein language model ESM-2 was used to model Pik-1 binding against Avr-PikC and Avr-PikF (as measured through prior directed evolution of the Pik-1 receptor). This modeling approach was also tested on the human enzyme NUDT15. Model approaches are compared and visualized with this script.
3. [YSD Pik-1 phenotyping](https://github.com/alexanderjhoward/Pik1-DE-FT/tree/main/YSD_Analysis): Pik-1 HMA domains of interest were tested for binding against Avr-Pik in YSD and imaged/sorted to quantify relative binding against each effector variant. Phenotyping results are visualized with this script.
