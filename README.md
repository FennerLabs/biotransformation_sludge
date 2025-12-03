# Biotransformation_AS: Microbial Biotransformation in Activated Sludge

This collection of scripts and data allows the user to reproduce data analyses and multivariate analysis presented in the following publication:

Kalt, M., Ceppi, E., Robinson, S.L., Fenner, K., (2025) Breaking It Down: Unveiling the Roles of Chemical Structure, Concentrations and Technology on Micropollutant Biotransformation in Wastewater Treatment Water Research XXXXDOI 

## Content
- Biotransformation_k_R/
Contains R scripts (tested on R version 4.4.3) and input data used to reproduce the derivation of biotransformation rate constants from measured concentration–time series. The folder also includes the subsequent data analysis, visualizations, and multivariate statistics. Files are numbered in the order in which they should be executed.
- Amplicon_analysis/
Contains scripts and data required to reproduce the analysis and visualization of the 16S rRNA amplicon sequencing results.
- k_MK_6WWTPs_3tech.xlsx
A machine-readable Excel file containing all derived rate constants along with the corresponding experimental metadata.


## Installation and requirements
- All scripts were written and tested in R 4.4.3 on Windows.
- The core dependency is the tidyverse ecosystem.
- Additional required R packages are loaded directly within each script.
- To run the workflows, clone this repository and execute the scripts in the order indicated by their numbering.

