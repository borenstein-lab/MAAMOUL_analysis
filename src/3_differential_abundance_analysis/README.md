This code folder includes the following scripts:

(1) `compute_da_pvals.R` - loads the data of each dataset, runs pre-processing steps such as removal of rare features and others, and finally performs a differential abundance (DA) analysis to assign p-values per feature (both metabolite features and enzyme features). There are several DA tests supported, using either maaslin2 (Mallick et al., 2021) package or Rfit (Kloke & McKean, 2012) package. Additionally, EC numbers (as outputted by humann3) that were deprecated are converted to their updated numbers using the file in: https://ftp.expasy.org/databases/enzyme/enzyme.dat.

(2) `utils.R` - includes DA-related functions used by the previous script.
