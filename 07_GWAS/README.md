# Analysis of GWAS predictions
For all GWAS analyses make sure you use REF and ALT for the predictions rather than *effect allele* and *non-effect allele*. The EA and NEA information is added when annotating the variant predictions with the GWAS candidate SNP files. 

`EK250704_ISM_GWAS_match.R` -- extracts the ISM delta for all GWAS candidate SNPs (in promoters) from the mutagenesis files.

`EK250714_GWAS_summary.R` -- determines how many candidate SNPs pass a set prediction delta threshold.
