# PARM trained on genome-wide hNSC SuRE data
Github repository containing the scripts related to the manuscript "Koornstra, E., et al.: Predicting non-coding disease variants with a deep learning model trained on MPRA data from human neural stem cells."


## Brief description of repository folders
- **model_hNPC_SuRE4n_TSS**: the hNPC TSS model

- **01_fasta**: scripts to make the fasta files needed for PARM using vcf or bed files.

- **02_run_parm**: scripts used to predict PARM activity (promoter activity and variant effects), run PARM ISM, and create ISM heatmaps.

- **03_promoters**: scripts for the analyses done on the promoter level. Includes correlations between PARM, SuRE and CAGE.

- **04_validation**: scripts related to the ISM validation library. 

- **05_variant_predictions**: scripts used to process and annotate the variant predictions (fragment with REF allele versus fragment with ALT allele). These scripts are run after predicting the PARM activity with `02_run_parm/EK250312_run_parm.sh`, but before the variant-specific scripts in `06_SuRE`, `07_GWAS`, `08_eQTLs`, and `09_ClinVar`.

- **06_SuRE**: scripts that were used to assess PARM's accuracy to predict SuRE effects without running ISM.

- **07_GWAS**: post-prediction analyses for GWAS candidate SNPs.

- **08_eQTLs**: post-prediction analyses for fine-mapped eQTLs, random eQTLs, and control eQTLs. Also contains the scripts used to create the various eQTL sets.

- **09_ClinVar**: post-prediction analyses for non-coding ClinVar single nucleotide variants.


## PARM
For details on PARM and on how to install and run PARM, see: 
- [Barbadilla-Martínez, L., Klaassen, N., Franceschini-Santos, V.H. et al. Regulatory grammar in human promoters uncovered by MPRA-based deep learning. Nature (2026)](https://www.nature.com/articles/s41586-025-10093-z#data-availability)
- [https://github.com/vansteensellab/PARM](https://github.com/vansteensellab/PARM)
