# PARM trained on genome-wide hNSC SuRE data
Github repository containing the scripts related to the manuscript "Koornstra, E., et al.: Predicting non-coding disease variants with a deep learning model trained on MPRA data from human neural stem cells."

## Directory explanation
**model_hNPC_SuRE4n_TSS**: the hNPC TSS model

**01_fasta**: make the fasta files needed for PARM using vcf or bed files.

**02_run_parm**: scripts used to predict PARM activity (promoter activity and variant effects), run PARM ISM, and create ISM heatmaps.

**03_promoters**: analyses done on the promoter level. Includes correlations between PARM, SuRE and CAGE.

**04_validation**: scripts related to the ISM validation library. 

**05_variant_predictions**: scripts used to process and annotate the variant predictions (fragment with REF allele versus fragment with ALT allele). These scripts are run after predicting the PARM activity (run_parm >> EK250312_run_parm.sh) but before the variant-specific scripts (SuRE, GWAS, eQTLs, and ClinVar).

**06_SuRE**: scripts that were used to assess PARM's accuracy to predict SuRE effects without running ISM.

**07_GWAS**: post-prediction analyses for GWAS candidate SNPs.

**08_eQTLs**: post-prediction analyses for fine-mapped eQTLs, random eQTLs, and control eQTLs. Also contains the scripts used to create the various eQTL sets.

**09_ClinVar**: post-prediction analyses for non-coding ClinVar single nucleotide variants.
