# PARM trained on genome-wide hNSC SuRE data
Scripts related to "predicting non-coding disease variants in human neural stem cells with a deep learning model trained on MPRA data".

## Directory explanation
**fasta**: make the fasta files needed for PARM.

**run_parm**: scripts used to predict PARM activity, run PARM ISM, and create ISM heatmaps.

**promoters**: analyses done on the promoter level. Includes correlations between PARM, SuRE and CAGE.

**SuRE**: scripts that were used to assess PARM's accuracy to predict SuRE effects without running ISM (termed variant predictions in the manuscript; variant delta).

**GWAS**: post-prediction analyses for GWAS candidate SNPs.

**eQTLs**: post-prediction analyses for fine-mapped eQTLs, random eQTLs, and control eQTLs. Also contains the scripts used to create the various eQTL sets.

**ClinVar**: post-prediction analyses for non-coding ClinVar single nucleotide variants.
