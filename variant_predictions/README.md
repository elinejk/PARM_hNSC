The scripts below were used to process the PARM predictions for the variant predictions.

**EK250224_SNP_comparison_pipeline.sh** -- processes both the TSS predictions and the TSS EnhA predictions and compares their results. It runs:
- *EK250226_SNP_01_parm_reformatting.R* -- this script is run twice, once for each model. It was made to process the different fragment variations: the alleles were placed (1) at 50 bp increments, (2) at 150 bp increments, or (3) centered in the fragment.
- *EK250207_SNP_02_run_comparisons.R* -- 
