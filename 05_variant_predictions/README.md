# Predicting variants effects (no ISM)
## Multiple fragment variations
Here, the three fragment variations are with the alleles (1) at 50 bp increments, (2) at 150 bp increments, or (3) centered in the fragment. 
This script was only used for the SuRE SNPs analyses.

`EK250224_SNP_multi_fragment_pipeline.sh` -- processes and annotates the multi-fragment predictions. Runs the script below twice, once for the TSS model and once for the TSS EnhA model.
- `EK260226_SNP_01_parm_reformatting.R` -- takes the PARM predictions and determines for each fragment variation the allelic effects. Also adds the original SuRE data to the file.

## Centered fragment predictions
Used when the variant was placed in the center of the fragments. 
This script was used for GWAS, eQTLs and ClinVar predictions.

`EK250327_SNP_centered_pipeline.sh` -- processes and annotates one model (TSS, or TSS Enh) at a time.
- `EK250327_SNP_01_reformatting_centered.R` -- make a more readable version of the PARM prediction results.
- `EK250327_SNP_01_reformatting_centered_multifile.R` -- same as the script above, but can handle multiple files for the same dataset, for instance ClinVar variants split in 10 different prediction runs.
- `EK250327_SNP_02_annotation.R` -- takes the output from the scripts above and annotates it with the original files, e.g. GWAS candidate SNPs are annotated with GWAS p-values. Needs some manual changes depending on which dataset you are running.
