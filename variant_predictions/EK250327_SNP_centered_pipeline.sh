## BASH SCRIPT FOR THE CENTERED FRAGMENT MODEL ONLY ##

## PATHS AND ARGUMENTS
# PARM output
parm="/DATA/usr/e.koornstra/projects/PARM/02_PARM_RESULTS/02_SNPs/04_GWAS/"
parm_base="EK251028_GWAS_candidate_SCZ"
model="TSS"

# path to save the processed results
outpath="/DATA/usr/e.koornstra/projects/PARM/03_PROCESSED_RESULTS/02_SNPs/04_GWAS/"

# original file that you want to add to the prediction file, e.g. the GWAS p-values
orig="/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/00_ORIGINAL_FILES/GWAS_candidate_SNPs/SCZ_snps.txt"

# where you want to save the annotated data
annotpath="/DATA/usr/e.koornstra/projects/PARM/04_ANNOTATIONS/02_SNPs/04_GWAS/"
annotname="EK251028_GWAS_candidate_SCZ_hNPC_TSS_ANNOTATED"



## RUN THE PROCESSING SCRIPT: REFORMAT AND ADD THE ORIGINAL FILE
# only runs for one file at a time
Rscript SUBSCRIPTS/EK250327_SNP_01_parm_reformatting_centered.R $parm $parm_base $model $outpath

# runs multiple files change number in script
#Rscript SUBSCRIPTS/EK250327_SNP_01_parm_reformatting_centered_multifile.R $parm $parm_base $model $outpath

## RUN THE ANNOTATION SCRIPT
Rscript SUBSCRIPTS/EK250327_SNP_03_annotation.R $outpath $parm_base $model $annotpath $annotname $orig





