## THIS IS A BASH SCRIPT THAT FOR DIFFERENT SNP MODELS: ANNOTATES THEM AND GENERATES PLOTS TO COMPARE THEM
## IT INCLUDES THE PROCESSING OF THE DATA


## PATHS AND ARGUMENTS
# this is where you list your arguments
parm="/DATA/usr/e.koornstra/projects/PARM/02_PARM_RESULTS/02_SNPs/03_SuRE_hNSC_raQTLs/"
parm_base="EK250312_freeze7_hnsc_raqtls"
annot_files="/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/00_ORIGINAL_FILES/hnsc_no_downsampling_snp-permutation_freeze7_wilc-raqtls_ANNOTATED_TFBS_120325.txt"
outpath="/DATA/usr/e.koornstra/projects/PARM/03_PROCESSED_RESULTS/02_SNPs/03_SuRE_hNSC_raQTLs/"
dag="EK250313_freeze7_hnsc_raqtls"

figpath="/DATA/usr/e.koornstra/projects/PARM/04_ANNOTATIONS/02_SNPs/03_SuRE_hNSC_raQTLs/"
figname="EK250313_hNPC-TSS-Enh_vs_hNPC-TSS_model-comparison_SuRE-raQTLs_tfbs-dhs-enh-prom.pdf"

model1="TSS"
model2="TSS_EnhA"



## SCRIPTS
# first run the processing script for each model
Rscript SUBSCRIPTS/EK250226_SNP_01_parm_reformatting.R $parm $parm_base $model1 $outpath $dag $annot_files

Rscript SUBSCRIPTS/EK250226_SNP_01_parm_reformatting.R $parm $parm_base $model2 $outpath $dag $annot_files

# manually delete the intermediate files!!


# then use these output files to generate plots
Rscript SUBSCRIPTS/EK250207_SNP_02_run_comparisons.R $outpath $dag $model1 $model2 $figpath $figname
