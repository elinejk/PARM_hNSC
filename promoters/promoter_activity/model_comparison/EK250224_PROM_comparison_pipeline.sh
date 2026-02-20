## THIS IS A BASH SCRIPT THAT FOR DIFFERENT PROMOTER MODELS: ANNOTATES THEM AND GENERATES PLOTS TO COMPARE THEM
## IT ASSUMES YOU HAVE ALREADY REFORMATTED YOUR PARM OUTPUT FILE USING EK250130_PROM_01_PARM_REFORMATTING


## PATHS AND ARGUMENTS
# this is where you list your arguments
Enh="/DATA/usr/e.koornstra/projects/PARM/03_PROCESSED_RESULTS/01_PROMOTERS/hNPC_TSS_Enh/EK250409_all_tss_m250_p50_sequences_TSS_EnhA_processed.txt"
TSS="/DATA/usr/e.koornstra/projects/PARM/03_PROCESSED_RESULTS/01_PROMOTERS/hNPC_TSS/EK250409_all_tss_m250_p50_sequences_TSS_processed.txt"

annotated="/DATA/usr/e.koornstra/projects/PARM/04_ANNOTATIONS/01_PROMOTERS/EK250409_all_tss_m250_p50_sequences_processed_annotated.txt"

plotpath="/DATA/usr/e.koornstra/projects/PARM/04_ANNOTATIONS/01_PROMOTERS/"
dag="EK250409"



## SCRIPTS
Rscript SUBSCRIPTS/EK250130_PROM_02_annotation.R $Enh $TSS $annotated

#Rscript SUBSCRIPTS/EK250130_PROM_03_plots.R $annotated $plotpath $dag


