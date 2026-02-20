## THIS IS A BASH SCRIPT THAT FOR A SINGLE PROMOTER MODEL: 
## REFORMATS, ANNOTATES AND GENERATES A PLOT COMPARING TO GROSEQ, ABC, HPA


## PATHS AND ARGUMENTS
# this is where you list your arguments
parm="/DATA/usr/e.koornstra/projects/PARM/02_PARM_RESULTS/01_PROMOTERS/01_ALL_PROMOTERS/hNPC_TSS/EK250221_hNPC-TSS_all_tss_m300_p100.txt"
processed="/DATA/usr/e.koornstra/projects/PARM/03_PROCESSED_RESULTS/01_PROMOTERS/hNPC_TSS/EK250217_hNPC-TSS_all_tss_m300_p100_processed.txt"

model="TSS" # TSS_old = old model, TSS = new TSS model, Enh = new TSS and ENH model

annotated="/DATA/usr/e.koornstra/projects/PARM/04_ANNOTATIONS/01_PROMOTERS/EK250221_hNPC_tss_m300_p100_processed_annotated.txt"

plotpath="/DATA/usr/e.koornstra/projects/PARM/04_ANNOTATIONS/01_PROMOTERS/"
dag="EK250224"



## SCRIPTS
Rscript SUBSCRIPTS/EK250130_PROM_01_parm_reformatting.R $parm $processed $model

Rscript SUBSCRIPTS/EK250130_PROM_02_annotation_single.R $processed $annotated

Rscript SUBSCRIPTS/EK250130_PROM_03_plots_single.R $annotated $plotpath $dag $model