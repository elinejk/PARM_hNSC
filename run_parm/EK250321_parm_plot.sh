## PATHS AND ARGUMENTS
# this should plot all promoter variations for a gene
# for example, there are six promoter sequences for the RERE gene, so it will plot all six

ism="/DATA/usr/e.koornstra/projects/PARM/02_PARM_RESULTS/01_PROMOTERS/01_ALL_PROMOTERS/hNPC_TSS/02_ISM/LB20250306_ISM_results/"
outpath="/DATA/usr/e.koornstra/projects/PARM/02_PARM_RESULTS/01_PROMOTERS/01_ALL_PROMOTERS/hNPC_TSS/02_ISM/plots/"
gene="EIF2B1"


## SCRIPT
parm plot --input $ism$gene --output $outpath --plot_format pdf