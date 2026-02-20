# set paths
fasta='/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/03_FASTA_FILES/05_VALIDATION_LIBRARY/EK250812_PARM_validation_library_coordinates.fasta'
output='/DATA/usr/e.koornstra/projects/PARM/02_PARM_RESULTS/03_VALIDATION_LIBRARY/03_ISM_by_ISM/' # dont give it a file name! 
model='/DATA/usr/e.koornstra/projects/PARM/00_MODELS/model_hNPC_SuRE4n_TSS/' # model needs to be named [cell_type]_fold*.parm

# to run in silico mutagenesis run
parm mutagenesis --input $fasta --output $output --model $model
