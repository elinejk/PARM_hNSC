# number of sequences to predict with the TSS model is number of SNPs x 2 alleles x two strands x 5 models

# set here your arguments
fastaf='/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/03_FASTA_FILES/06_GWAS/GWAS_CAVIARBF_TableS10_EduYears_29102025.fasta'
output_tss='/DATA/usr/e.koornstra/projects/PARM/02_PARM_RESULTS/02_SNPs/04_GWAS/EK251028_GWAS_CAVIARBF_TableS10_EduYears_hNPC_TSS.txt'
tss='/DATA/usr/e.koornstra/projects/PARM/00_MODELS/model_hNPC_SuRE4n_TSS/'

# run
parm predict --input $fastaf --output $output_tss --model $tss




