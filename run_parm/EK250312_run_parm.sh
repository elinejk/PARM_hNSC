# number of sequences to predict with the TSS model is number of SNPs x 2 alleles x two strands x 5 models

# set here your arguments
fastaf='/DATA/usr/e.koornstra/projects/PARM/01_GET_FASTA/03_FASTA_FILES/06_GWAS/GWAS_CAVIARBF_TableS10_EduYears_29102025.fasta'
output_tss='/DATA/usr/e.koornstra/projects/PARM/02_PARM_RESULTS/02_SNPs/04_GWAS/EK251028_GWAS_CAVIARBF_TableS10_EduYears_hNPC_TSS.txt'
tss='/DATA/usr/e.koornstra/projects/PARM/00_MODELS/model_hNPC_SuRE4n_TSS/'


# TSS model
parm predict --input $fastaf --output $output_tss --model $tss







## ENHA MODEL ARGUMENTS
#output_enh='/DATA/usr/e.koornstra/projects/PARM/02_PARM_RESULTS/01_PROMOTERS/01_ALL_PROMOTERS/hNPC_TSS_Enh/EK250409_all_tss_m250_p50_sequences_TSS_EnhA.txt'

#enh='/DATA/usr/v.franceschini/Workspaces/2025_02_10_ELINE_SURE4n_hNPC_measurements/hNPC_model/hNPC_SuRE4n_fold*'
#enh='/DATA/usr/e.koornstra/projects/PARM/00_MODELS/hNPC_TSS_Enh/hNPC_SuRE4n_fold*'

# the public parm predict does not work for the enhancer promoter models so you will need to run a modified script from vini
#/DATA/usr/v.franceschini/micromamba/envs/deaper_torch/bin/python /DATA/usr/v.franceschini/Workspaces/2025_02_10_ELINE_SURE4n_hNPC_measurements/get_predictions.py --input $fastaf --output $output_enh --model $enh

