library(dplyr)
library(data.table)

df <- fread("/DATA/usr/e.koornstra/projects/PARM/07_GWAS/IQ_ISM_SNP-predict_motifbreakR_ANNOTATED_14072025.txt")


df_fixed <- df %>%
  # Rename REF_score and ALT_score to NEA_score and EA_score
  rename(parm_nea_score = parm_REF_score,
         parm_ea_score  = parm_ALT_score,
         delta_nea_vs_ea = delta) %>%
  # Create new REF_score and ALT_score based on allele matching
  mutate(
    parm_REF_score = case_when(
      ref == non_effect_allele ~ parm_nea_score,
      ref == effect_allele     ~ parm_ea_score,
      TRUE ~ NA_real_),
    parm_ALT_score = case_when(
      alt == non_effect_allele ~ parm_nea_score,
      alt == effect_allele     ~ parm_ea_score,
      TRUE ~ NA_real_),
    # Create new delta column: REF_score - ALT_score
    delta = parm_REF_score - parm_ALT_score
  )

fwrite(df_fixed, "/DATA/usr/e.koornstra/projects/PARM/07_GWAS/IQ_ISM_SNP-predict_motifbreakR_ANNOTATED_14072025.txt",
       quote=F, row.names=F, sep='\t')
