**EK250715_ISM_CLINVAR_match.R** -- this script adds the PARM promoter ISM deltas to the ClinVar variants.

**EK251021_CLINVAR_score_distribution_per_clinsig.R** -- splits the ClinVar variants into four bins based on their absolute ISM or variant delta, and then makes a stacked bargraph showing the distribution of the delta bins within each clinical significance annotations (pathogenic, benign, VUS, other).

**EK251030_CLINVAR_clinsig_per_score_bin.R** -- splits the ClinVar variants into four bins based on their absolute ISM or variant delta, and then makes a stacked bargraph showing the distribution of the clinical significance annotation within the delta bins.

**EK2508028_CLINVAR_OR_clean.R** -- calculates the OR for pathogenic versus benign variants within each absolute ISM bin to determine if pathogenic variants are enriched among higher delta scores. Creates a bargraph showing the OR for each bin.

**EK250916_CLINVAR_pLI_LOEUF_clean.R** -- annotates ClinVar variants with gnomAD pLI and LOEUF scores and determines how many benign variants with an absolute variant delta > 0.5 have a pLI score < 0.1.

**EK260212_CLINVAR_auROC_auPRC_custom_vs_package.R** -- calculates the auROC and auPRC using the variant prediction delta for pathogenic and benign variants. It is calculated for the full set of variants and after filtering on an absolute variant delta > 0.1.
