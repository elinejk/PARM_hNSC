# Analysis of eQTL predictions
`EK251002_finemapped_eqtl_selection.R` -- script used to generate three eQTL sets: fine-mapped eQTLs, control eQTLs, and random eQTLs.

`EK250424_ISM_eQTL_match.R` -- extracts the ISM delta for all eQTLs (in promoters) from the mutagenesis files. 

`EK251013_eQTLset_prediction_comparison.R` -- for each set it determines the number of eQTLs passing a set prediction delta threshold.

`EK250911_eQTL_conc_all_tissues.R` -- determines the concordance between eQTL effect directions (negated slope) and the PARM variant delta as well as the PARM ISM delta. It does this for the full set of eQTLs and after filtering on the prediction delta (> 0.1 for accurate predictions). The script creates a summary table and cleveland plots.
                                                                                                                                                                                                                                                                
