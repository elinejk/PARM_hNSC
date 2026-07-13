# Promoter activity
## Processing
`EK250224_PROM_pipeline.sh` -- pipeline to reformat the raw PARM output, and annotate it with SuRE promoter activity and CAGE promoter activity. Runs `EK250130_PROM_01_parm_reformatting.R` and `EK250130_PROM_02_annotation_single.R`. 

## Correlations
`EK250407_PROM_SuRE_CAGE_correlation_plots.R` -- predicted promoter activity versus SuRE measured promoter activity and CAGE measured promoter activity. Also generates plots showing the correlations for both the hNPC TSS model and the hNPC TSS Enh model. Takes the output from `EK250224_PROM_pipeline.sh`.

## Coordinate comparison 
`EK250414_PROM_coordinate_comparison.R` -- Promoter activity comparison between m250p50 and m300p100 promoter coordinates.


