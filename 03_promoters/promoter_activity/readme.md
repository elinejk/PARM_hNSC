### Processing
**EK250224_PROM_pipeline.sh** -- pipeline to reformat the raw PARM output, and annotate it with SuRE promoter activity and CAGE promoter activity. Runs *EK250130_PROM_01_parm_reformatting.R* and *EK250130_PROM_02_annotation_single.R*

### Correlations
**EK250407_PROM_SuRE_CAGE_correlation_plots.R**: predicted promoter activity versus SuRE measured promoter activity and CAGE measured promoter activity. Also generates plots showing the correlations. Takes the output from *EK250224_PROM_pipeline.sh*.

### Coordinate comparison 
Promoter activity comparison between m250p50 and m300p100 promoter coordinates

### Model comparisons
TSS model versus TSS EnhA model
- *EK250224_PROM_comparison_pipeline.sh*: runs *EK250130_PROM_annotation.R* and *EK250130_PROM_plots.R*
