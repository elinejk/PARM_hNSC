# Load required libraries
library(data.table)
library(tidyverse) # includes dplyr, tibble, readr, ggplot2


## SETTINGS ##
# Load data
data <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/05_validation_library/NK20241211_ValidationLibrary_MutationScores_6_Cell_Lines_PC_1.txt")  # Specify path to your input data file

data <- data[data$cell == "hNPC", ] # subset for hNPC


tss_info <- fread("V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/PARM/05_validation_library/EK250812_PARM_validation_library_coordinates.bed") 
tss_info <- select(tss_info, c("prom", "TSS"))

data <- data %>%
  left_join(tss_info, by = "prom")


## CALCULATE THE AUTOCORRELATIONS ##
# first calculate the average expression at each position
data_filtered <- data[ref != "N" & alt != "N"]

mean_dt <- data_filtered[, .(activity = mean(mean_activity, na.rm = TRUE)), 
                       by = .(cell, prom, mut_po)]

setorder(mean_dt, cell, prom, mut_po)

# Calculate the auto correlations
mean_dt[, `:=`(activity_next = shift(activity, type = "lead"),
               position_next = shift(mut_po, type = "lead")),
        by = .(cell, prom)]

mean_dt[, `:=`(
  is_first = mut_po == min(mut_po),
  is_last = mut_po == max(mut_po)
), by = .(cell, prom)]


mean_dt<- mean_dt[!(is_first | is_last)]


corr_dt <- mean_dt[!is.na(activity_next)]


correlations <- corr_dt[, .(cor = cor(activity, activity_next, method = "pearson")),
                        by = .(cell, prom)]



## GET SUBSET ##
correlations$cor_rounded <- round(correlations$cor, 1)
high_corr_promoters <- correlations[cor_rounded >= 0.5]
