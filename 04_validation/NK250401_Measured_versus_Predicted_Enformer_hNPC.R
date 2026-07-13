library(data.table)
library(ggplot2)
library(tidyverse)
library(ggpubr)
library(knitr)

### SETTINGS ###
input.file = "V:/ddata/CELB/poot/Eline Koornstra/SuRE_AI_project/01_PARM/08_ISM_VALIDATION/04_MEASURED_EFFECTS/NK20250401_ValLibsSeq_Predicted_Averaged_hNPC_only.txt"

cell.lines = "hNPC"

theme_set(
  theme_classic(base_size = 16) +
    theme(text = element_text(color = "black"))  # Set text color to black
)

### LOAD AND REFORMAT ###
data = fread(input.file)

# reformat and take the average of the three barcodes
df = data %>%
  select(-contains("pNK7"),-contains("old"), -mut_po, -contains("co"), -contains("polyA"), -norm, -sequence, -bc, -oligo_identifyer, -chr, -start, -end,-strand, -supplemented_sequence) %>%
  rename_with(~ gsub("_MEAN", "", .)) %>%
  filter(seq_type != "RND") %>%
  group_by(fragment.id, prom, ref, alt, seq_type) %>%
  summarise(across(contains(cell.lines), mean, na.rm = TRUE), .groups = "drop")

df_long <- df %>%
  pivot_longer(cols = contains(cell.lines), names_to = "cell_type", values_to = "value") %>% # Pivot so I only have 1 column with values (measured and predicted together)
  mutate(cell = sub("pred_", "", cell_type), # Define the celltype (regardless of measured/predicted)
         type = ifelse(grepl("pred_", cell_type), "prediction_PARM", "measurement") # add a separate column for measured or predicted type
  ) %>%
  select(-cell_type) %>%
  pivot_wider(names_from = type, values_from = value) %>% #retrieve the wide dataformat, 
  mutate(cell_prom = interaction(cell, prom, sep = ".")) %>%
  mutate(relative.mutation.position = map_chr(str_split(fragment.id, "_"), last))


### GENERATE DELTA SCORES (MUTATION EFFECTS) ###
wildtype.promoter.activity = df_long %>%
  filter(seq_type == "WT") %>%
  group_by(prom, cell) %>%
  summarise(WT_measured = mean(measurement),
            WT_predicted_PARM = mean(prediction_PARM), .groups = "drop")

dt_delta = inner_join(df_long, wildtype.promoter.activity, by = join_by(prom, cell))
  
dt_delta_plot = dt_delta %>%
  mutate(delta_measured = WT_measured - measurement,
         delta_predicted_PARM = WT_predicted_PARM - prediction_PARM)


### PLOT PREDICTED VERSUS MEASURED, ALL PROMOTERS ###
ggplot(df_long, aes(x = measurement, y = prediction_PARM, color = cell)) +
  geom_point()+
  facet_wrap(facets = c("cell_prom"), scales = "free", ncol = 5) +
  stat_cor(label.y.npc="top", label.x.npc = "left",method = "pearson", aes(label = after_stat(r.label)), color = "black") +
  geom_smooth(aes(group=cell_prom), method = "lm", color = "black") +
  theme_classic() +
  labs(x = "Measured Activity", y = "PARM Predicted Activity", title = "Unfiltered: PARM")
