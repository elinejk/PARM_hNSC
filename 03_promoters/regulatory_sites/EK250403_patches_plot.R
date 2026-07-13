library(data.table)
library(tidyverse)


# paths
infile <- "/home/ekoornstra/parm/in_silico_mutagenesis/hNPC_TSS_ISM/EK250403_filtered_hits_all_promoters_hNPC_TSS_ANNOTATED.bed.gz"

outfile <- "/home/ekoornstra/parm/in_silico_mutagenesis/hNPC_TSS_ISM/EK250403_filtered_hits_all_promoters_hNPC_TSS_"

# read the file
df <- fread(infile)


# calculate the means and sd for each TF
df$normAtt <- df$att / df$length_motif
df$tf_func <- paste0(df$`tf.id`, "_", df$`function`)


### HOW OFTEN IS A TF A REPRESSOR OR AN ACTIVATOR
tf <- table(df$`tf.id`, df$`function`) %>% 
      as.data.table() %>%
      pivot_wider(names_from = V2 ,values_from=N)
        

p <- ggplot(tf, aes(x=activator, y = repressor)) +
        geom_point(color = '#E69F00') +
        theme_bw() +
        ylim(c(0, 9000)) + xlim(c(0, 9000)) +
        labs(y = "Functions as a repressor (Count)", x = "Functions as an activator (Count)") +
        theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())


ggsave(paste0(outfile, "activator_vs_repressor.pdf"), p, width = 4, height = 4)


p <- ggplot(tf, aes(x=activator, y = repressor)) +
        geom_point(color = '#E69F00') +
        theme_bw() +
        ylim(c(0, 500)) + xlim(c(0, 500)) +
        labs(y = "Functions as a repressor (Count)", x = "Functions as an activator (Count)") +
        theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())


ggsave(paste0(outfile, "activator_vs_repressor_zoom.pdf"), p, width = 4, height = 4)


