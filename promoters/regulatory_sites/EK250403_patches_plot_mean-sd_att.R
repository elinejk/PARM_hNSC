library(data.table)
library(tidyverse)


# paths
infile <- "/home/ekoornstra/parm/in_silico_mutagenesis/hNPC_TSS_ISM/EK250403_filtered_hits_all_promoters_hNPC_TSS_ANNOTATED.bed.gz"

outfile <- "/home/ekoornstra/parm/in_silico_mutagenesis/hNPC_TSS_ISM/EK250403_filtered_hits_all_promoters_hNPC_TSS_"

TFs <- 10


# read the file
df <- fread(infile)


# calculate the means and sd for each TF
df$normAtt <- df$att / df$length_motif
df$tf_func <- paste0(df$`tf.id`, "_", df$`function`)

a <- df %>%
        group_by(tf_func) %>%
        summarise(meanabsATT = mean(abs(normAtt)),
                  sdabsATT = sd(abs(normAtt)),
                  meanATT = mean(normAtt),
                  sdATT = sd(normAtt))
                  

# create a separate datatable containing only the top and bottom
# set the value in the paths section
a <- a %>%
        arrange(desc(meanabsATT))

topr <- a %>%
        filter(row_number() <= TFs)
        

# now create the plot
p <- ggplot(topr, aes(x=fct_reorder(tf_func, desc(meanabsATT)), y = meanabsATT)) +
        geom_point(color = '#E69F00') +
        geom_errorbar(aes(ymin = meanabsATT - sdabsATT, ymax = meanabsATT + sdabsATT), width = .2,
                        position=position_dodge(0.05), color = '#E69F00') +
        theme_bw() +
        labs(y = "mean absolute att (normalized to motif length)", x = "transcription factor") +
        theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
              axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))


# save the plot
ggsave(paste0(outfile, "norm_abs-mean-att.pdf"), p, width = 5, height = 4)


# now split on increasing and decreasing effect
# 
a <- a %>%
        arrange(desc(meanATT))

topr <- a %>%
        filter(row_number() <= TFs) %>%
        mutate(groupf = "Decreasing effect")
                
bottomr <- a %>%
        filter(row_number() > max(row_number()) - TFs) %>%
        mutate(groupf = "Increasing effect")
        
set <- rbind(topr, bottomr)

p <- ggplot(set, aes(x=fct_reorder(tf_func, desc(meanATT)), y = meanATT, color = groupf)) +
        geom_point() +
        geom_errorbar(aes(ymin = meanATT - sdATT, ymax = meanATT + sdATT), width = .2,
                        position=position_dodge(0.05)) +
        geom_hline(yintercept=0, linetype="dashed", color = "black") +
        facet_wrap(~ groupf, ncol=2, scales = "free_x") +
        theme_bw() +
        scale_color_manual(values=c('steelblue1', "firebrick1")) +
        labs(y = "mean att (normalized to motif length)", x = "transcription factor") +
        theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
              axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))


ggsave(paste0(outfile, "norm_mean-att.pdf"), p, width = 8, height = 4)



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


