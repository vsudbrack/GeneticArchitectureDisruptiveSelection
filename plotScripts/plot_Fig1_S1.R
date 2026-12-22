library(dplyr)
library(ggplot2)
library(stringr)
library(patchwork)
library(DescTools)

# Goes through all mutInfo files in the same folder
folder = "~/Downloads/"
names = list.files(path=folder, 
                   pattern="ConcentrationViaRecombination_Dominance_batch3eq_0_withoutRedundancy_infoFig1_.*", 
                   full.names=TRUE, recursive=FALSE)

# Summary statistics is saved here
results = data.frame()

for (filename in names){
  mutpoints = read.table(filename, 
                         col.names=c("GEN", "POS", "RECOMB", "QTL.PLUS", "CHR.VALUE"),
                         row.names = NULL)
  
  filename = substr(filename, 1, nchar(filename) - 4)
  
  row =  mutpoints
  
  pts = str_split(filename, "_")
  row$FST  = as.numeric(gsub("[A-Z, a-z, =]", '', pts[[1]][str_detect(pts[[1]], 'FST=' )]))
  row$EST  = as.numeric(gsub("[A-Z, a-z, =]", '', pts[[1]][str_detect(pts[[1]], 'EST=' )]))
  row$VARG = as.numeric(gsub("[A-Z, a-z, =]", '', pts[[1]][str_detect(pts[[1]], 'varg=')]))
  row$DIST = pts[[1]][2]
  
  results = rbind(results, row)
}


results = read.csv("~/Downloads/results_RecombinationSupression_infoFig1.csv")
results = read.csv("~/Downloads/results_RecombinationSupression_infoFig1_batch2.csv")
results = read.csv("~/Downloads/results_FINAL_infoFigures/results_FINAL_infoFig1.csv")

####
####  Figure 1
####

## Plot A
results %>% 
  #filter(POS>0) %>% 
  filter( GEN >= 500002  & GEN <= 510002 & VARG == 1 | 
          GEN >= 1000000 & GEN <= 1010002 & VARG == 3 |
          GEN >= 1180000 & GEN <= 1198000 & VARG == 8) %>% 
  group_by(EST, FST, VARG) %>% 
  summarise(MEAN.R = mean(RECOMB), N = n()) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), fill = 0.5*MEAN.R)) +
  geom_tile() + 
  facet_grid(cols = vars(VARG)) +
  scale_fill_viridis_c(limits = c(0, 0.3)) +
  theme_classic() + coord_equal(expand = F) + 
  labs(x = "EST", y = "FST", fill = "r") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  )
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig1_A_recom_ESTxFST_varg=1_3_8.svg", 
       width = 7, height = 3)


## Plot B
results %>% 
  filter(
      (EST == 0.0 & FST == 0.01 & VARG == 1) |
      (EST == 1.0 & FST == 0.01 & VARG == 1) |
      (EST == 0.4 & FST == 0.005 & VARG == 1)
  ) %>% 
  filter(POS>0) %>% 
  group_by(floor(GEN/10000), EST, FST, VARG) %>% 
  summarise(MEAN.R = mean(RECOMB),
            MEAN.T = mean(GEN)) %>% 
  ggplot(aes(x = MEAN.T, y = MEAN.R, col = interaction(FST, EST, VARG, sep = " & "))) +
  geom_line(lwd = 1.2) + 
  labs(x = "Generations", y = "Mean recombination rate", col = "FST, EST, VarG") +
  theme_classic() #+ theme(legend.position = "none")
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig1_B_recom_TIME_slides.svg", 
       width = 3, height = 3)


## Plot B ---- NEUTRAL
results %>%
  filter(
      (EST == 0.0 & FST == 0.01 & VARG == 8) 
      #(EST == 1.0 & FST == 0.01 & VARG == 1) |
      #(EST == 0.4 & FST == 0.005 & VARG == 1)
  ) %>% 
  #filter(POS>0) %>% 
  group_by(floor(GEN/10000), EST, FST, VARG) %>% 
  summarise(MEAN.R = mean(MEAN.R),
            MEAN.T = mean(GEN)) %>% 
  ggplot(aes(x = MEAN.T, y = MEAN.R/2, col = interaction(FST, EST, VARG, sep = " & "))) +
  geom_line(lwd = 1.2) + 
  labs(x = "Generations", y = "Mean recombination rate", col = "FST, EST, VarG") +
  lims(y = c(0, 0.5), x = c(0, 1200000)) +
  scale_color_manual(values = c("#b87df3", "#82a632", "lightgray","darkgrey")) +
  theme_classic() #+ theme(legend.position = "none")
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig1_B_recom_TIME_stb.svg", 
       width = 3, height = 3)


## Plot C
results %>% 
  filter(
      (EST == 0.0 & FST == 0.01 & VARG == 1) |
      (EST == 1.0 & FST == 0.01 & VARG == 1) |
      (EST == 0.0 & FST == 0.01 & VARG == 8) |
      (EST == 1.0 & FST == 0.01 & VARG == 8) 
  ) %>% 
  filter(GEN >= 0.8 * max(GEN)) %>% 
  ggplot(aes(x = CHR.VALUE, y = ..density.., fill = factor(EST))) +
  geom_histogram(col = "white", position = "identity", breaks = seq(-2, 2, 0.2), alpha = 0.75) +
  facet_grid(rows = vars(VARG, FST)) +
  theme_classic() + labs(x = "Contribution per chromosome", y = "Density", fill = "EST")
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig1_C_chr_DIST.svg", 
       width = 3, height = 2.0)

## Plot D
results %>% 
  filter(
    (EST == 0.0 & FST == 0.01 & VARG == 1) |
    (EST == 1.0 & FST == 0.01 & VARG == 1) 
  ) %>% 
  group_by(floor(GEN/8000), EST, FST, POS, VARG) %>% 
  summarise(MEAN.FREQ = mean(QTL.PLUS), 
            MEAN.GEN = mean(GEN)) %>% 
  ggplot(aes(x = MEAN.GEN/1000, y = MEAN.FREQ, group = interaction(POS, EST, FST), col = interaction(FST, EST, sep = " & "))) +
  geom_hline(yintercept = 0.5, col = "lightgray", lty = "dashed") +
  geom_line(alpha = 0.5, lwd = 0.4) + scale_y_continuous(limits = c(0.4, 0.6)) +
  labs(x = "Generations", y = "Frequency",  col = "FST, EST") + 
  scale_color_manual(values = c("#FF6666","#669900")) +
  theme_classic() + theme(legend.position = "none")
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig1_D_freq_TIME.svg", 
       width = 3, height = 1.5)


## Figure S1
results %>% 
  filter(VARG == 1, EST == 0, FST == 0.005) %>% 
  ggplot(aes(x = GEN / 1000, y = factor(POS), fill = (RECOMB))) +
  rasterize(
    geom_tile(),
    dpi = 400
  ) +
  facet_grid(rows = vars(VARG, FST), col = vars(EST)) + 
  scale_fill_viridis_c(
    limits = c(0, 1)
  ) + 
  labs(x = "Generations (thousands)", y = "Position", fill="r") +
  theme_classic() + coord_cartesian(expand = F) + theme(legend.position = "none")

ggsave("~/GeneticArchUnderDisruptiveSelection/figs/figS1_RECOMBINATION_MAP_TIME_EST=0.svg", 
       width = 3, height = 3)


####
####  Figure S1
####

results %>% 
  filter(POS>0, GEN %in% c(100002, 150002, 200002, 250002, 500002)) %>% 
  #filter(POS>0, GEN %in% c(100002, 200002, 500002, 1000000, 1198000)) %>% 
  group_by(GEN, EST, FST, VARG) %>% 
  summarise(MEAN.R = mean(RECOMB)) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), fill = MEAN.R/2)) +
  geom_tile() + 
  facet_grid(rows = vars(VARG), cols = vars(GEN)) + 
  scale_fill_viridis_c(limits = c(0, 0.5)) +
  theme_bw() + coord_equal(expand = F) +
  labs(x = "EST", y = "FST", fill = "r") +   theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  )
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/figS1_recom_ESTxFST_TIME_varG=2and3.svg", 
       width = 7, height = 4)



results = read.csv("~/Downloads/results_RecombinationSupression_infoFig1_batch3_varg=2and3_replicates.csv")
results = read.csv("~/Downloads/results_RecombinationSupression_infoFig1_batch3_varg=1and2and3and8_replicates.csv")

results$MAP.LENGTH = -0.5*log(1.0-results$MEAN.R) 

results %>% 
  filter(GEN %in% c(100002, 200002, 500002, 1000000, 1198000)) %>% 
  #filter(GEN %in% c(100002, 150002, 200002, 250002, 500002)) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), fill = MEAN.R/2 )) +
  geom_tile() + 
  facet_grid(rows = vars(VARG), cols = vars(GEN)) + 
  scale_fill_viridis_c(limits = c(0.0, 0.5)) +
  theme_bw() + coord_equal(expand = F) +
  labs(x = "EST", y = "FST", fill = "r") +   theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  )
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/figS1_recom_ESTxFST_TIME_varG=1_2_3and8.svg", 
       width = 9, height = 6)




results %>% 
  filter(
      (EST == 0.0 & FST == 0.01 & VARG == 1) |
      (EST == 1.0 & FST == 0.01 & VARG == 3) |
      (EST == 0.0 & FST == 0.01 & VARG == 3) |
      (EST == 0.5 & FST == 0.01 & VARG == 1) |
      (EST == 1.0 & FST == 0.01 & VARG == 1) |
      (EST == 0.5 & FST == 0.01 & VARG == 3) 
  ) %>% 
  group_by(floor(GEN/10000), EST, FST, VARG) %>% 
  summarise(MEAN.R = mean(MEAN.R),
            MEAN.T = mean(GEN)) %>% 
  ggplot(aes(x = MEAN.T, y = MEAN.R/2, col = interaction(FST, EST, VARG, sep = " & "))) +
  geom_line(lwd = 1.2) + lims(y = c(0, 0.5), x = c(0, 1200000)) +
  labs(x = "Generations", y = "Mean recombination rate", col = "FST, EST, VarG") +
  theme_classic() #+ theme(legend.position = "none")
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig1A_recom_EST_TIME_varG=1and3_longTimes.svg", 
       width = 3, height = 3)

results %>% filter(EST == 1.0 & FST == 0.01 & VARG == 3) %>% select(REP) %>% unique
