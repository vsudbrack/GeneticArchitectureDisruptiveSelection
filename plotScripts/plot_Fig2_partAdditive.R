library(dplyr)
library(ggplot2)
library(stringr)
library(patchwork)
library(DescTools)
library(ggrastr)

# Goes through all mutInfo files in the same folder
folder = "~/Downloads/"
names = list.files(path=folder, 
                   pattern="ConcentrationViaRecombination_Figs12_Additive_eq_infoFig2o*", 
                   full.names=TRUE, recursive=FALSE)

# Summary statistics is saved here
results = data.frame()

for (filename in names){
  mutpoints = read.table(filename, 
                         col.names=c("GEN", "PHENO", "CHR"),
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

results = read.csv("~/Downloads/results_RecombinationSupression_infoFig2_batch2.csv")
results = read.csv("~/Downloads/results_FINAL_infoFigures/results_FINAL_infoFig2.csv")

results %>% 
  #filter(FST == 0.01, VARG == 1, EST == 0) %>% 
  #filter(VARG == 1, FST == 0.001, EST == 0.0, GEN > 8e5, GEN < 1.2e6) %>% 
  #sample_frac(0.1) %>% 
  ggplot(aes(x = GEN, y = PHENO)) +
  geom_vline(xintercept = 1e6, col = "gray", lty = "dashed") +
  geom_hline(yintercept = c(-2, 2), col = "gray", lty = "dashed") +
  geom_point(col = "black", alpha = 0.1, size = 0.1) + 
  facet_grid(rows = vars(VARG, FST, EST)) + ylim(c(-6, 6)) +
  theme_classic() 
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig2A_PHENO.svg", 
       width = 3, height = 2)



results %>% 
  filter(GEN >= 0.98 * max(GEN)) %>%
  filter(FST == 0.001, VARG == 1, EST == 0.0) %>% 
  ggplot(aes(x = PHENO)) +
  geom_vline(xintercept = c(-2, 2), col = "gray", lty = "dashed") +
  geom_histogram(bins = 101, fill = "black", colour = NA) +
  #facet_grid(rows = vars(VARG, FST), col = vars(EST)) + 
  xlim(c(-6, 6)) +
  theme_classic() + coord_flip()
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig2A_PHENO_HIST.svg", 
       width = 2, height = 3)

results %>% 
  filter(FST == 0.001, VARG == 1, EST == 0) %>% 
  sample_frac(0.1) %>% 
  ggplot(aes(x = GEN, y = CHR)) +
  geom_hline(yintercept = c(-2, 2), col = "gray", lty = "dashed") +
  geom_point(col = "black", alpha = 0.1, size = 0.1) + 
  facet_grid(rows = vars(VARG, FST, EST)) + ylim(c(-6, 6)) +
  theme_classic() 
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig2A_HAPLO.svg", 
       width = 3, height = 2)

results %>% 
  filter(GEN >= 0.98 * max(GEN)) %>%
  filter(FST == 0.001, VARG == 1, EST == 0) %>% 
  ggplot(aes(x = CHR)) +
  geom_vline(xintercept = c(-2, 2), col = "gray", lty = "dashed") +
  geom_histogram(bins = 101, fill = "black", colour = NA) +
  #facet_grid(rows = vars(VARG, FST), col = vars(EST)) +
  xlim(c(-6, 6)) +
  theme_classic() + coord_flip()
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig2A_HAPLO_HIST.svg", 
       width = 2, height = 3)


results %>% 
  filter(GEN == max(GEN)) %>% 
  group_by(EST, VARG, FST) %>% 
  summarise(SKEW = abs(Skew(PHENO))) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), fill = SKEW)) +
  geom_tile() + 
  facet_grid(rows = vars(VARG)) +
  theme_bw() 


######
######  WITH REDUNDANCY (Overshooting)
######


results = read.csv("~/Downloads/results_RecombinationSupression_infoFig2_additiveWithRedundancy.csv")

results %>% 
  filter(FST == 0.01, VARG == 1, EST == 0) %>% 
  sample_frac(0.5) %>% 
  ggplot(aes(x = GEN, y = PHENO)) +
  geom_hline(yintercept = c(-2, 2), col = "gray", lty = "dashed") +
  geom_point(col = "black", alpha = 0.1, size = 0.1) + 
  facet_grid(rows = vars(VARG, FST, EST)) + ylim(c(-6, 6)) +
  theme_classic() 
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig2A_PHENO_OVERSHOOT.svg", 
       width = 3, height = 2)



results %>% 
  filter(GEN >= 0.8 * max(GEN)) %>%
  filter(FST == 0.01, VARG == 1, EST == 0) %>% 
ggplot(aes(x = PHENO)) +
  geom_histogram(bins = 41, fill = "black", colour = NA) +
  #facet_grid(rows = vars(VARG, FST), col = vars(EST)) + 
  xlim(c(-6, 6)) +
  theme_classic() + coord_flip()
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig2A_PHENO_HIST_OVERSHOOT.svg", 
       width = 2, height = 3)

results %>% 
  filter(FST == 0.01, VARG == 1, EST == 0) %>% 
  sample_frac(0.5) %>% 
  ggplot(aes(x = GEN, y = CHR)) +
  geom_hline(yintercept = c(-2, 2), col = "gray", lty = "dashed") +
  geom_point(col = "black", alpha = 0.1, size = 0.1) + 
  facet_grid(rows = vars(VARG, FST, EST)) + ylim(c(-6, 6)) +
  theme_classic() 
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig2A_HAPLO_OVERSHOOT.svg", 
       width = 3, height = 2)

results %>% 
  filter(GEN >= 0.8 * max(GEN)) %>%
  filter(FST == 0.01, VARG == 1, EST == 0) %>%
  ggplot(aes(x = CHR)) +
  geom_histogram(bins = 101, fill = "black", colour = NA) +
  #facet_grid(rows = vars(VARG, FST), col = vars(EST)) +
  xlim(c(-6, 6)) +
  theme_classic() + coord_flip()
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig2A_HAPLO_HIST_OVERSHOOT.svg", 
       width = 2, height = 3)


results %>% 
  filter(GEN >= 0.8*max(GEN), VARG== 1.0) %>% 
  group_by(EST, VARG, FST) %>% 
  summarise(SKEW = abs(Skew(PHENO))) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), fill = SKEW)) +
  geom_tile() + 
  scale_fill_viridis_c(limits = c(0, 1.0), option = 'A') +
  theme_classic() + labs(x = "EST", y = "FST", fill = "k") +
  coord_equal(expand = F) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig2C_SKEW_OVERSHOOT.svg", 
       width = 4, height = 2)


results %>% 
  filter(GEN >= 500000, GEN < 800000, VARG== 2.0) %>% 
  group_by(EST, VARG, FST) %>% 
  summarise(VAR = abs(var(PHENO))) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), fill = VAR)) +
  geom_tile() + 
  scale_fill_viridis_c(limits = c(0, 4.75), option = 'D') +
  theme_classic() + labs(x = "EST", y = "FST", fill = "var") +
  coord_equal(expand = F) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig2C_VAR_varg=2.svg", 
       width = 4, height = 2)


#####
##### Fig 3 - Evolution of Dominance
#####

# Goes through all mutInfo files in the same folder
folder = "~/Downloads/"
names = list.files(path=folder, 
                   pattern="Examples_Dominance_eq_0_withRedundancy_infoFig1_.*", 
                   full.names=TRUE, recursive=FALSE)

# Summary statistics is saved here
results = data.frame()


for (filename in names){
  mutpoints = read.table(filename, 
                         col.names=c("GEN", "LOCUS", "RECOM", "A.FREQ", "CHR", "DOM"),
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



results = read.csv("~/Downloads/results_RecombinationSupression_infoFig3_dominance.csv")
results = read.csv("~/Downloads/results_RecombinationSupression_infoFig3_dominance_at800000gen.csv")
results = read.csv("~/Downloads/results_RecombinationSupression_infoFig3_dominance_batch3_varg=1and2and3and8.csv")
results = read.csv("~/Downloads/results_RecombinationSupression_infoFig3_dominance_batch4_varg=3.csv")
results = read.csv("~/Downloads/results_RecombinationSupression_infoFig3_dominance_batch4_varg=1and2and3.csv")
results = read.csv("~/Downloads/results_RecombinationSupression_infoFig3_dominance_batch4_varg=1and2and3_dominanceAtEnd.csv")
results = read.csv("~/Downloads/results_RecombinationSupression_infoFig3_dominance_batch4_varg=1and2and3_dominanceAtEnd_redundancy.csv")

results %>%
  filter(GEN >= 0.9*max(GEN)) %>% 
  group_by(EST, VARG, FST) %>% 
  summarise(MEAN = mean(MEAN.H) ) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), fill = MEAN)) +
  geom_tile() + 
  scale_fill_gradient2(high = "purple", mid = "lightgray", low = "purple",
                       midpoint = 0.5, limits = c(0.0, 1.0)) +
  theme_classic() + labs(x = "EST", y = "FST", fill = "eta") +
  facet_grid(VARG~1) +
  coord_equal(expand = F) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig3_DOMINANCE.svg", 
       width = 3, height = 6)


results %>% 
  filter(VARG== 1.0, GEN >= 800000) %>% 
  filter(
      (EST == 0.0 & FST == 0.001 ) |
      (EST == 1.0 & FST == 0.001 ) |
      (EST == 0.7 & FST == 0.5   ) |
      (EST == 0.7 & FST == 0.001 ) 
  ) %>% 
  ggplot(aes(x = GEN, y = MEAN.H, col = interaction(EST, FST, sep = ' - '))) +
  geom_line() + 
  theme_classic() + ylim(c(0.0, 1.0)) #+ theme(legend.position = "none") 
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig3_DOMINANCE_BIAS_TIME.svg", 
       width = 2.5, height = 2)


results %>%
  filter(FST == 0.001 & EST == 0.0) %>% 
  group_by(LOCUS, FST, EST) %>%
  mutate(
    flip = any(GEN == 1198000 & !is.na(DOM) & DOM < 0.5),
    A.FREQ = if_else(flip, 1 - A.FREQ, A.FREQ)
  ) %>% 
  filter(VARG == 1.0, GEN >= 240000) %>% 
  ggplot(aes(
    x = GEN / 1000,
    y = A.FREQ,
    col = interaction(EST, FST, sep = ' - ')
  )) +
  geom_rect(
    data = data.frame(1),
    xmin = 350, xmax = 800, ymax=1, ymin=0, fill = "lightgray", col=NA, alpha = 0.25,
    inherit.aes = F) +
  geom_rect(
    data = data.frame(GEN = 1),
    xmin = 800, xmax = 1200, ymax=1, ymin=0, fill = "gray", col=NA, alpha = 0.5,
    inherit.aes = F) +
  # Individual loci: very thin
  geom_line(
    aes(group = interaction(LOCUS, EST, FST)),
    linewidth = 0.3,
    alpha = 0.4
  ) + 
  # Mean across loci: very thick
  stat_summary(
    aes(group = interaction(EST, FST)),
    fun = mean,
    geom = "line",
    col = "white",
    linewidth = 1.75,
    alpha = 0.8
  ) +
  stat_summary(
    aes(group = interaction(EST, FST)),
    fun = mean,
    geom = "line",
    linewidth = 1.0,
    alpha = 1.0
  ) +
  scale_color_manual(
    values = c("#F8766D", "#7CAE00", "#00BFC4", "#C77CFF")
  ) +
  coord_cartesian(expand = F, clip = T) +
  theme_classic() +
  theme(legend.position = 'none') +
  ylim(c(0, 1))
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig3_DOMINANCE_FREQUENCIES_TIME.svg", 
       width = 2.5, height = 2)



results %>% 
  filter(GEN >= 0.8*max(GEN), VARG== 1.0) %>% 
  group_by(EST, VARG, FST) %>% 
  summarise(MEAN = mean(FRAC.HET) ) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), fill = MEAN)) +
  geom_tile() + 
  scale_fill_gradient(high = "yellow", low = "magenta", limits = c(0, 0.20)) +
  theme_classic() + labs(x = "EST", y = "FST", fill = "h") +
  coord_equal(expand = F) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))



results %>% 
  filter(GEN >= 1e6, VARG %in% c(1.0, 3.0), FST == 0.1) %>% 
  group_by(EST, VARG) %>% 
  summarise(MEAN = mean(abs(MEAN.H - 0.5))) %>% 
  ggplot(aes(x = EST, y = MEAN, col = factor(VARG))) +
  geom_line() + 
  theme_classic() + labs(x = "EST", y = "h", col = " ") +
  ylim(c(0, 0.5))
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig_DOMh_x_EST_withRedundancy.svg", 
       width = 2.5, height = 2)




###
### Plotting histogram for various ESTxFST
###

results %>% 
  filter(GEN > 500000, GEN < 800000) %>%
  filter(VARG == 2) %>% 
  ggplot(aes(x = CHR)) +
  geom_histogram(bins = 101, fill = "black", colour = "black") +
  facet_grid(rows = vars(VARG, FST), col = vars(EST)) + 
  xlim(c(-6, 6)) +
  theme_classic()


####
#### Skewness for variou EST
#### 
####
results1 = read.csv("~/Downloads/results_RecombinationSupression_infoFig2_additiveWithRedundancy.csv") %>% filter(VARG==1, GEN > 1e6)
results2 = read.csv("~/Downloads/results_RecombinationSupression_infoFig2_batch2.csv") %>% filter(VARG==3, GEN > 1e6)
results = rbind(results1, results2)
  
results %>% 
  filter(FST == 0.1, GEN > 1e6) %>% 
  group_by(EST, VARG) %>% 
  summarise(SKEW = abs(Skew(PHENO)) ) %>% 
  ggplot(aes(x = EST, y = SKEW, col = factor((VARG)))) +
  geom_line() + 
  labs(col = " ") + 
  ylim(c(0, 1)) +
  theme_classic()
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig_SKEW_x_EST_additive.svg", 
       width = 2.5, height = 2)





####
#### Frequency of the haplotypes as a function of time
####
####

df = read.csv("~/Downloads/fig4Cfinal_eq_0_withRedundancy_infoFig4C_dRes=2.0_FST=0.1_EST=0.0_varg=1.0_Lloci=20_.txt",
              col.names = c("GEN", "LOCUS", "FREQ.A", "FREQ.AA", "FREQ.Aa", "FREQ.aa"),
              sep = " ", header = FALSE, skip = 1)

df %>% 
  #filter(FREQ.A > 0.2, FREQ.A < 0.8) %>% 
  group_by(GEN) %>% 
  summarise(
    FREQ.AA = mean(FREQ.AA),
    FREQ.Aa = mean(FREQ.Aa),
    FREQ.aa = mean(FREQ.aa),
    .groups = "drop"
  ) %>% 
  pivot_longer(
    cols = starts_with("FREQ."),
    names_to = "Genotype",
    values_to = "Frequency"
  ) %>% 
  mutate(
    Genotype = factor(
      Genotype,
      levels = c("FREQ.AA", "FREQ.Aa", "FREQ.aa"),
      labels = c("AA", "Aa", "aa")
    )
  ) %>% 
  ggplot(aes(x = GEN / 100000, y = Frequency, color = Genotype)) +
  # Dominance line
  geom_vline(
    xintercept = 8,
    linetype = "dashed",
    color = "darkgrey",
    linewidth = 0.6
  ) +
  # Genotype frequency trajectories
  geom_line(linewidth = 1.1) +
  # Colors
  scale_color_manual(
    values = c(
      "AA" = "#D55E00",
      "Aa" = "#0072B2",
      "aa" = "#009E73"
    )
  ) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    x = "Generations (× 10^5)",
    y = "Genotype frequency",
    color = "Genotype"
  ) +
  theme_classic() 
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig_FREQ_Genotypes_TIME.svg", 
       width = 4, height = 1.5)


df %>% 
  #filter(FREQ.A > 0.2, FREQ.A < 0.8) %>% 
  ggplot(
    aes(x = GEN / 1000, col = factor(LOCUS))
    ) +
  # Dominance line
  geom_vline(
    xintercept = 800,
    linetype = "dashed",
    color = "darkgrey"
  ) +
  #geom_line(aes(y = FREQ.AA), alpha = 0.4) +
  #geom_line(aes(y = FREQ.Aa), alpha = 0.4) +
  #geom_line(aes(y = FREQ.aa), alpha = 0.4) +
  geom_line(aes(y = FREQ.A), alpha = 0.4) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    x = "Generations (× 1,000)",
    y = "Allele frequency",
  ) +
  theme_classic() 



####
#### Phenotypes as a function of time
####

results = read.csv("~/Downloads/fig4Cfinal_eq_0_withRedundancy_infoFig2_dRes=2.0_FST=0.1_EST=0.0_varg=1.0_Lloci=20_.txt",
                   col.names = c("GEN", "PHENO", "CHR"),
                   sep = " ")
  
results %>% 
  ggplot(aes(x = GEN / 100000, y = PHENO)) +
  # Dominance line
  geom_vline(
    xintercept = 8,
    linetype = "dashed",
    color = "darkgrey",
    linewidth = 0.6
  ) +
  geom_hline(yintercept = c(-2, 2), col = "gray", lty = "dashed") +
  rasterise(
    geom_point(
      alpha = 0.05,
      size  = 0.1,
      position = position_jitter(width = 0.1, height = 0.2)
    ),
    dpi = 400
  ) +
  ylim(c(-7, 7)) +
  labs(
    x = "Generations (× 10^5)",
    y = "Phenotypes",
  ) +
  theme_classic()
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig_PHENOTYPES_Example.svg", 
       width = 4, height = 1.5)


p1 = results %>% 
  filter(GEN > 1000000) %>% 
  ggplot(aes(x = PHENO)) +
  geom_histogram(
    aes(y = after_stat(density* width)),
    bins = 20,
    fill = "black", col = "white",
    linewidth = 0.3,
    alpha = 0.85
  ) +
  labs(
    x = "Phenotypic value",
    y = "Frequency"
  ) +
  scale_x_continuous(
    breaks = c(-4, 0, 4),
    limits = c(-6, 6)
  ) + 
  theme_classic()+ coord_flip()

p2 = results %>% 
  filter(GEN>700000, GEN < 800000) %>% 
  ggplot(aes(x = PHENO)) +
  geom_histogram(
    aes(y = after_stat(density * width)),
    bins = 20,
    fill = "black", col = "white",
    linewidth = 0.3,
    alpha = 0.85
  ) +
  labs(
    x = "Phenotypic value",
    y = "Frequency"
  ) +
  scale_x_continuous(
    breaks = c(-4, 0, 4),
    limits = c(-6, 6)
  ) + 
  theme_classic() + coord_flip()

p1 + p2
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig_PHENOPTYPE_Histograms.svg", 
       width = 2, height = 2)



