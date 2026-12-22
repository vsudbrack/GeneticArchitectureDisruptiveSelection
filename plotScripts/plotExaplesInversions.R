library(dplyr)
library(ggplot2)
library(stringr)
library(patchwork)
library(DescTools)

# Goes through all mutInfo files in the same folder
#folder = "/work/FAC/FBM/DEE/cmullon/default/genarch/"
folder = "~/Downloads/linkageInversions_freeRecomb/"
names = list.files(path=folder, 
                   pattern="linkageInversions_eq_.*_withoutRedundancy_infoFig5inv_.*", 
                   full.names=TRUE, recursive=FALSE)

# Summary statistics is saved here
results = data.frame()

for (filename in names){
  row = read.table(filename, 
                   col.names = c("GEN", "NINV", "LD.MEAN", "LD.MIN", "N.REGIONS", "DIST.MEAN"),
                   row.names = NULL)
  filename = substr(filename, 1, nchar(filename) - 4)
  
  pts = str_split(filename, "_")
  row$REP = as.numeric(pts[[1]][4])
  row$GAMMA  = 1
  row$FST  = as.numeric(gsub("[A-Z, a-z, =]", '', pts[[1]][str_detect(pts[[1]], 'FST=' )]))
  row$EST  = as.numeric(gsub("[A-Z, a-z, =]", '', pts[[1]][str_detect(pts[[1]], 'EST=' )]))
  row$VARG = as.numeric(gsub("[A-Z, a-z, =]", '', pts[[1]][str_detect(pts[[1]], 'varg=')]))
  
  results = rbind(results, row)
}

results %>% 
  filter(GEN < 30000) %>% 
  group_by(VARG, FST) %>% 
  summarise(
    MEAN.LD = mean(LD.MEAN[LD.MEAN >= 0 & N.REGIONS > 1]),
    REGIONS = mean(N.REGIONS)) %>% 
  ggplot(aes(x = factor(VARG), y = factor(FST), fill = MEAN.LD)) +
  geom_tile() + 
  scale_fill_gradient(limits = c(0, 1.0)) +
  theme_classic() + 
  labs(x = "VarG", y = "FST", fill = "Mean LD between\ninversions\naveraged over\ngenerations with\nmore than one\nunlinked region\n<r^2>") +
  coord_equal(expand = F) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

results %>% 
  filter(GEN < 30000, VARG<8) %>% 
  group_by(VARG, FST) %>% 
  summarise(
    MEAN.LD = mean(LD.MEAN[LD.MEAN >= 0.9 & N.REGIONS > 1]),
    REGIONS = mean(N.REGIONS)) %>% 
  ggplot(aes(x = factor(VARG), y = factor(FST), fill = REGIONS)) +
  geom_tile() + 
  scale_fill_gradient(limits = c(1, NA)) +
  theme_classic() + 
  #labs(x = "VarG", y = "FST", fill = "avg # of unlinked regions") +
  labs(x = "VarG", y = "FST", fill = "Mean number of\nunlinked region\nsegregating") +
  coord_equal(expand = F) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

results %>%
  filter(GEN < 30000) %>%
  group_by(VARG, FST, REP) %>%
  arrange(GEN, .by_group = TRUE) %>%
  summarise(
    MULTIPLE_UNLINKED = {
      r <- rle(LD.MEAN >= 0.9 & N.REGIONS > 1)
      any(r$lengths >= 3 & r$values)
    },
    .groups = "drop"
  ) %>% 
  group_by(VARG, FST) %>%
  summarise(
    MEAN = mean(MULTIPLE_UNLINKED)
  ) %>% 
  ggplot(aes(x = factor(VARG), y = factor(FST), fill = MEAN)) +
  geom_tile() + 
  scale_fill_gradient(
    low = "white",
    high = "black",
    limits = c(0.0, 1.0)
  ) +
  theme_classic() + 
  labs(x = "VarG", y = "FST", fill = "Fraction of replicates\nwhere two unlinked\nregions segregated\nunder strong LD\nfor more than 6000 gens.") +
  coord_equal(expand = F) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/inversion_FracReplicates_EST=1_FreeRecomb.svg", 
       width = 4, height = 3)





##########
########## Plotting the example of a inversion system
##########

df = read.table("~/Downloads/exampleInversions_2.txt",
                header = FALSE,
                col.names = c("GEN", "IND", "CHR", "INV.START", "INV.LENGTH"))



df %>% 
  filter(GEN %in% (seq(1000, 7000, 1000) + 2)) %>% 
  ggplot() +
  geom_rect(
    data = expand.grid(GEN = seq(1000, 7000, 1000) + 2, CHR = c(0,1)),
    aes(xmin = GEN/3 + 100*CHR - 30,
        xmax = GEN/3 + 100*CHR + 30,
        ymin =-0.5,
        ymax = 19.5),
    colour = "lightgray", alpha = 0.4,
    linewidth = 0.0
  ) +
  geom_rect(
    data = ~ filter(.x, INV.START >= 0),
    aes(xmin = GEN/3 + 100*CHR - 40,
        xmax = GEN/3 + 100*CHR + 40,
        ymin = INV.START - 0.5,
        ymax = INV.START + INV.LENGTH + 0.5,
        fill = factor(CHR)),
    colour = "black",
    linewidth = 0.0
  ) +
  facet_wrap(~ IND, ncol = 1, labeller = label_both) +
  scale_x_continuous(
    breaks = seq(1.5, 15.5, 2),
    labels = seq(1000, 8000, 1000) + 2
  ) +
  scale_y_continuous(
    breaks = seq(0, 19, 2),
    limits = c(-0.5, 19.5)
  ) +
  labs(x = "Generation",
       y = "Genomic position",
       fill = "Chromosome") +
  theme_classic() + theme(legend.position = "none")
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/example_inversion_system_EST=1.svg", 
       width = 4, height = 3)


df = read.table("~/Downloads/exampleInversionsFreqs_0.txt",
                header = FALSE,
                col.names = c("GEN", "INV", "POS", "FREQ.INV", "FREQ.ANC"))

df %>% 
  filter(GEN %in% (seq(1000, 7000, 1000) + 2)) %>% 
  ggplot() +
  geom_hline(yintercept = (seq(1000, 7000, 1000) + 2)/300+1, lty="dashed", col="darkgray") +
  geom_hline(yintercept = (seq(1000, 7000, 1000) + 2)/300+0, lty="dashed", col="darkgray") +
  geom_hline(yintercept = (seq(1000, 7000, 1000) + 2)/300+0.5, lty="dashed", col="lightgray") +
  #geom_segment(
  #  aes(x = POS,
  #      xend = POS,
  #      y = GEN/300 + FREQ.ANC,
  #      yend = GEN/300 + FREQ.INV,
  #      col = factor(INV)),
  #  position = position_jitter(width = 0.2, height = 0, seed = 42),
  #  arrow = grid::arrow(length = grid::unit(2, "mm"), type = "closed"),
  #  linewidth = 1.2, alpha = 0.8
  #) +
  geom_point(
    aes(x = POS,
        y = GEN/300 + FREQ.INV,
        col = factor(INV)), size = 2, alpha = 0.7, pch = 17
  ) +
  geom_point(
    aes(x = POS,
        y = GEN/300 + FREQ.ANC,
        col = factor(INV)), size = 2, pch = 16, alpha = 0.7
  ) +
  labs(y = "Generation",
       x = "Genomic position",
       col = "Stratum") +
  scale_y_continuous(
    breaks = c((seq(1000, 7000, 1000) + 2)/300+0, (seq(1000, 7000, 1000) + 2)/300+1),
    labels = c(rep("0", 7), rep("1", 7))
  ) +
  scale_colour_manual(values = c(
    "11618" = "#DF463E",
    "19505" = "#5EA8CE",
    "31359" = "#EEE168",
    "42122" = "#FFFFFF",
    "56382" = "#D68C61",
    "62371" = "#63BFC4"
  )) + 
  theme_classic()


