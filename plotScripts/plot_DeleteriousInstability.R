library(dplyr)
library(ggplot2)
library(stringr)
library(patchwork)
library(DescTools)
library(ggrastr)

results = read.csv("~/Downloads/results_StudyAccumulation.txt")
results = read.csv("~/Downloads/results_StudyAccumulation_NEW.txt")

results %>% 
  ggplot(aes(x = GEN/1000, y = PHENO, col = log10(1-LOAD.REL))) +
  geom_hline(yintercept = c(-2, 2), col = "gray", lty = "dashed") +
  rasterise(
    geom_point(alpha = 0.1, size = 0.02), 
    dpi = 300
  ) +
  facet_grid(rows = vars(VARG, FST, EST))+
  ylim(c(-7, 7)) + 
  scale_color_gradient(
    low = "red",
    high = "gray",na.value = "darkred",
    limits = c(-1, 0)) +
  theme_classic()

ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig7_DELETERIOUS_INSTABILITY_varg=1and2and3and4_logscale.svg", 
       width = 6, height = 8)


results %>% 
  filter(EST == 0, VARG == 1) %>% 
  filter(GEN > 270000, GEN < 290000) %>% 
  ggplot(aes(x = GEN / 1000, y = PHENO, col = LOAD.REL)) +
  geom_hline(yintercept = c(-2, 2), col = "gray", lty = "dashed") +
  rasterise(
    geom_point(
      alpha = 0.1,
      size  = 0.5,
      position = position_jitter(width = 0.3, height = 0.2)
    ),
    dpi = 300
  ) +
  facet_grid(rows = vars(VARG, FST, EST)) +
  ylim(c(-7, 7)) +
  scale_color_gradient(
    low = "gray",
    high = "red",
    limits = c(0, 1)
  ) +
  theme_classic()
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig7_DELETERIOUS_INSTABILITY_DETAIL.svg", 
       width = 5, height = 1.5)

results %>% 
  filter(EST == 0) %>% 
  ggplot(aes(x = LOAD.TOT, y = LOAD.REL, col = log10(GEN) )) + 
  geom_point(alpha = 0.5, size = 0.1)
