library(ggplot2)
library(dplyr)
library(gridExtra)
library(scales)
library(zoo)  # for rollmean()

inv = read.csv("~/Downloads/resultsInversions_withStrataSize_withInversionMeanSize.txt")
inv = read.csv("~/Downloads/resultsInversions_VARG=1and2and3and5_withReplicates.csv")
inv = read.csv("~/Downloads/resultsInversions_VARG=1and3_NOredundancy_withReplicates.csv")
inv = read.csv("~/Downloads/resultsInversions_FINAL_varg=1_3_8.csv")
inv = read.csv("~/Downloads/resultsInversions_FINAL_varg=8.csv")

inv %>%
  filter(EST == 0.0, FST == 0.301) %>% 
  mutate(SIZE_scaled = SIZE/20,
         BG_scaled   = rescale(BG.N),
         colour = rgb(0, 0, BG_scaled, alpha = 4*FREQ*(1-FREQ) ) ) %>% 
  ggplot(aes(x = GEN, y = (EFFECT), 
             col = colour)) +
  geom_hline(yintercept = 0, col = "gray", alpha=0.5, lty="dashed") +
  geom_line(aes(group=factor(ID))) + scale_y_continuous(limits = c(-6, 6)) +
  scale_x_log10(limits = c(3e3, 1e6)) +
  scale_color_identity() + scale_size_identity() +
  theme_minimal() + facet_grid(rows = vars(RDN)) + 
  theme(panel.grid = element_blank()) +
  labs(title = "Evolution of Inversions",
       x = "Generation", y = "Effect")



inv %>%
  filter(GEN > 0.9*max(GEN)) %>% 
  group_by(EST, FST, RDN, GEN) %>%    
  summarise(N.inv = sum(FREQ*(1-FREQ) > 0.16)) %>% 
  group_by(EST, FST) %>%    
  summarise(N.inv.mean = mean(N.inv>0)) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), 
             fill = N.inv.mean)) +
  geom_tile() +
  theme_minimal() +
  theme(panel.grid = element_blank()) +
  labs(title = "% simulations with inversion segregating with p>0.2",
       x = "EST", y = "FST")


inv %>%
  filter(GEN > 0.2*max(GEN), FREQ*(1-FREQ) > 0.16) %>% 
  group_by(EST, FST) %>%    
  summarise(FST.mean = mean(FST.INV)) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), 
             fill = FST.mean )) +
  geom_tile() +
  theme_minimal() +
  theme(panel.grid = element_blank()) +
  labs(title = "Mean FST among inversions segregating with p>0.2",
       x = "EST", y = "FST")

inv %>%
  filter(GEN > 0.9*max(GEN)) %>% 
  group_by(EST, FST, RDN, GEN) %>%    
  summarise(N.inv = sum(FREQ*(1-FREQ) > 0.01)) %>% 
  group_by(EST, FST) %>%    
  summarise(N.inv.mean = mean(N.inv)) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), 
             fill = N.inv.mean)) +
  geom_tile() +
  theme_minimal() +
  theme(panel.grid = element_blank()) +
  labs(title = "Avg # of inversions segregating with p>0.01 per gen per simulation",
       x = "EST", y = "FST")


inv %>%
  filter(GEN > 0.9*max(GEN), FREQ > 0.05) %>% 
  group_by(EST, FST, RDN, GEN) %>%    
  summarise(L.inv = mean(SIZE)) %>% 
  group_by(EST, FST) %>%    
  summarise(L.inv.mean = mean(L.inv)) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), 
             fill = L.inv.mean)) +
  geom_tile() +
  theme_minimal() +
  theme(panel.grid = element_blank()) +
  labs(title = "Avg # of inverted sites with p>0.05 per gen per simulation",
       x = "EST", y = "FST")

inv %>%
  filter(GEN > 0.8*max(GEN), FREQ > 0.01) %>% 
  group_by(EST, FST, RDN, GEN) %>%    
  summarise(BG.mean = mean(BG.pp),
            BG.inv.var = var(BG.pp)) %>% 
  group_by(EST, FST) %>%    
  summarise(BG.inv.mean = mean(BG.inv.var)) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), 
             fill = BG.inv.mean)) +
  geom_tile() +
  theme_minimal() +
  theme(panel.grid = element_blank()) +
  labs(title = "Avg variance in inverted backgrounds for inversions with p>0.01",
       x = "EST", y = "FST")


inv %>%
  filter(GEN > 0.9*max(GEN), FREQ > 0.01) %>% 
  group_by(EST, FST, RDN, GEN) %>%    
  summarise(EFFECT.mean = mean(abs(EFFECT))) %>% 
  group_by(EST, FST) %>%    
  summarise(EFFECT.mean = mean(EFFECT.mean)) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), 
             fill = EFFECT.mean)) +
  geom_tile() +
  theme_minimal() +
  theme(panel.grid = element_blank()) +
  labs(title = "Avg |effect| among inversions with p>0.01",
       x = "EST", y = "FST")


inv %>%
  filter(FREQ*(1-FREQ) > 0.16) %>% 
  group_by(GEN, EST, FST) %>% 
  summarise(SIZE.m = mean(SIZE)) %>% 
  ggplot(aes(x = GEN, y = SIZE.m)) +
  geom_line() +
  theme_classic() +
  theme(panel.grid = element_blank()) +
  facet_grid(rows = vars(EST), cols = vars(FST)) + 
  labs(title = "Inversion size as a function of time",
       x = "GEN", y = "Inversion size")


aveInv = inv %>%
  filter(FREQ * (1 - FREQ) > 0.16, EST %in% c(0.0, 0.4, 1.0), FST %in% c(0.001, 0.451, 0.901)) %>%
  group_by(GEN, EST, FST) %>%
  summarise(SIZE.m = mean(SIZE), .groups = "drop") %>%
  group_by(EST, FST) %>%
  arrange(GEN) %>%
  mutate(SIZE.m.avg = zoo::rollmean(SIZE.m, k = 20, fill = NA, align = "left"))

inv %>% 
filter(FREQ * (1 - FREQ) > 0.16, EST %in% c(0.0, 0.4, 1.0), FST %in% c(0.001, 0.451, 0.901)) %>%
ggplot(aes(x = GEN)) +
  geom_line(aes(y = SIZE, colour = factor(ID.OL)), alpha = 0.5) +  # original data
  geom_line(data = aveInv, aes(y = SIZE.m.avg), colour = "red", linewidth = 1) +  # smoothed line
  theme_classic() +
  theme(panel.grid = element_blank(), legend.position = "none") + #scale_x_log10(limits = c(1e3, 1e6)) + 
  facet_grid(rows = vars(EST), cols = vars(FST)) +
  scale_color_discrete() + 
  labs(title = "Inversion size as a function of time",
       x = "GEN", y = "Inversion size")

## Histogram of strata
inv %>% 
  filter(#FREQ * (1 - FREQ) > 0.1, 
         EST %in% c(0.0, 0.1, 1.0), 
         FST %in% c(0.001, 0.100, 0.9)) %>%
  group_by(EST, FST, RDN, ID.OL, GEN) %>% 
  summarise(SIZE.mostcommon = SIZE[which.max(FREQ)]) %>%
  group_by(EST, FST, RDN, ID.OL) %>% 
  arrange(GEN) %>% 
  mutate(
    SIZE_prev = lag(SIZE.mostcommon), 
    GEN_prev = lag(GEN), 
    STRATA = ifelse(GEN - GEN_prev == 2000, SIZE.mostcommon - SIZE_prev, NA) 
  ) %>% 
filter(STRATA != 0) %>% 
ggplot(aes(x = STRATA)) +
  geom_histogram(breaks = seq(-20, 20, 1)) + 
  geom_vline(xintercept = 0, col = "gray", lty = "dashed") +
  geom_vline(
    data = function(d) d %>% filter(STRATA > 0) %>% group_by(EST, FST) %>%
      summarise(mean_pos = mean(STRATA), .groups = "drop"),
    aes(xintercept = mean_pos),
    col = "red", lty = "dashed"
  ) +  theme_classic() +
  theme(panel.grid = element_blank()) +
  facet_grid(rows = vars(EST), cols = vars(FST)) +
  scale_color_discrete() + 
  labs(title = "Inversion growth by strata, subset p>0.2",
       x = "Stratum size", y = "Count")


## Histogram of strata
inv %>% 
  filter(FREQ*(1-FREQ) > 0.16) %>% 
  #filter(ID != ID.OL) %>% # Only considering overlaps
  group_by(EST, FST, ID) %>% 
  summarise(STRATUM = unique(STRATUM)) %>% 
  filter(STRATUM > 0) %>% 
  ggplot(aes(x = STRATUM)) +
  geom_histogram(breaks = seq(0, 10, 1)) + 
  geom_vline(
    data = function(d) d %>% filter(STRATUM > 0) %>% group_by(EST, FST) %>%
      summarise(mean_pos = mean(STRATUM), .groups = "drop"),
    aes(xintercept = mean_pos),
    col = "red", lty = "dashed"
  ) +  theme_classic() +
  theme(panel.grid = element_blank()) +
  facet_grid(rows = vars(EST), cols = vars(FST), scales = "free") +
  scale_color_discrete() + 
  labs(title = "Inversion growth by strata, subset p>0.2",
       x = "Stratum size", y = "Count")


inv %>% 
  filter(FREQ*(1-FREQ) > 0.1) %>% 
  #filter(ID != ID.OL) %>% # Only considering overlaps
  group_by(EST, FST, ID) %>% 
  summarise(STRATUM = unique(STRATUM)) %>% 
  filter(STRATUM > 0) %>% 
  ggplot(aes(x = STRATUM)) +
  geom_histogram(breaks = seq(0.5, 16, 1)) + 
  geom_vline(xintercept = 4, col = "blue", lty = "dashed") +
  geom_vline(
    data = function(d) d %>% filter(STRATUM > 0) %>% group_by(EST, FST) %>%
      summarise(mean_pos = mean(STRATUM), .groups = "drop"),
    aes(xintercept = mean_pos),
    col = "red", lty = "dashed"
  ) +  theme_classic() +
  theme(panel.grid = element_blank()) +
  facet_grid(rows = vars(EST), cols = vars(FST), scales = "free") +
  scale_color_discrete() + 
  labs(title = "Inversion growth by strata, subset p>0.1",
       x = "Stratum size", y = "Count")


inv %>% 
  #filter(FREQ*(1-FREQ) > 0.16) %>% 
  group_by(EST, FST, ID.OL, RND) %>% 
  mutate(T0 = min(GEN)) %>% 
  ggplot(aes(x = (GEN- T0)/1000, y = EFFECT, group=factor(ID), color = SIZE, 
             alpha = 0.5*FREQ*(1-FREQ)))  +
  geom_point(size = 0.1) + 
  facet_grid(EST ~ FST) + scale_alpha_identity() + 
  theme_classic() + scale_color_viridis_c(limits = c(0, 20)) + 
  labs(x = "Generations segregating (x1000)", y = "Effect", 
       col = "Size (# loci)")


inv %>% 
  filter(is.na(EST)==F|is.na(FST)==F) %>% 
  #filter(EST %in% c(0, 1, 0.2), FST %in% c(0.001, 0.151, 0.901)) %>% 
  #filter(FREQ*(1-FREQ) > 0.16) %>% 
  ggplot(aes(x = GEN/1000, y = EFFECT, group=factor(ID), color = factor(ID!=ID.OL),
             alpha = 0.5*FREQ*(1-FREQ)))  +
  geom_point(size = 0.1) + 
  facet_grid(EST ~ FST) + scale_alpha_identity() +
  theme_classic() + scale_color_discrete() + 
  labs(x = "Generations segregating (x1000)", y = "Effect", 
       col = "Overlapping")

inv %>% 
  #filter(FREQ*(1-FREQ) > 0.16) %>% 
  group_by(FST, EST, RDN, ID.OL) %>% 
  mutate(T0 = min(GEN)) %>% 
  ggplot(aes(x = (GEN-T0)/1000, y = EFFECT, color=(RDN), alpha = 0.5*FREQ*(1-FREQ)))  +
  geom_point(size = 0.1, aes(group=factor(ID))) + 
  facet_grid(EST ~ FST) + scale_alpha_identity() +
  theme_classic() + scale_color_viridis_c() + 
  labs(x = "Generations segregating (x1000)", y = "Size") + theme(legend.position = "none")

inv %>% 
  #filter(FREQ*(1-FREQ) > 0.16) %>% 
  group_by(FST, EST, RDN, ID) %>% 
  mutate(T0 = min(GEN)) %>% 
  ggplot(aes(x = (GEN-T0)/1000, y = EFFECT, color=(RDN), alpha = 0.5*FREQ*(1-FREQ)))  +
  geom_point(size = 0.1, aes(group=factor(ID))) + 
  facet_grid(EST ~ FST) + scale_alpha_identity() +
  theme_classic() + scale_color_viridis_c() + 
  labs(x = "Generations segregating (x1000)", y = "Size") + theme(legend.position = "none")


inv %>% 
  filter(FREQ*(1-FREQ) > 0.16) %>% 
  ggplot() +
  geom_rect(aes(
    xmin = GEN/1000 - 1,
    xmax = GEN/1000 + 1,
    ymin = START,
    ymax = START+SIZE,
    fill = factor(ID), #EFFECT,
    alpha = 0.25*FREQ*(1-FREQ),
  ), colour = NA) +
  labs(x = "Time", y = "Value") +
  facet_grid(EST ~ FST) + scale_alpha_identity() +
  theme_classic() + scale_fill_viridis_d() + theme(legend.position = "none") 


inv %>% 
  #filter(EST %in% c(0, 1, 0.2), FST %in% c(0.001, 0.151, 0.901)) %>% 
  filter(FREQ*(1-FREQ) > 0.1) %>% 
  group_by(FST, EST, RDN, GEN ) %>% 
  summarise(MEAN.SIZE = mean(SIZE), 
            N         = n(),
            GEN.id = unique(round(GEN/50000))) %>% 
  group_by(FST, EST, RDN, GEN.id) %>% 
  summarise(MEAN.SIZE = mean(MEAN.SIZE), 
            N         = mean(N)) %>%
  ggplot(aes(y = MEAN.SIZE, col=N, x = GEN.id, group = factor(RDN))) +
  geom_line(alpha = 0.5, lwd = 1.2) +  
  theme_classic() +
  theme(panel.grid = element_blank()) +
  facet_grid(rows = vars(EST), cols = vars(FST)) +
  ylim(c(0, 20)) +
  scale_color_viridis_c() + 
  labs(title = "Inversion growth by strata, subset p>0.1 - varg=3.0, lbar=8",
       y = "Inversion size", x = "Generations (x 50000)", col = "# inversions\nsegregating")


inv %>% 
  #filter(EST %in% c(0, 1, 0.2), FST %in% c(0.001, 0.151, 0.901)) %>% 
  filter(FREQ*(1-FREQ) > 0.1) %>% 
  filter(GEN >= 0.8*max(GEN)) %>% 
  ggplot(aes(x = SIZE)) +
  geom_histogram(breaks = seq(0.5, 20.5, 1)) + 
  geom_vline(
    data = function(d) d %>% group_by(EST, FST) %>% summarise(mean_pos = mean(SIZE), .groups = "drop"),
    aes(xintercept = mean_pos),
    col = "red", lty = "dashed"
  ) +  theme_classic() +
  theme(panel.grid = element_blank()) +
  facet_grid(rows = vars(EST), cols = vars(FST), scales = "free") +
  scale_color_discrete() + 
  labs(title = "Inversion growth by strata, subset p>0.1 (t>80'000)",
       x = "Inversion size", y = "Count")


inv %>% 
  filter(FREQ*(1-FREQ) > 0.09) %>% 
  mutate(OVERLAP = ifelse(ID!=ID.OL, 1, 0)) %>% #Different IDs means overlapping
  group_by(EST, FST, RDN, ID) %>%
  summarise(OVERLAP = mean(OVERLAP)) %>% 
  group_by(EST, FST) %>%
  summarise(PROP = mean(OVERLAP)) %>% 
  ggplot(aes(x = factor(EST), y = factor(FST), fill = PROP)) +
  geom_tile() + theme_classic() +
  scale_fill_viridis_c(limits = c(0, 1.0)) + 
  labs(title = "Proportion of overlap across inversions whose freq >0.1",
       x = "EST", y = "FST")


read.csv("~/Downloads/resultsInversionsPhenotypes_varg=3.0_lbar=4_detailed.txt") %>% 
  ggplot(aes(x = PHENO, alpha = 0.8))  +
  geom_histogram() + 
  facet_grid(EST ~ FST) + scale_alpha_identity() +
  theme_classic() + scale_color_discrete()


read.csv("~/Downloads/resultsInversionsDominancePhenotypes_varg=1.0_lbar=4.txt") %>% 
  ggplot(aes(x = GEN, y = PHENO))  +
  geom_jitter(width = 1000, alpha = 0.1, size = 0.1) + 
  facet_grid(EST ~ FST) + #scale_alpha_identity() +
  theme_classic() #+ scale_color_discrete()

read.csv("~/Downloads/resultsInversionsDominancePhenotypes_varg=1.0_lbar=4.txt") %>% 
  ggplot(aes(x = GEN/1000, y = PHENO))  +
  geom_jitter(width = 1, alpha = 0.1, size = 0.1) + 
  facet_grid(EST ~ FST) + #scale_alpha_identity() +
  theme_classic() + #scale_color_discrete()
  scale_x_log10(limits = c(2, NA))

inv %>% 
  #filter(FREQ*(1-FREQ) > 0.1) %>% 
  group_by(FST, ID, EST, VARG, RDN) %>% 
  summarise(MEAN.STRATUM = mean(STRATUM)) %>% 
  ggplot(aes(x = MEAN.STRATUM)) +
  geom_histogram(alpha = 0.5, lwd = 1.2)  + 
  geom_vline(
    data = function(d) d %>% group_by(EST, FST, VARG) %>% summarise(mean_pos = mean(MEAN.STRATUM), .groups = "drop"),
    aes(xintercept = mean_pos),
    col = "red", lty = "dashed"
  ) + 
  geom_vline(aes(xintercept = 200), col = "darkblue", lty = "dashed") +
  theme_classic() +
  theme(panel.grid = element_blank()) +
  facet_grid(rows = vars(EST), cols = vars(FST, VARG)) +
  scale_color_viridis_c() + 
  labs(title = "Inversion growth by strata, subset p>0.1",
       y = "Inversion size", x = "Generations (x 50000)", col = "# inversions\nsegregating")


inv %>% 
  filter(FREQ*(1-FREQ) > 0.1, FST == 0.1, EST == 1.0, L.BAR == 200) %>% 
  group_by(FST, ID, EST, VARG, RND, L.BAR) %>% 
  summarise(MEAN.STRATUM = mean(STRATUM)) %>% 
  filter(MEAN.STRATUM > 0) %>% 
  ggplot(aes(x = MEAN.STRATUM)) +
  geom_histogram(alpha = 0.5, lwd = 1.2)  + 
  geom_vline(
    data = function(d) d %>% group_by(EST, FST, VARG) %>% summarise(mean_pos = mean(MEAN.STRATUM), sd_pos = sd(MEAN.STRATUM), .groups = "drop"),
    aes(xintercept = mean_pos),
    col = "red", lty = "dashed" ) + 
  geom_vline(data = function(d) d, aes(xintercept = L.BAR), col = "darkblue", lty = "dashed") +
  theme_classic() +
  theme(panel.grid = element_blank()) +
  facet_grid(rows = vars(EST), cols = vars(FST, VARG)) +
  scale_color_viridis_c() + 
  labs(title = "Inversion growth by strata, subset p>0.1",
       x = "Stratum size")

inv %>% 
  filter(FREQ*(1-FREQ) > 0.1) %>% 
  group_by(FST, ID, EST, VARG, RND, L.BAR) %>% 
  summarise(MEAN.STRATUM = mean(STRATUM)) %>% 
  filter(MEAN.STRATUM > 0) %>% 
  group_by(EST, FST, VARG, L.BAR) %>% 
  summarise(mean_pos = mean(MEAN.STRATUM), 
            sd_pos = sd(MEAN.STRATUM)) %>% 
  ggplot(aes(x = factor(EST, levels = sort(unique(EST))), 
             y = mean_pos / L.BAR, 
             ymin = (mean_pos-sd_pos) / L.BAR,
             ymax = (mean_pos+sd_pos) / L.BAR,
             group = interaction(L.BAR),
             col = factor(L.BAR)) )  + 
  geom_line(alpha = 0.5, lwd = 1.2) +
  geom_point(alpha = 0.5, lwd = 1.2) +
  geom_errorbar(alpha = 0.5, lwd = 1.2) +
  geom_hline(yintercept = 1, col = "darkgray", lty = "dashed") +
  theme_classic() +
  facet_grid(rows = vars(FST), col = vars(VARG)) +
  theme(panel.grid = element_blank()) +
  scale_color_viridis_d() + 
  labs(title = "Average strata size",
       x = "EST", y="", col = "Input-mean")


inv %>% 
  #filter(EST %in% c(0, 1, 0.2), FST %in% c(0.001, 0.151, 0.901)) %>% 
  filter(FREQ*(1-FREQ) > 0.1) %>% 
  ggplot(aes(x = GEN/1000, y = EFFECT, group=factor(ID), color = factor(ID!=ID.OL),
             alpha = 0.5*FREQ*(1-FREQ)))  +
  geom_point(size = 0.51) + 
  facet_grid(rows = vars(EST), cols = vars(FST, VARG)) +
  scale_alpha_identity() +
  theme_classic() + scale_color_discrete() + 
  labs(x = "Generations segregating (x1000)", y = "Effect", 
       col = "Overlapping")


inv %>% 
  filter(FREQ*(1-FREQ) > 0.1, GEN > 1000) %>% 
  group_by(FST, EST, VARG) %>% 
  mutate(RNDMIN = sample(RDN, 1)) %>% 
  filter(RNDMIN == RDN) %>% 
  ggplot(aes(xmin = log10(GEN-501), xmax = log10(GEN+501))) +
  #ggplot(aes(xmin = GEN-500, xmax = GEN+500)) +
  geom_rect(aes(ymin = START, ymax = START+SIZE, fill = EFFECT, alpha = 0.2)) + 
  theme_classic() +
  theme(panel.grid = element_blank(), legend.position = "right") +
  facet_grid(rows = vars(EST), cols = vars(FST, VARG)) +
  scale_fill_viridis_c() + 
  scale_alpha_identity() +
  scale_y_continuous(limits = c(0, 2000))


inv %>% 
  filter(FREQ * (1 - FREQ) > 0.1, GEN == 100002, VARG==8) %>% 
  group_by(FST, EST, VARG, RND) %>% 
  summarise(
    FRAC_INV = fraction_inverted(START, SIZE)*100, 
    .groups = "drop_last") %>% 
  summarise(FRAC_INV = mean(FRAC_INV), 
            .groups = "drop") %>%
  ggplot(aes(x = factor(EST), y = factor(FST), fill = FRAC_INV)) +
  geom_tile() +
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    legend.position = "right",
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  ) +
  facet_grid(cols = vars(VARG)) +
  scale_fill_viridis_c(limits = c(0, 100), direction=-1)
ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fracRS_InversionsNoRedundancy_varg=8.svg", 
       width = 4, height = 3)



inv %>% 
  filter(FREQ * (1 - FREQ) > 0.1, GEN == 100002) %>% 
  group_by(FST, EST, VARG, RND) %>% 
  summarise(
    MAJOR_FREQ = max(FREQ), 
    .groups = "drop_last") %>% 
  summarise(MEAN_MAJOR_FREQ = mean(MAJOR_FREQ), 
            .groups = "drop") %>%
  ggplot(aes(x = factor(EST), y = factor(FST), fill = MEAN_MAJOR_FREQ)) +
  geom_tile() +
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    legend.position = "right",
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  ) +
  facet_grid(cols = vars(VARG)) +
  scale_fill_viridis_c(limits = c(0, 1))

