library(ggplot2)
library(dplyr)
library(gridExtra)
library(scales)
library(zoo)  # for rollmean()
library(DescTools)
library(tidyr)
library(patchwork)
library(slider)
library(ggrastr)

inv = read.csv("~/Downloads/resultsDelMuts_lbar=4.txt")

inv %>% 
  drop_na() %>% 
  filter(GEN > 20000, EST == 0.3) %>% 
  ggplot(aes(x = GEN/10000, y = SKEW, col = COR)) +
  geom_point(size = 0.2) +
  geom_hline(yintercept = 0, lty = "dashed", col = "gray") +
  theme_minimal() +
  facet_grid(EST + VARG ~ DMS + DMH ) + 
  theme(panel.grid = element_blank()) +
  scale_color_viridis_c() +
  labs(title = " ",
       x = "Generations (x10000)", y = "Skew")
  
inv %>% 
  drop_na() %>% 
  filter(GEN > 20000) %>% 
  ggplot(aes(x = GEN/10000, y = VAR, col = COR)) +
  geom_point(size = 0.2) +
  geom_hline(yintercept = 0, lty = "dashed", col = "gray") +
  theme_minimal() +
  facet_grid(VARG ~ DMS + DMH ) + 
  theme(panel.grid = element_blank()) +
  scale_color_viridis_c() +
  labs(title = " ",
       x = "Generations (x10000)", y = "Kurt")


inv = read.csv("~/Downloads/DeleteriousMutationsOvershooting_exp_indInfo_dRes=2.0_FST=0.001_EST=0.0_varg=2.5_Lloci=20_DMs=0.0_DMh=0.5_.txt")
inv %>% 
  ggplot(aes(x = V1/10000, y = V3, col = V4)) +
  geom_point(size = 0.1, alpha = 0.1) +
  geom_hline(yintercept = 0, lty = "dashed", col = "gray") +
  theme_minimal() +
  theme(panel.grid = element_blank()) +
  scale_color_viridis_c() +
  labs(title = " ",
       x = "Generations (x10000)", y = "Pheno")


#######
####### Deleterious variants
#######

df = read.csv("~/Downloads/resultsPlotsForLoadBiallelic_h=0.25_s=0.005_rare_backmutation.txt") #%>% filter(EST == 1)

p1 = df %>% 
  filter(VARG<10) %>% 
  ggplot() +
  geom_vline(xintercept = 0, col = "gray", lwd = 2, alpha = 0.6 ) +
  geom_hline(yintercept = 1e-5 / (0.25 * 0.005), col = "gray", lwd = 2, alpha = 0.6) + 
  geom_line(
    aes(x = GEN/1000, y = AVG.FREQ, 
        #pch = factor(N.INV>0), 
        col = interaction(GAMMA, EST, FST, VARG, sep = " ")),
    alpha = 0.7
    ) +
  theme_classic() + 
  scale_linewidth_manual(
    values = c(0.3, 1.3)
  ) +
  labs(x = "Generations (thousands)", y = "Avg. frequency", col = " ")

p2 = df %>% 
  filter(GEN > -50000) %>% 
  filter(VARG<10, FST == 0.1) %>% 
  ggplot() +
  geom_vline(xintercept = 0, col = "gray", lwd = 2, alpha = 0.6 ) +
  geom_line(aes(
    x = GEN/1000, y = N.INV, col = interaction(GAMMA, FST, EST, VARG)),
    lwd = 1.2, alpha = 0.4) +
  theme_classic() + 
  labs(x = "Generations (thousands)", y = "# invs (MAF>10%)", col = " ")

p3 = df %>% 
  filter(GEN > -50000, EST == 1) %>% 
  filter(VARG<10) %>% 
  ggplot() +
  geom_line(aes(x = GEN, y = N.ONE, col = interaction(GAMMA, FST, EST, VARG))) +
  theme_classic() + 
  labs(x = "Generations", y = "# muts (MAF>1%)", col = " ")

p4 = df %>% 
  filter(GEN > -50000) %>% 
  filter(VARG<10) %>% 
  ggplot() +
  geom_vline(xintercept = c(2.5e5), col = "darkgray", lty = "dashed") +
  geom_line(aes(x = GEN, y = VAR.Z, col = interaction(GAMMA, FST, EST, VARG))) +
  theme_classic() + 
  labs(x = "Generations", y = "Variance", col = " ")

p5 = df %>% 
  filter(GEN > -50000) %>% 
  filter(VARG<10, FST == 0.1) %>% 
  ggplot() +
  geom_line(aes(x = GEN/1000, y = SKEW.Z, col = interaction(GAMMA, FST, EST, VARG)),
            alpha = 0.7) +
  theme_classic() + 
  labs(x = "Generations (thousands)", y = "Skewness", col = " ")


p6 = df %>% 
  filter(GEN > -50000) %>% 
  filter(VARG<10, FST == 0.1) %>% 
  ggplot() +
  geom_line(aes(x = GEN, y = 1-LOAD.POP, col = interaction(GAMMA, FST, EST, VARG)),
            alpha = 0.7) +
  theme_classic() + 
  labs(x = "Generations", y = "Load", col = " ")


p1 / p2 / p5
p1 / p2

ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig_Load_FST=0.1.svg", 
       width = 5, height = 10)

p1 + geom_hline(yintercept = 1e-5 / 0.25 / 0.005 )

#########
df = read.table("~/Downloads/PlotsForLoadBiallelic_0_loadInfo_gamma=3.0_FST=0.001_EST=0.0_varg=40000.0_Lloci=20_lbar=400.0_.txt",
              col.names = c("GEN", "N.ALL", "N.ONE", "N.FIVE", "N.TEN", "N.INV", "VAR.Z", "SKEW.Z", "LOAD.POP", "LOAD.IND", "VAR.LOAD", "AVG.MUT", "AVG.FREQ"),
              row.names = NULL)
df = read.table("~/Downloads/PlotsForLoadBiallelic_0_loadInfo_gamma=3.0_FST=0.001_EST=0.0_varg=1.0_Lloci=20_lbar=400.0_.txt",
                col.names = c("GEN", "N.ALL", "N.ONE", "N.FIVE", "N.TEN", "N.INV", "VAR.Z", "SKEW.Z", "LOAD.POP", "LOAD.IND", "VAR.LOAD", "AVG.MUT", "AVG.FREQ"),
                row.names = NULL)

df %>% 
  filter(GEN > -50000, GEN < 0, VARG == 1, GAMMA == 3) %>% 
  ggplot() +
  geom_line(aes(x = GEN/1000, y = LOAD.IND,
                col = interaction(GAMMA, EST, FST, VARG, sep = " ")),
            alpha = 0.4, lwd = 2) +
  #geom_hline(yintercept = 1e-5 / (0.25 * 0.005), col = "red", lwd = 2) +
  theme_classic() + 
  labs(x = "Generations (thousands)", y = "#muts segregating", col = " ")


df = read.csv("~/Downloads/resultsPlotsForLoadBiallelic_FINAL_h=0.25_s=0.005_rare_backmutation.txt")

df %>%
  filter(FST == 0.1) %>% 
  filter(GEN > -30000, VARG < 10) %>%
  group_by(VARG, EST, FST, GAMMA) %>%
  mutate(
    across(
      where(is.numeric) & !any_of("GEN"),
      ~ .x / (1-(1-0.005)^2000),
      .names = "{.col}_norm"
    )
  ) %>%
  filter(GEN >= 0) %>%
  arrange(GEN, .by_group = TRUE) %>%
  mutate(
    LOAD.IND_smooth = slide_dbl(
      LOAD.IND_norm,
      ~ mean(.x, na.rm = TRUE),
      .before = 50,
      .after = 50
    )
  ) %>%
  ungroup() %>%
  ggplot() +
  geom_hline(yintercept = 1, col = "gray", lwd = 1.2, alpha = 0.6) +
  geom_line(
    aes(
      x = GEN / 1000,
      y = LOAD.IND_norm,
      col = interaction(GAMMA, EST, FST, VARG, sep = " ")
    ),
    alpha = 0.3
  ) +
  geom_line(
    aes(
      x = GEN / 1000,
      y = LOAD.IND_smooth,
      col = interaction(GAMMA, EST, FST, VARG, sep = " ")
    ),
    linewidth = 1.2
  ) +
  theme_classic() +
  labs(
    x = "Generations (thousands)",
    y = "Load, relative to to maximum possible load",
    col = " "
  )


df %>%
  #mutate(LOAD = 1-(1-LOAD.IND)*(1-LOAD.POP) ) %>% 
  mutate(LOAD = LOAD.IND ) %>% 
  filter(FST == 0.1) %>% 
  filter(GEN > -30000, VARG < 10) %>%
  group_by(VARG, EST, FST, GAMMA) %>%
  mutate(
    across(
      where(is.numeric) & !any_of("GEN"),
      ~ .x / mean(.x[GEN < 0], na.rm = TRUE),
      .names = "{.col}_norm"
    )
  ) %>%
  filter(GEN >= 0) %>%
  arrange(GEN, .by_group = TRUE) %>%
  mutate(
    LOAD_smooth = slide_dbl(
      LOAD_norm,
      ~ mean(.x, na.rm = TRUE),
      .before = 50,
      .after = 50
    )
  ) %>%
  ungroup() %>%
  ggplot() +
  #geom_hline(yintercept = 1, col = "gray", lwd = 1.2, alpha = 0.6) +
  geom_line(
    aes(
      x = GEN / 1000,
      y = LOAD_norm,
      col = interaction(GAMMA, EST, FST, VARG, sep = " ")
    ),
    alpha = 0.3
  ) +
  geom_line(
    aes(
      x = GEN / 1000,
      y = LOAD_smooth,
      col = interaction(GAMMA, EST, FST, VARG, sep = " ")
    ),
    linewidth = 1.2
  ) +
  theme_classic() +
  labs(
    x = "Generations (thousands)",
    y = "Avg. (expressed) load across individuals",
    col = " "
  )


df %>%
  mutate(LOAD = AVG.MUT ) %>% 
  filter(FST == 0.1) %>% 
  filter(GEN > -30000, VARG < 10) %>%
  group_by(VARG, EST, FST, GAMMA) %>%
  mutate(
    across(
      where(is.numeric) & !any_of("GEN"),
      ~ .x / mean(.x[GEN < 0], na.rm = TRUE),
      .names = "{.col}_norm"
    )
  ) %>%
  filter(GEN >= 0) %>%
  arrange(GEN, .by_group = TRUE) %>%
  mutate(
    LOAD_smooth = slide_dbl(
      LOAD_norm,
      ~ mean(.x, na.rm = TRUE),
      .before = 50,
      .after = 50
    )
  ) %>%
  ungroup() %>%
  ggplot() +
  #geom_hline(yintercept = 1, col = "gray", lwd = 1.2, alpha = 0.6) +
  geom_line(
    aes(
      x = GEN / 1000,
      y = LOAD_norm,
      col = interaction(GAMMA, EST, FST, VARG, sep = " ")
    ),
    alpha = 0.3
  ) +
  geom_line(
    aes(
      x = GEN / 1000,
      y = LOAD_smooth,
      col = interaction(GAMMA, EST, FST, VARG, sep = " ")
    ),
    linewidth = 1.2
  ) +
  theme_classic() +
  labs(
    x = "Generations (thousands)",
    y = "Avg. number of muts per individual, relative",
    col = " "
  )




df %>%
  mutate(variable = AVG.MUT ) %>% 
  filter(FST == 0.1, EST !=0.1) %>% 
  filter(GEN > -45000, VARG < 10) %>%
  group_by(VARG, EST, FST, GAMMA) %>%
  arrange(GEN, .by_group = TRUE) %>%
  mutate(
    variable_smooth = slide_dbl(
      variable,
      ~ mean(.x, na.rm = TRUE),
      .before = 50,
      .after = 50
    )
  ) %>%
  ungroup() %>%
  ggplot() +
  #geom_hline(yintercept = 1, col = "gray", lwd = 1.2, alpha = 0.6) +
  geom_vline(xintercept = 0, col = "darkgray", lty = "dashed") + 
  geom_line(
    aes(
      x = GEN,
      y = variable,
      col = interaction(GAMMA, EST, VARG, sep = ", ")
    ),
    alpha = 0.2,
    linewidth = 0.8
  ) +
  geom_line(
    aes(
      x = GEN,
      y = variable_smooth,
      col = interaction(GAMMA, EST, VARG, sep = ", ")
    ),
    linewidth = 1.5
  ) +
  theme_classic() +
  scale_y_log10() +
  scale_color_manual(
    values = my_colors
  ) + 
  labs(
    x = "Generations (thousands)",
    y = "Avg. number of muts per individual",
    col = " "
  )

ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig_AvgNumberMutations.svg", 
       width = 8, height = 3)



df %>%
  mutate(variable = LOAD.IND ) %>% 
  filter(FST == 0.1, EST !=0.1) %>% 
  filter(GEN > -45000, VARG < 10) %>%
  group_by(VARG, EST, FST, GAMMA) %>%
  arrange(GEN, .by_group = TRUE) %>%
  mutate(
    variable_smooth = slide_dbl(
      variable,
      ~ mean(.x, na.rm = TRUE),
      .before = 50,
      .after = 50
    )
  ) %>%
  ungroup() %>%
  ggplot() +
  #geom_hline(yintercept = 1, col = "gray", lwd = 1.2, alpha = 0.6) +
  geom_vline(xintercept = 0, col = "darkgray", lty = "dashed") + 
  geom_line(
    aes(
      x = GEN,
      y = variable,
      col = interaction(GAMMA, EST, VARG, sep = ", ")
    ),
    alpha = 0.2
  ) +
  geom_line(
    aes(
      x = GEN,
      y = variable_smooth,
      col = interaction(GAMMA, EST, VARG, sep = ", ")
    ),
    linewidth = 1.2
  ) +
  theme_classic() +
  scale_y_log10() +
  scale_color_manual(
    values = my_colors
  ) + 
  labs(
    x = "Generations (thousands)",
    y = "Avg. load per individual",
    col = " "
  )

ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig_AvgLoad.svg", 
       width = 8, height = 3)




df = read.csv("~/Downloads/PlotsForLoadBiallelic_0_indInfo_gamma=3.0_FST=0.1_EST=0.0_varg=1.0_Lloci=20_lbar=400.0_.txt",
              col.names = c("GEN", "SUBPOP", "Z", "LOAD", "LOAD.ABS"), sep = " ")

df %>% 
  slice_sample(prop = 0.1) %>% 
  ggplot(aes(x = GEN, y = Z, col = LOAD
  )) + 
  geom_vline(
    xintercept = 0, col = "black", lty = "dashed"
  ) +
  rasterize(
    geom_point(
    size = 0.4,
    alpha = 0.5,
    raster.dpi = 400,
    position = position_jitter(
      height = 0.2,  # vertical jitter
      seed = 123
    )),
    dpi = 400
  ) +
  scale_color_gradientn(
    colours = c("grey85", "grey55", "#B2182B", "#EF3B2C"),
    name = "Load", 
    limits = c(0, 1)
  ) +
  labs(
    x = "Generations",
    y = "Phenotype"
  ) + 
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )


ggsave("~/GeneticArchUnderDisruptiveSelection/figs/fig_OverhsootingCollapse.svg", 
       width = 8, height = 3)


my_colors <- c(
  "#B79F00",  # Golden yellow
  "#D55E00",  # Vermilion
  "#009E73",  # Bluish green
  "#0072B2",  # Sky blue
  "#0072B2",  # Dark blue
  "#0072B2"   # Reddish purple
)



df = read.csv("~/Downloads/mutations_t=210'000.tsv", sep = " ")
df %>% 
  group_by( floor(POS/50) ) %>% 
  summarise(
    GROUP.POS = mean(POS),
    FREQ = mean(FREQ),
    .groups = "drop"
  ) %>% 
  ggplot(aes(x = GROUP.POS, y = FREQ)) + 
  geom_rect(
    data = data.frame(GROUP.POS=1, FREQ=0),
    aes(xmin = 391, xmax = 1796, ymin=0, ymax=0.25),
    fill = "gray", col = "white"
  ) + 
  geom_line(linewidth = 1.0, col = "red") + 
  labs(
    x = "Position",
    y = "Freq"
  ) + ylim(c(0, 0.25)) +
  theme_classic() +
  theme(
    axis.title.x = element_blank(),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x  = element_blank()
  )

ggsave("~/GeneticArchUnderDisruptiveSelection/figs/freqsDel_t=210'000_overshooting.svg", 
       width = 2.5, height = 1.8)
