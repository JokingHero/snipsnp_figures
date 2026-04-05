rm(list = ls(all.names = TRUE))
gc(reset = TRUE)

library(tidyverse)
library(rxtras)
library(ggpubr)

dt <- read.csv("data/data for figures - ADA2 screen reordered.csv", dec = ",")
dt <- dt %>%
  mutate(snvs = factor(snvs),
         Guide = fct_reorder(Guide, HDR, .fun = mean))

global_stats <- compare_means(HDR ~ snvs, data = dt, method = "t.test")
global_lab <- paste0("Global comparison (All Guides): ",
                     paste(global_stats$group1, "vs", global_stats$group2,
                           ": p =", global_stats$p.format, collapse = "; "))


p <- ggplot(dt,
            aes(x = fct_reorder(Guide, HDR, .fun = mean), y = HDR, fill = factor(snvs))) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, position = position_dodge(width = 0.8)) +
  geom_point(
    position = position_jitterdodge(),
    size = 1.5,
    alpha = 0.5,
    shape = 21,
    color = "black") +
  geom_pwc(
    aes(group = snvs),
    method = "t.test",
    label = "p.signif",
    hide.ns = FALSE,
    vjust = 0.5,
    tip.length = 0.01,
    step.increase = 0.05) +
  labs(x = "",
       y = "HDR %",
       fill = "Blocking SNVs",
       title = "ADA2") +
  theme_science_palette(palette = "pastel") +
  theme(plot.title = element_text(hjust = 0.5, face = "italic"),
        axis.text.x = element_text(angle = 45, hjust = 1))
p
as.pngpdf("figures/ADA2_screen", plot = p, width = 8, height = 7, scale = 0.5)

p <- ggplot(dt, aes(x = snvs, y = HDR)) +
  stat_summary(
    aes(fill = Guide),
    fun = mean,
    geom = "bar",
    position = position_dodge(width = 0.9),
    color = "black",
    alpha = 0.7) +
  stat_summary(
    aes(group = Guide),
    fun.data = mean_se,
    geom = "errorbar",
    position = position_dodge(width = 0.9),
    width = 0.2,
    color = "black") +
  geom_point(
    aes(group = Guide, fill = Guide),
    position = position_jitterdodge(dodge.width = 0.8, jitter.width = 0.15),
    size = 3,
    alpha = 0.6,
    shape = 21,
    color = "black") +
  geom_pwc(
    method = "t.test",
    label = "p.signif",
    hide.ns = FALSE,
    vjust = 0.5) +
  labs(x = "Blocking SNVs count",
       y = "HDR %",
       fill = "Guide",
       title = "ADA2") +
  theme_science_palette(palette = "pastel") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "italic"))
p
as.pngpdf("figures/ADA2_screen_bars", plot = p, width = 8, height = 7, scale = 0.5)
