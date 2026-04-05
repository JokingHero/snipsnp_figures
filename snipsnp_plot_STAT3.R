rm(list = ls(all.names = TRUE))
gc(reset = TRUE)

library(tidyverse)
library(rxtras)
library(ggpubr)

dt <- read.csv("data/data for figures - STAT3 guide screen.csv", dec = ",")
dt$has_snps <- factor(
  dt$has_snps, levels = c("no SNVs", "blocking SNVs"))
p <- ggplot(dt,
            aes(x = factor(Guide), y = HDR, fill = has_snps)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, position = position_dodge(width = 0.8)) +
  geom_point(
    position = position_jitterdodge(),
    size = 1.5,
    alpha = 0.5,
    shape = 21,
    color = "black") +
  geom_pwc(
    aes(group = has_snps),
    method = "t.test",
    label = "p.signif",
    hide.ns = TRUE,
    vjust = 0.5) +
  labs(x = "",
       y = "HDR %",
       fill = "",
       title = "STAT3") +
  theme_science_palette(palette = "pastel") +
  theme(plot.title = element_text(hjust = 0.5, face = "italic"))
p
as.pngpdf("figures/STAT3", plot = p, width = 8, height = 7, scale = 0.5)
