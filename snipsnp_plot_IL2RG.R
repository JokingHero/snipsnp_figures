rm(list = ls(all.names = TRUE))
gc(reset = TRUE)

library(tidyverse)
library(rxtras)
library(ggpubr)

dt <- read.csv("data/data for figures - IL2RG SNP experiment .csv", dec = ",")
dt$has_snps <- factor(
  dt$has_snps,
  levels = c("PAM site only", "PAM site + seed", "PAM site + seed + end"))
p <- ggplot(dt,
            aes(x = has_snps, y = HDR, fill = has_snps)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_point(
    position = position_jitter(),
    size = 1.5,
    alpha = 0.5,
    shape = 21,
    color = "black") +
  geom_pwc(
    method = "t.test",
    label = "p.signif",
    hide.ns = F,
    method.args = list(var.equal = TRUE),
    vjust = 0.1) +
  labs(x = "",
       y = "HDR %",
       fill = "",
       title = "IL2RG") +
  theme_science_palette(palette = "pastel") +
  theme(plot.title = element_text(hjust = 0.5, face = "italic"))
p
as.pngpdf("figures/IL2RG", plot = p, width = 10, height = 7, scale = 0.5)
