rm(list = ls(all.names = TRUE))
gc(reset = TRUE)

library(tidyverse)
library(rxtras)
library(ggpubr)

dt <- read.csv("data/data for figures - Helios old vs new .csv", dec = ",")
dt$Guide <- factor(dt$Guide, levels = c("CCN1", "NGG3"),
                   labels = c("sgRNA 1", "sgRNA 2"))
dta <- dt[dt$RT.direction == "same" & dt$Patient != "mock", ]
dta$has_snps <- factor(
  dta$Patient, levels = c("female", "male"),
  labels = c("manual SNVs", "blocking SNVs"))
p <- ggplot(dta,
            aes(x = factor(Guide), y = HDR, fill = has_snps)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7,
               position = position_dodge(width = 0.8)) +
  geom_point(
    position = position_jitterdodge(),
    size = 1.5,
    alpha = 0.5,
    shape = 21,
    color = "black") +
  scale_y_log10() +
  geom_pwc(
    aes(group = has_snps),
    method = "t.test",
    label = "p.signif",
    hide.ns = TRUE,
    vjust = 0.5) +
  labs(x = "",
       y = "HDR % (Log Scale)",
       fill = "",
       title = "IKZF2") +
  theme_science_palette(palette = "pastel") +
  theme(plot.title = element_text(hjust = 0.5, face = "italic"))
p
as.pngpdf("figures/IKZF2", plot = p, width = 8, height = 7, scale = 0.5)


dtb <- dt[dt$Patient != "female" & dt$Patient != "mock", ]
dta$has_snps <- factor(
  dta$Patient, levels = c("female", "male"), labels = c("no SNPs", "3 SNPs"))
p <- ggplot(dtb,
            aes(x = factor(Guide), y = HDR, fill = RT.direction)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, position = position_dodge(width = 0.8)) +
  geom_point(
    position = position_jitterdodge(),
    size = 1.5,
    alpha = 0.5,
    shape = 21,
    color = "black") +
  geom_pwc(
    aes(group = RT.direction),
    method = "t.test",
    label = "p.signif",
    hide.ns = TRUE,
    vjust = 0.5) +
  labs(x = "",
       y = "HDR %",
       fill = "RT direction",
       title = "IKZF2") +
  theme_science_palette(palette = "pastel") +
  theme(plot.title = element_text(hjust = 0.5, face = "italic"))
p
as.pngpdf("figures/IKZF2_rt_direction", plot = p, width = 8, height = 7, scale = 0.5)
