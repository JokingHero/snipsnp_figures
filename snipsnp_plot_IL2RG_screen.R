rm(list = ls(all.names = TRUE))
gc(reset = TRUE)

library(tidyverse)
library(rxtras)
library(ggpubr)

dt <- read.csv("data/data for figures - IL2RG guide screen.csv", dec = ",")
dt <- dt %>%
  pivot_longer(
    cols = starts_with("rep"),
    names_to = "replicate",
    values_to = "HDR_val"
  ) %>%
  filter(!is.na(HDR_val)) %>%
  mutate(
    snvs = SNPs.overlapping.PAM + SNPs.overlapping.guide,
    pam_status = ifelse(SNPs.overlapping.PAM > 0, "With PAM SNV", "No PAM SNVs"))

p <- ggplot(dt,
            aes(x = fct_reorder(Guide, HDR_val, .fun = mean),
                y = HDR_val, fill = factor(snvs))) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7,
               position = position_dodge(width = 0.8)) +
  geom_point(
    position = position_jitterdodge(),
    size = 1.5,
    alpha = 0.5,
    shape = 21,
    color = "black") +
  labs(x = "",
       y = "HDR %",
       fill = "Blocking SNVs",
       title = "IL2RG") +
  theme_science_palette(palette = "pastel") +
  theme(plot.title = element_text(hjust = 0.5, face = "italic"))
p
as.pngpdf("figures/IL2RG_screen", plot = p, width = 12, height = 7, scale = 0.5)


p_split <- ggplot(dt,
                  aes(x = fct_reorder(Guide, HDR_val, .fun = mean),
                      y = HDR_val,
                      fill = factor(snvs))) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7,
               position = position_dodge(width = 0.8)) +
  geom_point(
    position = position_jitterdodge(),
    size = 1.5,
    alpha = 0.5,
    shape = 21,
    color = "black") +
  facet_grid(~pam_status, scales = "free_x", space = "free_x") +
  labs(x = "",
       y = "HDR %",
       fill = "Blocking SNVs",
       title = "IL2RG") +
  theme_science_palette(palette = "pastel") +
  theme(plot.title = element_text(hjust = 0.5, face = "italic"))
p_split
as.pngpdf("figures/IL2RG_screen_split", plot = p_split, width = 12, height = 7, scale = 0.5)
