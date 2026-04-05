rm(list = ls(all.names = TRUE))
gc(reset = TRUE)

library(tidyverse)
library(rxtras)
library(ggpubr)

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================
# colClasses = "character" ensures "T" is read as text, not TRUE
raw_data <- read.csv("data/20230125_ADA2_barcoding.csv",
                     colClasses = "character")

# Clean numeric columns
raw_data <- raw_data %>%
  mutate(
    HDR.reads = as.numeric(HDR.reads),
    SNPs = as.numeric(SNPs))

# ==============================================================================
# 2. DETERMINE CONSENSUS SEQUENCE (THE NEW LOGIC)
# ==============================================================================

# First, make the data long so we can analyze columns
long_data <- raw_data %>%
  pivot_longer(
    cols = -c(RT.sequence, HDR.reads, SNPs),
    names_to = "Position",
    values_to = "Base"
  )

# Calculate the most frequent base (Mode) for each position
# This becomes our new "Reference"
consensus_ref <- long_data %>%
  group_by(Position, Base) %>%
  summarise(Frequency = n(), .groups = "drop_last") %>%
  filter(Frequency == max(Frequency)) %>% # Keep only the most common base
  slice(1) %>% # In case of a perfect tie, take the first one
  select(Position, Ref_Base = Base)

print("--- Calculated Consensus (Backbone) ---")
print(head(consensus_ref))

tidy_data <- long_data %>%
  left_join(consensus_ref, by = "Position") %>%
  mutate(
    Pos_Numeric = suppressWarnings(as.numeric(str_remove(Position, "^X"))),
    Region = case_when(
      Position == "N"    ~ "PAM_N",
      is.na(Pos_Numeric) ~ "PAM_GG",
      Pos_Numeric <= 5   ~ "Seed",
      Pos_Numeric <= 12  ~ "Mid",
      Pos_Numeric <= 20  ~ "End",
      TRUE               ~ "Other"
    ),
    Is_Mismatch = (Base != Ref_Base) & (Position != "N")
  )

# ==============================================================================
# 4. TEMPLATE LEVEL SUMMARY
# ==============================================================================

# Collapse data back to 1 row per Template to classify the whole sequence
template_summary <- tidy_data %>%
  group_by(RT.sequence, HDR.reads) %>%
  summarise(
    # Count total mutations (excluding N)
    Total_Mutations = sum(Is_Mismatch),

    # Check if PAM (GG) is mutated relative to the consensus
    PAM_Status = ifelse(any(Region == "PAM_GG" & Is_Mismatch == TRUE),
                        "PAM Mutated",
                        "PAM Intact"),
    .groups = "drop"
  )

# ==============================================================================
# 5. AGGREGATE FOR PLOTTING
# ==============================================================================

# Group by Mutation Count + PAM Status -> Sum Reads
plot_data <- template_summary %>%
  group_by(PAM_Status, Total_Mutations) %>%
  summarise(
    Total_Reads = sum(HDR.reads),
    Template_Count = n(),
    .groups = "drop"
  )

# ==============================================================================
# 6. VISUALIZATION
# ==============================================================================

p <- ggplot(template_summary[template_summary$Total_Mutations < 4, ],
       aes(x = factor(Total_Mutations), y = HDR.reads, fill = PAM_Status)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, position = position_dodge(width = 0.8)) +
  geom_point(
    position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8),
    size = 1.5,
    alpha = 0.5,
    shape = 21,
    color = "black") +
  scale_y_log10(labels = scales::comma) +
  labs(x = "Blocking SNVs count",
       y = "HDR Reads (Log Scale)",
       fill = "",
       title = "ADA2") +
  theme_science_palette(palette = "pastel") +
  geom_pwc(
    aes(group = Total_Mutations),
    method = "t.test",
    label = "p.signif",
    hide.ns = F,
    vjust = 0.1) +
  theme(plot.title = element_text(hjust = 0.5, face = "italic"))
p
as.pngpdf("figures/ADA2", plot = p, width = 8, height = 7, scale = 0.5)
