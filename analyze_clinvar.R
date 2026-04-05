rm(list = ls(all.names = TRUE))
gc(reset = TRUE)

library(tidyverse)
library(patchwork)
library(GenomicRanges)
library(IRanges)
library(S4Vectors)
library(rxtras)

# First alphagenome summary
ag_t <- 0.99
ag <- read_csv("data/clinvar_ag.csv")
sum(ag$is_ag_risky, na.rm = T)/nrow(ag)
sum(ag$is_ag_risky, na.rm = T)
sum(ag$alphagenome_SPLICE_SITES > ag_t)
sum(ag$alphagenome_SPLICE_SITE_USAGE > ag_t)
sum(ag$alphagenome_SPLICE_JUNCTIONS > ag_t, na.rm = T)

# CADD summary
snvs <- readRDS("data/clinvar_snps.rds")
snvs$is_ag_risky <- ag$is_ag_risky[match(snvs$ids, ag$ids)]
cadd <- data.frame(ids = snvs$ids,
                   cadd = snvs$CADD)
cadd <- cadd[!duplicated(cadd$ids), ]
sum(cadd$cadd > 15) / nrow(cadd)

snvs <- snvs[!duplicated(snvs$ids)]

# together risky
sum(snvs$CADD > 15 | snvs$is_ag_risky, na.rm = T) / length(snvs)
sum(snvs$dbSNP_priority == 1 & (snvs$CADD > 15 | snvs$is_ag_risky), na.rm = T) / length(snvs)
sum(snvs$dbSNP_priority %in% 1:2 & (snvs$CADD > 15 | snvs$is_ag_risky), na.rm = T) / length(snvs)

# guides
guides <- read_csv("data/clinvar_guides.csv")
g <- guides %>%
  group_by(variant_id) %>%
  summarise(guide_count = length(unique(with_pam)))
sum(g$guide_count > 0) / nrow(g)
median(g$guide_count)
max(g$guide_count)


# Case study

# 1. Convert GRanges to a standard data frame for easier dplyr manipulation
snvs$noncoding <- NULL
snvs$CDS <- NULL
snvs$dbSNP <- NULL
snvs_df <- as.data.frame(snvs)

# 2. Identify "Dangerous Loci" that also contain a "Golden Ticket" (safe dbSNP)
locus_summary <- snvs_df %>%
  group_by(variant_id) %>%
  summarise(
    total_snvs = n(),
    unsafe_snvs = sum(safety_tier >= 4, na.rm = TRUE),
    pct_unsafe = unsafe_snvs / total_snvs,
    # Does this locus have at least one perfectly safe dbSNP option?
    has_dbsnp_rescue = any(safety_tier == 1 & dbSNP_priority == 1, na.rm = TRUE)
  ) %>%
  filter(pct_unsafe > 0.40, has_dbsnp_rescue)

# 3. Drill down to specific Guides with the "Trap and Rescue" dynamic
guide_case_studies <- snvs_df %>%
  filter(variant_id %in% locus_summary$variant_id) %>%
  group_by(variant_id, guide_name) %>%
  summarise(
    # Are the PAM-disrupting SNVs (tier 1) dangerous?
    has_unsafe_pam = any(disruption_tier == 1 & safety_tier >= 4, na.rm = TRUE),

    # The Rescue: Is there a safe dbSNP in the seed region (tier 2 or 3)?
    has_dbsnp_seed_rescue = any(disruption_tier %in% c(2, 3) & safety_tier == 1, na.rm = TRUE),

    .groups = "drop"
  ) %>%
  filter(has_unsafe_pam & has_dbsnp_seed_rescue)

# 4. Extract the full SNV data for these specific, highly interesting guides
top_candidates <- snvs_df %>%
  semi_join(guide_case_studies, by = c("variant_id", "guide_name")) %>%
  arrange(variant_id, guide_name, disruption_tier, safety_tier) %>%
  select(
    variant_id, guide_name, position_in_guide,
    REF, ALT, disruption_tier, safety_tier,
    dbSNP_priority, CADD, is_ag_risky
  )

# View the top candidates to pick
head(top_candidates, 20)
