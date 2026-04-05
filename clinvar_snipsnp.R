rm(list = ls(all.names = TRUE))
gc(reset = T)

library(Biostrings)
library(GenomicFeatures)
library(GenomicRanges)
library(IRanges)
library(BSgenome.Hsapiens.UCSC.hg38)
library(VariantAnnotation)
library(tidyverse)
library(HDR.design.for.CRISPR)
library(BSgenome.Hsapiens.ENSEMBL.GRChg38.p14primaryassembly)

template_hr_arm_size = 30
annotation_path = "/mnt/chop_ssd/crispr/genomes/Homo_sapiens/Homo_sapiens.sqlite"
python_path = "/mnt/chop_ssd/crispr/alphagenome-env/bin/python"
ag_key = "secret"
snps_db = SNPlocs.Hsapiens.dbSNP155.GRCh38::SNPlocs.Hsapiens.dbSNP155.GRCh38
cadd_scores = GenomicScores::getGScores("cadd.v1.6.hg38")

# Settings
output_dir <- "/home/rocky/snipsnp"

# Initialize Resources
dir.create(output_dir, showWarnings = FALSE)
genomeHG <- BSgenome.Hsapiens.ENSEMBL.GRChg38.p14primaryassembly
txdb <- suppressWarnings(AnnotationDbi::loadDb(annotation_path))

clinvar_vcf_path = "/mnt/chop_ssd/crispr/clinvar.vcf.gz"
param <- ScanVcfParam(info = c("CLNSIG"), geno = NA)
clinvar <- readVcf(clinvar_vcf_path, param = param)
gr <- rowRanges(clinvar)
info_data <- info(clinvar)
is_pathogenic <- sapply(info_data$CLNSIG, function(x) {
  any(grepl("Pathogenic|Likely_pathogenic", x, ignore.case = TRUE)) &
    !any(grepl("Benign", x, ignore.case = TRUE))
})
print(sum(is_pathogenic))
gr <- gr[is_pathogenic, ]
seqlevelsStyle(gr) <- "UCSC"
gr <- keepSeqlevels(gr, seqlevelsInUse(gr), pruning.mode="coarse")
gr <- gr[width(gr) == 1 & lengths(gr$ALT) == 1 & lengths(gr$REF) == 1] # we only work on SNPs
gr$paramRangeID <- NULL
gr$QUAL <- NULL
gr$FILTER <- NULL
gr$ALT <- as.character(unlist(gr$ALT))
gr$REF <- as.character(gr$REF)
strand(gr) <- "+"
gr <- sort(gr)
gr <- gr[nchar(gr$REF) == 1 & nchar(gr$ALT) == 1]
set.seed(3)
gr <- sample(gr, 1000, replace = F)

# ==============================================================================
# PART 3: THE ANALYSIS ENGINE
# ==============================================================================
# This function replicates the logic of design_hdr but returns DATA FRAMES
# instead of writing files.

analyze_variant <- function(idx, var_gr) {
  # 1. Define the Problem
  # We want to REVERT a pathogenic mutation.
  # Genome (Target) = Has Mutation (ALT_on_genome = TRUE)
  # Template (Repair) = Has Reference (ALT_on_templates = FALSE)

  chrom_name <- as.character(seqnames(var_gr))
  pos_start  <- start(var_gr)
  ref_base   <- as.character(var_gr$REF)
  alt_base   <- as.character(unlist(var_gr$ALT)) # Unlist DNAStringSet

  # Return data containers
  res_guides <- data.frame()
  res_snps   <- data.frame()
  status     <- "Success"

  tryCatch({
    variants_genomic <- GRanges(
      seqnames = chrom_name,
      ranges = IRanges(pos_start, pos_start),
      strand = "+",
      REF = ref_base,
      ALT = alt_base)

    guides <- HDR.design.for.CRISPR:::get_guides_and_scores(
      variants_genomic = variants_genomic,
      design_name = paste0("var_", idx),
      cut_distance_max = 30,
      genome = genomeHG,
      ALT_on_genome = TRUE,
      score_efficiency = FALSE)

    if (length(guides) == 0) {
      return(list(status = "No_Guides", guides = NULL, snps = NULL))
    }

    # Save Guide Info
    res_guides <- as.data.frame(guides) %>%
      mutate(variant_id = paste0(
        chrom_name, ":", pos_start, "-", ref_base, ">", alt_base))

    # --- C. Prepare Template Context ---
    # We want the template to be the REFERENCE (Wild Type).
    # So ALT_on_templates = FALSE.
    # Therefore, we pass an EMPTY GRanges as the variants existing on the template.

    # 1. Define Edit Region (centered on variant)
    genomic_footprint_size <- 120 # Standard size
    variants_center_gr <- range(variants_genomic)
    edit_region <- resize(variants_center_gr, width = genomic_footprint_size, fix = "center")
    source_genomic_seq <- suppressWarnings(getSeq(genomeHG, edit_region))[[1]]

    aln <- pwalign::pairwiseAlignment(
      DNAStringSet(guides$with_pam), source_genomic_seq,
      type = "global-local",
      substitutionMatrix = pwalign::nucleotideSubstitutionMatrix(
        match = 1, mismatch = 0, baseOnly = F
      ),
      gapOpening = 0,
      gapExtension = -1
    )

    # --- Create a detailed map of potential SNP locations linked to specific guides ---
    guides_on_template <- GRanges("target_seq", ranges = ranges(subject(aln)))
    names(guides_on_template) <- rownames(guides)
    tiled_guides_on_template_list <- tile(guides_on_template, width = 1)
    position_in_footprint <- unlist(lapply(
      tiled_guides_on_template_list,
      function(gr) seq_along(gr)
    ))
    tiled_guides_on_template <- unlist(tiled_guides_on_template_list,
                                       use.names = FALSE
    )
    is_plus_strand <- guides$strand[
      match(names(tiled_guides_on_template), rownames(guides))
    ] == "+"

    # --- Protect homology arms from synonymous mutations ---
    active_region_on_template <- IRanges(
      start = template_hr_arm_size + 1,
      end = nchar(source_genomic_seq) - template_hr_arm_size
    )
    is_in_active_region <- overlapsAny(
      ranges(tiled_guides_on_template),
      active_region_on_template,
      type = "within"
    )
    tiled_guides_on_template <- tiled_guides_on_template[is_in_active_region]
    position_in_footprint <- position_in_footprint[is_in_active_region]
    is_plus_strand <- is_plus_strand[is_in_active_region]

    # TODO this is not necesairly stop, this might be that there are some
    # disabled guides! that are valid and we can output these
    if (length(tiled_guides_on_template) == 0) {
      stop("No potential SNP positions available within the active template region after excluding homology arms.")
    }

    position_in_guide <- integer(length(tiled_guides_on_template))
    position_in_guide[is_plus_strand] <- position_in_footprint[is_plus_strand]
    position_in_guide[!is_plus_strand] <- 20 - (position_in_footprint[!is_plus_strand] - 4)

    mcols(tiled_guides_on_template) <- NULL
    tiled_guides_on_template$guide_name <- names(tiled_guides_on_template)
    tiled_guides_on_template$position_in_guide <- position_in_guide

    # Map candidate SNP locations from template coordinates to genomic coordinates
    template_coord_map <-
      GRanges("target_seq", IRanges(1, nchar(source_genomic_seq)),
              source = "genomic", origin_id = "genomic",
              origin_start = 1, origin_end = nchar(source_genomic_seq)
      )

    names(tiled_guides_on_template) <- NULL
    candidate_snp_map <- HDR.design.for.CRISPR:::remap_target_to_genomic(
      target = tiled_guides_on_template,
      coordinate_map = template_coord_map,
      window_genomic = edit_region,
      variants_genomic = GRanges()
    )

    # variants_genomic_on_ts is empty because we are reverting to WT
    variants_on_ts <- GRanges()

    var_data <- HDR.design.for.CRISPR:::prepare_candidate_snps(
      candidate_snp_map = candidate_snp_map,
      annotation = annotation_path,
      txdb = txdb,
      genome = genomeHG,
      variants_genomic_on_ts = variants_on_ts,
      intron_bp = 6, exon_bp = 3,
      clinvar = clinvar_vcf_path,
      snps = snps_db,
      cadd = cadd_scores,
      alphagenome_key = ag_key,
      python_exec = python_path,
      alphagenome_context = "T-cell")

    if (length(var_data) > 0) {
      var_data <- HDR.design.for.CRISPR:::augment_var_data_with_scores(var_data, optimization_scheme = "balanced")
      var_data$variant_id = paste0(chrom_name, ":", pos_start, "-", ref_base, ">", alt_base)
    } else {
      status <- "Guides_Found_No_SNPs"
    }

    saveRDS(res_guides, file.path(output_dir, paste0(names(var_gr), "_df_guides.rds")))
    saveRDS(var_data, file.path(output_dir, paste0(names(var_gr), "_snps.rds")))
    return(status)

  }, error = function(e) {
    return(paste("Error:", e$message))
  })
}

# ==============================================================================
# PART 4: EXECUTION LOOP
# ==============================================================================
results_list <- list()
for (i in seq_along(gr)) {
  message(i)
  if (file.exists(file.path(output_dir, paste0(names(gr[i]), "_df_guides.rds")))) next
  if (file.exists(file.path(output_dir, paste0(names(gr[i]), "_snps.rds")))) next
  out <- analyze_variant(idx = i, var_gr = gr[i])

  results_list[[i]] <- data.frame(
    variant_id = names(gr[i]),
    status = out)
}

df_summary <- do.call(rbind, results_list)
saveRDS(list(summary=df_summary),
        file.path(output_dir, "clinvar_1k_data.rds"))
