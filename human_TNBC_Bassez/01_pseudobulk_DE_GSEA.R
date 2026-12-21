## =============================================================================
## 03_pseudobulk_DE_GSEA.R
## Bassez TNBC cohort: pseudobulk DE (edgeR QL, paired by patient) + GO BP GSEA
## (clusterProfiler::gseGO) for all immune cells, each Idents_new6 population,
## and pooled CD8 / CD4 / T cells.
## Produces: Fig 1B (GSEA treeplot, all cells), Fig S1B (volcano, all cells),
##           Tables S3-S4 (DE tables, summary counts).
##
## Source file: "Final scripts for paper/Reanalyzing_TNBC_scRNA_PB_NB_GSEA_17.R",
## lines 1-1331 (lines 1332-2120 are 04_FigS4_T_myeloid_subsets.R).
## Run from the repository root.
##
## Input : results/bassez/TNBC_1.rds          (from 02, MISSING - README issue 1)
## Output: results/bassez/pseudobulk/
##
## Changes from the source file (README "Changes" section):
##   1. relative paths
##   2. cond_levels set back to c("Pre","On") (README issue 5)
##   3. min_samples 6 -> 10 and gsea_minSize 15 -> 5, the settings of the
##      run behind the 12.11 draft (README issue 6)
##   4. the expanders (E vs NE) block moved to the end and switched off by
##      default; in its old place it redirected sections 9-10 to a column
##      without the T-cell subsets (README issue 8)
## =============================================================================

## ----------------------------------------
## PSEUDOBULK DE (edgeR) + GO BP GSEA (gseGO)
## Runs using:
##   A) ALL CELLS together (ignores Idents_new6 completely; just paired patients + Pre/On)
##   B) Idents_new6 requested categories separately
##   C) Idents_new6 combined: CD8_all, CD4_all, Tcells_all (based on requested set)
##
## Summary CSV filename INCLUDES min_cpm + min_samples.
## ----------------------------------------

## ----------------------------------------
## 0. Libraries
## ----------------------------------------
library(Seurat)
library(edgeR)
library(dplyr)
library(Matrix)
library(stringr)
## GSEA / GO
library(clusterProfiler)
library(org.Hs.eg.db)

## Plots
library(ggplot2)
library(ggrepel)
library(enrichplot) # This is required for treeplot and dotplot
library(GOSemSim)   # Useful for pairwise_termsim if not automatically loaded

## ----------------------------------------
## 1. Parameters
## ----------------------------------------
setwd("C:/Users/stavnaky/ECM_Remodelling")
dir.create("results/bassez/pseudobulk", recursive = TRUE, showWarnings = FALSE)
tnbc_rds_path <- "C:/Users/stavnaky/Desktop/Chen Sharon/TNBC_1.rds"   # output of 02
tnbc <- readRDS(tnbc_rds_path)

#Filter only PRE/ only On/ both
out_dir <- "results/bassez/pseudobulk"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## Condition levels and contrast (On vs Pre)
## First level = reference. c("Pre","On") fits coefficient "conditionOn" = On - Pre,
## i.e. positive logFC / NES = higher on treatment (matches Tables S3/S9 and the
## "conditionOn" comment in run_DE_GSEA_for_levels). The source file had
## c("On","Pre"), which reverses every sign (README issue 5).
cond_levels <- c("Pre", "On")

## Expression filtering (CPM-based)
min_cpm     <- 0.5  # minimal CPM to consider "expressed"
min_samples <- 10  # gene must pass min_cpm in at least this many pseudobulk samples
                   # (source file had 6; 10 = Dec 2025 run and Nov 11 2026 Fig S4 run)
## GSEA parameters (for GO BP)
do_gsea      <- TRUE
gsea_minSize <- 5    # source file had 15; 5 = Dec 2025 / Nov 11 2026 runs
gsea_maxSize <- 500

## Run on ALL cells together?
run_mode_all_cells <- TRUE

## Expanders vs non-expanders analyses (not in the 12.11 draft). Off by default;
## see the block at the end of this script and README issue 8.
RUN_E_VS_NE <- FALSE

## Target column ONLY
target_group_col <- "Idents_new6"

## Requested categories in Idents_new6
requested_levels_raw <- c(
  "CD8_effector_memory",
  "Macrophages",
  "TH1_CD4",
  "CD4_effector_memory",
  "Activated_CD8",
  "B_plasma_cell",
  "B_memory",
  "Monocyte",
  "DC."
)

## ----------------------------------------
## Minimum size / pairing checks to avoid tiny categories crashing
## ----------------------------------------
min_cells_total           <- 80   # skip group if fewer than this many cells (after paired+timepoint filter)
min_patients_with_both    <- 3    # need at least this many patients with BOTH Pre+On within the group
min_pb_samples_total      <- 6    # need at least this many pseudobulk samples total (patient-condition)
min_pb_samples_per_cond   <- 3    # need at least this many pseudobulk samples in EACH condition

## Volcano params
fc_cutoff  <- 1
fdr_cutoff <- 0.05
topN_label <- 15

## Summary params
gsea_sig_thr <- 0.05
ecm_pattern  <- "(extracellular|collagen|ecm|matrix)"  # case-insensitive

## Helper: safe filename labels
sanitize_label <- function(x) {
  x <- as.character(x)
  x <- gsub("[^A-Za-z0-9._-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  if (nchar(x) == 0) x <- "NA"
  x
}
## Helper: shorten labels for dotplot/treeplot
shorten <- function(x, n = 30){
  ifelse(nchar(x) > n, paste0(substr(x, 1, n), "..."), x)
}
## helper: safe numeric for filenames (avoid dots/odd chars)
sanitize_num_for_fname <- function(x) {
  x <- as.character(x)
  x <- gsub("\\+", "", x)
  x <- gsub("[^0-9eE.-]+", "_", x)
  x <- gsub("\\.", "p", x)      # 0.5 -> 0p5
  x <- gsub("-", "m", x)        # -1  -> m1
  x <- gsub("_+", "_", x)
  x
}
min_cpm_tag     <- sanitize_num_for_fname(min_cpm)
min_samples_tag <- sanitize_num_for_fname(min_samples)

## ----------------------------------------
## 2. Find patients with both Pre & On (any cell type)
## ----------------------------------------
meta_all <- tnbc@meta.data
meta_all <- meta_all[meta_all$timepoint %in% cond_levels, , drop = FALSE]

tab_all <- table(meta_all$patient_id, meta_all$timepoint)
paired_patients <- rownames(tab_all)[
  rowSums(tab_all[, cond_levels, drop = FALSE] > 0) == length(cond_levels)
]
cat("Number of paired patients (any cell type):", length(paired_patients), "\n")
print(paired_patients)

## ----------------------------------------
## 3. Helper: GSEA wrapper
## ----------------------------------------
run_gseGO_from_stats <- function(stat_vec,
                                 minSize = 10,
                                 maxSize = 500) {
  stat_vec <- stat_vec[is.finite(stat_vec) & !is.na(stat_vec)]
  stat_vec <- stat_vec[!duplicated(names(stat_vec))]
  
  if (length(stat_vec) < minSize) {
    message("run_gseGO_from_stats: too few genes (", length(stat_vec), "), returning NULL.")
    return(NULL)
  }
  
  gene_ids <- names(stat_vec)
  prop_ens <- mean(grepl("^ENSG", gene_ids))
  fromType <- if (prop_ens > 0.5) "ENSEMBL" else "SYMBOL"
  message("GSEA (GO BP): detected ID type: ", fromType)
  
  id_map <- tryCatch(
    bitr(
      gene_ids,
      fromType = fromType,
      toType   = "ENTREZID",
      OrgDb    = org.Hs.eg.db
    ),
    error = function(e) {
      message("ID mapping failed: ", conditionMessage(e))
      return(NULL)
    }
  )
  
  if (is.null(id_map) || nrow(id_map) == 0) {
    message("No IDs could be mapped to ENTREZID, returning NULL.")
    return(NULL)
  }
  
  id_map <- id_map[!duplicated(id_map[[fromType]]), , drop = FALSE]
  
  stat_vec2 <- stat_vec[id_map[[fromType]]]
  names(stat_vec2) <- id_map$ENTREZID
  
  stat_vec2 <- stat_vec2[is.finite(stat_vec2)]
  stat_vec2 <- sort(stat_vec2, decreasing = TRUE)
  
  if (length(stat_vec2) < minSize) {
    message(
      "run_gseGO_from_stats: only ", length(stat_vec2),
      " mapped genes, fewer than minSize = ", minSize,
      ". Returning NULL."
    )
    return(NULL)
  }
  
  message("run_gseGO_from_stats: running gseGO with ", length(stat_vec2), " genes.")
  
  ego <- tryCatch(
    gseGO(
      geneList      = stat_vec2,
      OrgDb         = org.Hs.eg.db,
      keyType       = "ENTREZID",
      ont           = "BP",
      minGSSize     = minSize,
      maxGSSize     = maxSize,
      pAdjustMethod = "BH",
      verbose       = FALSE,
      pvalueCutoff  = 1
    ),
    error = function(e) {
      message("gseGO failed: ", conditionMessage(e))
      return(NULL)
    }
  )
  
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
    message("gseGO returned 0 enriched GO BP terms.")
    return(NULL)
  }
  
  ego
}

## ----------------------------------------
## 4. Global GSEA summary collector (MODIFIED)
## ----------------------------------------
gsea_summary_rows <- list()

add_gsea_summary_row <- function(label_prefix, group_col, group_label, group_levels,
                                 res_pb, ego_pb_df) {
  
  # 1. Count significant genes WITH FC cutoff
  sig_genes <- sum(
    res_pb$FDR < fdr_cutoff & abs(res_pb$logFC) >= fc_cutoff,
    na.rm = TRUE
  )
  
  # 2. Count significant genes IGNORING FC cutoff (Requested Change)
  sig_genes_ignore_fc <- sum(
    res_pb$FDR < fdr_cutoff,
    na.rm = TRUE
  )
  
  n_sig_path <- 0L
  n_ecm_path <- 0L
  if (!is.null(ego_pb_df) && nrow(ego_pb_df) > 0) {
    sig_paths <- ego_pb_df[ego_pb_df$p.adjust < gsea_sig_thr, , drop = FALSE]
    n_sig_path <- nrow(sig_paths)
    if (n_sig_path > 0) {
      n_ecm_path <- sum(
        grepl(ecm_pattern, sig_paths$Description, ignore.case = TRUE, perl = TRUE),
        na.rm = TRUE
      )
    }
  }
  
  data.frame(
    label_prefix = label_prefix,
    group_col = group_col,
    group_label = group_label,
    group_levels = paste(group_levels, collapse = ";"),
    min_cpm = min_cpm,
    min_samples = min_samples,
    n_sig_genes = sig_genes,              # With FC cutoff
    n_sig_genes_ignore_fc = sig_genes_ignore_fc, # Total significant regardless of FC
    n_sig_pathways = n_sig_path,
    n_sig_pathways_ecm = n_ecm_path,
    stringsAsFactors = FALSE
  )
}

## ----------------------------------------
## 5. Core function A: run DE+GSEA on ALL CELLS (ignores Idents_new6)
## ----------------------------------------
run_DE_GSEA_all_cells <- function(label_prefix = "All_cells") {
  
  label_prefix_safe <- sanitize_label(label_prefix)
  
  cat("\n===============================\n")
  cat("Running analysis for:", label_prefix, "(ALL cells; no Idents_new6 filtering)\n")
  cat("===============================\n")
  
  meta_all <- tnbc@meta.data
  
  ## paired patients + Pre/On only
  cells_keep <- rownames(meta_all)[
    meta_all$patient_id %in% paired_patients &
      meta_all$timepoint %in% cond_levels
  ]
  
  if (length(cells_keep) == 0) {
    cat("No cells after subsetting. Skipping.\n")
    return(invisible(NULL))
  }
  
  if (length(cells_keep) < min_cells_total) {
    cat("Skipping ", label_prefix, ": only ", length(cells_keep),
        " cells (< min_cells_total=", min_cells_total, ").\n", sep = "")
    return(invisible(NULL))
  }
  
  tnbc_sub <- subset(tnbc, cells = cells_keep)
  
  cat("Cells in subset:", ncol(tnbc_sub), "\n")
  print(table(tnbc_sub$patient_id, tnbc_sub$timepoint))
  
  tp_present <- sort(unique(as.character(na.omit(tnbc_sub$timepoint))))
  if (!all(cond_levels %in% tp_present)) {
    cat("Skipping ", label_prefix, ": subset does not contain both conditions (",
        paste(tp_present, collapse = ", "), ").\n", sep = "")
    return(invisible(NULL))
  }
  
  tnbc_sub$condition <- factor(tnbc_sub$timepoint, levels = cond_levels)
  
  ## Pseudobulk
  meta <- tnbc_sub@meta.data
  meta$sample <- paste(meta$patient_id, meta$condition, sep = "_")
  
  counts <- GetAssayData(tnbc_sub, slot = "counts", assay = DefaultAssay(tnbc_sub))
  meta <- meta[colnames(counts), , drop = FALSE]
  
  ## require pairing within this "group" (still all cells, but enforce both timepoints per patient)
  tab_in_cat <- table(meta$patient_id, meta$condition)
  patients_with_both <- rownames(tab_in_cat)[rowSums(tab_in_cat[, cond_levels, drop = FALSE] > 0) == 2]
  n_pat_both <- length(patients_with_both)
  
  if (n_pat_both < min_patients_with_both) {
    cat("Skipping ", label_prefix, ": only ", n_pat_both,
        " patients have BOTH conditions (< min_patients_with_both=", min_patients_with_both, ").\n", sep = "")
    return(invisible(NULL))
  }
  
  cells_keep2 <- rownames(meta)[meta$patient_id %in% patients_with_both]
  if (length(cells_keep2) < nrow(meta)) {
    tnbc_sub <- subset(tnbc_sub, cells = cells_keep2)
    meta <- tnbc_sub@meta.data
    meta$sample <- paste(meta$patient_id, tnbc_sub$condition, sep = "_")
    counts <- GetAssayData(tnbc_sub, slot = "counts", assay = DefaultAssay(tnbc_sub))
    meta <- meta[colnames(counts), , drop = FALSE]
  }
  
  sample_factor <- factor(meta$sample)
  M <- sparse.model.matrix(~ 0 + sample_factor)
  colnames(M) <- levels(sample_factor)
  
  pb_counts <- as.matrix(counts %*% M)
  
  pb_meta <- meta %>%
    dplyr::group_by(sample) %>%
    dplyr::summarise(
      patient_id = dplyr::first(patient_id),
      condition  = dplyr::first(condition),
      n_cells    = dplyr::n(),
      .groups    = "drop"
    )
  pb_meta <- pb_meta[match(colnames(pb_counts), pb_meta$sample), , drop = FALSE]
  
  cat("Pseudobulk samples (", label_prefix, "):\n", sep = "")
  print(pb_meta)
  
  n_pb_total <- nrow(pb_meta)
  n_pb_pre   <- sum(pb_meta$condition == cond_levels[1])
  n_pb_on    <- sum(pb_meta$condition == cond_levels[2])
  
  if (n_pb_total < min_pb_samples_total ||
      n_pb_pre  < min_pb_samples_per_cond ||
      n_pb_on   < min_pb_samples_per_cond) {
    cat("Skipping ", label_prefix, ": insufficient pseudobulk samples. ",
        "Total=", n_pb_total, " Pre=", n_pb_pre, " On=", n_pb_on, "\n", sep = "")
    return(invisible(NULL))
  }
  
  ## edgeR + filtering
  dge <- DGEList(counts = pb_counts, samples = pb_meta)
  dge <- calcNormFactors(dge)
  
  cpm_mat <- cpm(dge)
  keep <- rowSums(cpm_mat >= min_cpm) >= min_samples
  
  cat("Genes before filter:", nrow(dge), "\n")
  cat("Genes after  filter:", sum(keep), "\n")
  
  if (sum(keep) < 50) {
    cat("Too few genes passing filter for", label_prefix, "– skipping.\n")
    return(invisible(NULL))
  }
  
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  
  patient    <- factor(dge$samples$patient_id)
  condition <- factor(dge$samples$condition, levels = cond_levels)
  
  design <- model.matrix(~ patient + condition)
  
  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design)
  
  coef_name  <- paste0("condition", cond_levels[2])
  coef_index <- which(colnames(design) == coef_name)
  if (length(coef_index) != 1) {
    cat("Skipping ", label_prefix, ": could not find coefficient ", coef_name, " in design.\n", sep = "")
    return(invisible(NULL))
  }
  
  qlf <- glmQLFTest(fit, coef = coef_index)
  
  res_pb <- topTags(qlf, n = Inf)$table
  res_pb$gene <- rownames(res_pb)
  res_pb <- res_pb[order(res_pb$FDR, -abs(res_pb$logFC)), ]
  
  out_file_pb <- file.path(
    out_dir,
    paste0(
      "DEG_pseudobulk_",
      label_prefix_safe, "_",
      cond_levels[2], "_vs_", cond_levels[1],
      "_minCPM", min_cpm_tag, "_minSamples", min_samples_tag,
      ".csv"
    )
  )
  write.csv(res_pb, file = out_file_pb, row.names = FALSE)
  cat("Pseudobulk DE written to:", out_file_pb, "\n")
  
  ## Volcano
  volc_df <- res_pb
  volc_df$log2_FC    <- volc_df$logFC
  volc_df$negLog10P <- -log10(volc_df$PValue)
  
  volc_df$diffexpressed <- "NS"
  volc_df$diffexpressed[volc_df$log2_FC >=  fc_cutoff & volc_df$FDR < fdr_cutoff] <- "Up"
  volc_df$diffexpressed[volc_df$log2_FC <= -fc_cutoff & volc_df$FDR < fdr_cutoff] <- "Down"
  volc_df$diffexpressed <- factor(volc_df$diffexpressed, levels = c("NS","Up","Down"))
  
  volc_df$gene_label <- ""
  idx_top <- order(volc_df$FDR)[1:min(topN_label, nrow(volc_df))]
  volc_df$gene_label[idx_top] <- volc_df$gene[idx_top]
  
  p_volcano <- ggplot(volc_df,
                      aes(x = log2_FC, y = negLog10P, colour = diffexpressed)) +
    geom_point(alpha = 0.6, size = 1) +
    geom_vline(xintercept = c(-fc_cutoff, fc_cutoff), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    scale_color_manual(values = c("NS" = "black", "Up" = "red", "Down" = "blue")) +
    ggrepel::geom_text_repel(aes(label = gene_label),
                             max.overlaps = Inf,
                             size = 3,
                             box.padding = 0.3,
                             segment.color = "grey50") +
    theme_bw(base_size = 12) +
    labs(title  = paste0(label_prefix, " – On vs Pre (pseudobulk)"),
         x      = "log2 Fold Change (log2_FC)",
         y      = "-log10(P-value)",
         colour = "DE status")
  
  print(p_volcano)
  out_file_volcano <- file.path(out_dir, paste0("Volcano_", label_prefix_safe, "_On_vs_Pre"))
  ggsave(filename = paste0(out_file_volcano,".pdf"), plot = p_volcano, width = 6, height = 5)
  ggsave(filename = paste0(out_file_volcano,".png"), plot = p_volcano, width = 6, height = 5)
  
  ## ----------------------------------------
  ## UPDATED SECTION: GSEA + enrichplot (Dotplot & Treeplot)
  ## ----------------------------------------
  ego_pb_df <- NULL
  if (do_gsea && nrow(res_pb) > 0) {
    stats_pb <- res_pb$logFC
    names(stats_pb) <- res_pb$gene
    
    ego_pb <- run_gseGO_from_stats(stats_pb, minSize = gsea_minSize, maxSize = gsea_maxSize)
    
    if (!is.null(ego_pb)) {
      ego_pb_df <- as.data.frame(ego_pb)
      
      ## Save CSV
      out_file_gsea_pb <- file.path(
        out_dir,
        paste0(
          "GSEA_GO_BP_pseudobulk_",
          label_prefix_safe, "_",
          cond_levels[2], "_vs_", cond_levels[1],
          "_minGSSize", gsea_minSize,
          "_minCPM", min_cpm_tag, "_minSamples", min_samples_tag,
          ".csv"
        )
      )
      write.csv(ego_pb_df, file = out_file_gsea_pb, row.names = FALSE)
      
      ## ----------------------------------------
      ## PLOT: Standard Dotplot and Treeplot (Like the image)
      ## ----------------------------------------
      if (nrow(ego_pb_df) > 0) {
        #Shorten
        ego_pb@result$Description <- shorten(ego_pb@result$Description, 45)
        
        # 1. Standard Dotplot (standard enrichment viz)
        p_dot <- enrichplot::dotplot(ego_pb, showCategory = 30) + 
          ggtitle(paste0(label_prefix, " - GSEA Dotplot")) +
          theme(axis.text.y = element_text(size = 12))
        
        out_file_dot <- file.path(out_dir, paste0("GSEA_Dotplot_", label_prefix_safe))
        print(p_dot)
        ggsave(filename = paste0(out_file_dot,".pdf"), plot = p_dot, width = 9, height = 10)
        ggsave(filename = paste0(out_file_dot,".png"), plot = p_dot, width = 9, height = 10)
        
        # 2. Treeplot (Matches your image exactly)
        # We need to calculate term similarity first
        # wrapping in tryCatch because pairwise_termsim can fail if very few terms map or network issues
        tryCatch({
          ego_pb_sim <- enrichplot::pairwise_termsim(ego_pb)
          
          # Create the treeplot
          p_tree <- enrichplot::treeplot(
            ego_pb_sim,
            showCategory = 30,
            fontsize = 4,
            label_format = 30
          ) +
            ggtitle(paste0(label_prefix, " - GSEA Treeplot")) +
            theme(plot.margin = unit(c(10, 140, 10, 10), "pt"))
          
          # ---- FIX: Modify labels inside the built plot ----
          # Extract the data used by treeplot for text labels
          label_df <- dplyr::filter(p_tree$data, !is.na(label))
          
          # Apply shortening to those labels directly
          
          p_tree$data$label <- shorten(p_tree$data$label, 50)
          
          # Save
          out_file_tree <- file.path(out_dir, paste0("GSEA_Treeplot_", label_prefix_safe))
          print(p_tree)
          ggsave(filename = paste0(out_file_tree,".pdf"), plot = p_tree, width = 13, height = 7)
          ggsave(filename = paste0(out_file_tree,".png"), plot = p_tree, width = 13, height = 7)
          
        }, error = function(e) {
          message("Treeplot failed (likely too few terms or connection issue): ",
                  conditionMessage(e))
        })
      }
    }
  }
  
  gsea_summary_rows[[length(gsea_summary_rows) + 1]] <<- add_gsea_summary_row(
    label_prefix = label_prefix,
    group_col    = "ALL_CELLS",
    group_label  = label_prefix,
    group_levels = "ALL_CELLS",
    res_pb       = res_pb,
    ego_pb_df    = ego_pb_df
  )
  
  invisible(NULL)
}

## ----------------------------------------
## 6. Core function B: run DE+GSEA for a given set of Idents_new6 levels
## ----------------------------------------
run_DE_GSEA_for_levels <- function(group_col,
                                   group_levels,
                                   label_prefix) {
  
  group_levels <- unique(as.character(group_levels))
  label_prefix_safe <- sanitize_label(label_prefix)
  
  cat("\n===============================\n")
  cat("Running analysis for:", label_prefix, "\n")
  cat("Group col:", group_col, "\n")
  cat("Levels (n=", length(group_levels), "): ", paste(group_levels, collapse = ", "), "\n", sep = "")
  cat("===============================\n")
  
  meta_all <- tnbc@meta.data
  
  if (!group_col %in% colnames(meta_all)) {
    cat("Column", group_col, "not found in meta.data – skipping.\n")
    return(invisible(NULL))
  }
  
  ## ---- subset to paired patients + (Pre/On) + group_levels ----
  cells_keep <- rownames(meta_all)[
    meta_all$patient_id %in% paired_patients &
      meta_all$timepoint %in% cond_levels &
      meta_all[[group_col]] %in% group_levels
  ]
  
  if (length(cells_keep) == 0) {
    cat("No cells after subsetting. Skipping.\n")
    return(invisible(NULL))
  }
  
  if (length(cells_keep) < min_cells_total) {
    cat("Skipping ", label_prefix, ": only ", length(cells_keep),
        " cells (< min_cells_total=", min_cells_total, ").\n", sep = "")
    return(invisible(NULL))
  }
  
  tnbc_sub <- subset(tnbc, cells = cells_keep)
  
  cat("Cells in subset:", ncol(tnbc_sub), "\n")
  print(table(tnbc_sub$patient_id, tnbc_sub$timepoint))
  
  ## ---- require BOTH conditions present in this subset ----
  tp_present <- sort(unique(as.character(na.omit(tnbc_sub$timepoint))))
  if (!all(cond_levels %in% tp_present)) {
    cat("Skipping ", label_prefix, ": subset does not contain both conditions (",
        paste(tp_present, collapse = ", "), ").\n", sep = "")
    return(invisible(NULL))
  }
  
  tnbc_sub$condition <- factor(tnbc_sub$timepoint, levels = cond_levels)
  
  ## 5.2 Pseudobulk counts
  meta <- tnbc_sub@meta.data
  meta$sample <- paste(meta$patient_id, meta$condition, sep = "_")
  
  counts <- GetAssayData(tnbc_sub, slot = "counts", assay = DefaultAssay(tnbc_sub))
  meta <- meta[colnames(counts), , drop = FALSE]
  
  ## ---- require enough patients with BOTH conditions within this group ----
  tab_in_cat <- table(meta$patient_id, meta$condition)
  patients_with_both <- rownames(tab_in_cat)[rowSums(tab_in_cat[, cond_levels, drop = FALSE] > 0) == 2]
  n_pat_both <- length(patients_with_both)
  
  if (n_pat_both < min_patients_with_both) {
    cat("Skipping ", label_prefix, ": only ", n_pat_both,
        " patients have BOTH conditions within this group (< min_patients_with_both=",
        min_patients_with_both, ").\n", sep = "")
    return(invisible(NULL))
  }
  
  ## keep only those patients (ensures pairing inside the group)
  cells_keep2 <- rownames(meta)[meta$patient_id %in% patients_with_both]
  if (length(cells_keep2) < nrow(meta)) {
    tnbc_sub <- subset(tnbc_sub, cells = cells_keep2)
    meta <- tnbc_sub@meta.data
    meta$sample <- paste(meta$patient_id, tnbc_sub$condition, sep = "_")
    counts <- GetAssayData(tnbc_sub, slot = "counts", assay = DefaultAssay(tnbc_sub))
    meta <- meta[colnames(counts), , drop = FALSE]
  }
  
  if (ncol(tnbc_sub) < min_cells_total) {
    cat("Skipping ", label_prefix, ": after enforcing paired patients, only ",
        ncol(tnbc_sub), " cells remain (< min_cells_total=", min_cells_total, ").\n", sep = "")
    return(invisible(NULL))
  }
  
  sample_factor <- factor(meta$sample)
  M <- sparse.model.matrix(~ 0 + sample_factor)
  colnames(M) <- levels(sample_factor)
  
  pb_counts <- as.matrix(counts %*% M)
  
  pb_meta <- meta %>%
    dplyr::group_by(sample) %>%
    dplyr::summarise(
      patient_id = dplyr::first(patient_id),
      condition  = dplyr::first(condition),
      n_cells    = dplyr::n(),
      .groups    = "drop"
    )
  pb_meta <- pb_meta[match(colnames(pb_counts), pb_meta$sample), , drop = FALSE]
  
  cat("Pseudobulk samples (", label_prefix, "):\n", sep = "")
  print(pb_meta)
  
  ## ---- require enough pseudobulk samples overall and per condition ----
  n_pb_total <- nrow(pb_meta)
  n_pb_pre   <- sum(pb_meta$condition == cond_levels[1])
  n_pb_on    <- sum(pb_meta$condition == cond_levels[2])
  
  if (n_pb_total < min_pb_samples_total ||
      n_pb_pre  < min_pb_samples_per_cond ||
      n_pb_on   < min_pb_samples_per_cond) {
    cat("Skipping ", label_prefix, ": insufficient pseudobulk samples. ",
        "Total=", n_pb_total,
        " Pre=", n_pb_pre,
        " On=", n_pb_on,
        " (need total>=", min_pb_samples_total,
        ", each>=", min_pb_samples_per_cond, ").\n", sep = "")
    return(invisible(NULL))
  }
  
  ## 5.3 edgeR setup and filtering
  dge <- DGEList(counts = pb_counts, samples = pb_meta)
  dge <- calcNormFactors(dge)
  
  cpm_mat <- cpm(dge)
  keep <- rowSums(cpm_mat >= min_cpm) >= min_samples
  
  cat("Genes before filter:", nrow(dge), "\n")
  cat("Genes after  filter:", sum(keep), "\n")
  
  if (sum(keep) < 50) {
    cat("Too few genes passing filter for", label_prefix, "– skipping.\n")
    return(invisible(NULL))
  }
  
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  
  ## 5.4 edgeR design (paired: patient as blocking factor)
  patient    <- factor(dge$samples$patient_id)
  condition <- factor(dge$samples$condition, levels = cond_levels)
  
  if (nlevels(condition) < 2) {
    cat("Skipping ", label_prefix, ": condition has <2 levels after filtering.\n", sep = "")
    return(invisible(NULL))
  }
  if (nlevels(patient) < 2) {
    cat("Skipping ", label_prefix, ": patient has <2 levels after filtering.\n", sep = "")
    return(invisible(NULL))
  }
  
  design <- model.matrix(~ patient + condition)
  
  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design)
  
  coef_name  <- paste0("condition", cond_levels[2])   # "conditionOn"
  coef_index <- which(colnames(design) == coef_name)
  
  if (length(coef_index) != 1) {
    cat("Skipping ", label_prefix, ": could not find coefficient ", coef_name, " in design.\n", sep = "")
    return(invisible(NULL))
  }
  
  qlf <- glmQLFTest(fit, coef = coef_index)
  
  ## 5.5 edgeR DE results
  res_pb <- topTags(qlf, n = Inf)$table
  res_pb$gene <- rownames(res_pb)
  res_pb <- res_pb[order(res_pb$FDR, -abs(res_pb$logFC)), ]
  
  cat("Pseudobulk DE genes table dimensions (", label_prefix, "): ",
      paste(dim(res_pb), collapse = " x "), "\n", sep = "")
  
  ## save DE table
  out_file_pb <- file.path(
    out_dir,
    paste0(
      "DEG_pseudobulk_",
      label_prefix_safe, "_",
      cond_levels[2], "_vs_", cond_levels[1],
      "_minCPM", min_cpm_tag, "_minSamples", min_samples_tag,
      ".csv"
    )
  )
  write.csv(res_pb, file = out_file_pb, row.names = FALSE)
  cat("Pseudobulk DE written to:", out_file_pb, "\n")
  
  ## Volcano
  volc_df <- res_pb
  volc_df$log2_FC    <- volc_df$logFC
  volc_df$negLog10P <- -log10(volc_df$PValue)
  
  volc_df$diffexpressed <- "NS"
  volc_df$diffexpressed[volc_df$log2_FC >=  fc_cutoff & volc_df$FDR < fdr_cutoff] <- "Up"
  volc_df$diffexpressed[volc_df$log2_FC <= -fc_cutoff & volc_df$FDR < fdr_cutoff] <- "Down"
  volc_df$diffexpressed <- factor(volc_df$diffexpressed, levels = c("NS","Up","Down"))
  
  volc_df$gene_label <- ""
  idx_top <- order(volc_df$FDR)[1:min(topN_label, nrow(volc_df))]
  volc_df$gene_label[idx_top] <- volc_df$gene[idx_top]
  
  p_volcano <- ggplot(volc_df,
                      aes(x = log2_FC, y = negLog10P, colour = diffexpressed)) +
    geom_point(alpha = 0.6, size = 1) +
    geom_vline(xintercept = c(-fc_cutoff, fc_cutoff), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    scale_color_manual(values = c("NS" = "black", "Up" = "red", "Down" = "blue")) +
    ggrepel::geom_text_repel(aes(label = gene_label),
                             max.overlaps = Inf,
                             size = 3,
                             box.padding = 0.3,
                             segment.color = "grey50") +
    theme_bw(base_size = 12) +
    labs(title  = paste0(label_prefix, " – On vs Pre (pseudobulk)"),
         x      = "log2 Fold Change (log2_FC)",
         y      = "-log10(P-value)",
         colour = "DE status")
  
  print(p_volcano)
  out_file_volcano <- file.path(out_dir, paste0("Volcano_", label_prefix_safe, "_On_vs_Pre"))
  ggsave(filename = paste0(out_file_volcano,".pdf"), plot = p_volcano, width = 6, height = 5)
  ggsave(filename = paste0(out_file_volcano,".png"), plot = p_volcano, width = 6, height = 5)
  
  ## ----------------------------------------
  ## UPDATED SECTION: GSEA + enrichplot (Dotplot & Treeplot)
  ## ----------------------------------------
  ego_pb_df <- NULL
  if (do_gsea && nrow(res_pb) > 0) {
    stats_pb <- res_pb$logFC
    names(stats_pb) <- res_pb$gene
    
    ego_pb <- run_gseGO_from_stats(stats_pb, minSize = gsea_minSize, maxSize = gsea_maxSize)
    
    if (!is.null(ego_pb)) {
      ego_pb_df <- as.data.frame(ego_pb)
      
      out_file_gsea_pb <- file.path(
        out_dir,
        paste0(
          "GSEA_GO_BP_pseudobulk_",
          label_prefix_safe, "_",
          cond_levels[2], "_vs_", cond_levels[1],
          "_minGSSize", gsea_minSize,
          "_minCPM", min_cpm_tag, "_minSamples", min_samples_tag,
          ".csv"
        )
      )
      write.csv(ego_pb_df, file = out_file_gsea_pb, row.names = FALSE)
      
      ## ----------------------------------------
      ## PLOT: Standard Dotplot and Treeplot (Like the image)
      ## ----------------------------------------
      if (nrow(ego_pb_df) > 0) {
        #Shorten
        ego_pb@result$Description <- shorten(ego_pb@result$Description, 45)
        
        # 1. Standard Dotplot
        p_dot <- enrichplot::dotplot(ego_pb, showCategory = 30) + 
          ggtitle(paste0(label_prefix, " - GSEA Dotplot")) +
          theme(axis.text.y = element_text(size = 12))
        
        out_file_dot <- file.path(out_dir, paste0("GSEA_Dotplot_", label_prefix_safe))
        print(p_dot)
        ggsave(filename = paste0(out_file_dot,".pdf"), plot = p_dot, width = 9, height = 10)
        ggsave(filename = paste0(out_file_dot,".png"), plot = p_dot, width = 9, height = 10)
        
        # 2. Treeplot (Matches your image exactly)
        tryCatch({
          ego_pb_sim <- enrichplot::pairwise_termsim(ego_pb)
          
          # Create the treeplot
          p_tree <- enrichplot::treeplot(
            ego_pb_sim,
            showCategory = 30,
            fontsize = 4,
            label_format = 30
          ) +
            ggtitle(paste0(label_prefix, " - GSEA Treeplot")) +
            theme(plot.margin = unit(c(10, 140, 10, 10), "pt"))
          
          # ---- FIX: Modify labels inside the built plot ----
          # Extract the data used by treeplot for text labels
          label_df <- dplyr::filter(p_tree$data, !is.na(label))
          
          # Apply shortening to those labels directly
          
          p_tree$data$label <- shorten(p_tree$data$label, 50)
          
          # Save
          out_file_tree <- file.path(out_dir, paste0("GSEA_Treeplot_", label_prefix_safe))
          print(p_tree)
          ggsave(filename = paste0(out_file_tree,".pdf"), plot = p_tree, width = 13, height = 7)
          ggsave(filename = paste0(out_file_tree,".png"), plot = p_tree, width = 13, height = 7)
          
        }, error = function(e) {
          message("Treeplot failed (likely too few terms or connection issue): ",
                  conditionMessage(e))
        })
      }
    }
  }
  
  gsea_summary_rows[[length(gsea_summary_rows) + 1]] <<- add_gsea_summary_row(
    label_prefix = label_prefix,
    group_col    = group_col,
    group_label  = label_prefix,
    group_levels = group_levels,
    res_pb       = res_pb,
    ego_pb_df    = ego_pb_df
  )
  
  invisible(NULL)
}
run_DE_GSEA_E_vs_NE <- function(
    mode,               # "Pre" or "On"
    celltype,           # e.g. "CD8_effector_memory"
    group_col,          # usually "expansion"
    group_level,        # vector c("E", "NE")
    label_prefix        # prefix for output files
) {
  cat("\n=====================================\n")
  cat("Running E vs NE for:", celltype, "at", mode, "\n")
  cat("=====================================\n")
  
  meta <- tnbc@meta.data
  
  # -------------------------------
  # 1. Subset to requested mode & celltype
  # -------------------------------
  cells_keep <- rownames(meta)[
    meta$timepoint == mode &
      meta[[target_group_col]] == celltype &
      meta[[group_col]] %in% group_level
  ]
  
  if (length(cells_keep) < min_cells_total) {
    cat("Skipping", celltype, "in", mode,
        "– only", length(cells_keep), "cells (< min_cells_total).\n")
    return(NULL)
  }
  
  tnbc_sub <- subset(tnbc, cells = cells_keep)
  
  # -------------------------------
  # 2. Pseudobulk per patient
  # -------------------------------
  meta_sub <- tnbc_sub@meta.data
  meta_sub$sample <- paste0(meta_sub$patient_id)
  
  counts <- GetAssayData(tnbc_sub, slot = "counts")
  meta_sub <- meta_sub[colnames(counts), , drop = FALSE]
  
  # ensure at least min groups
  if (length(unique(meta_sub[[group_col]])) < 2) {
    cat("Only one group present for", celltype, mode, "— skipping.\n")
    return(NULL)
  }
  
  # remove groups with < min_pb_samples_per_cond
  tab_pat <- table(meta_sub[[group_col]])
  if (any(tab_pat < min_pb_samples_per_cond)) {
    cat("Not enough samples per group — skipping.\n")
    return(NULL)
  }
  
  # pseudobulk
  sample_factor <- factor(meta_sub$sample)
  M <- sparse.model.matrix(~ 0 + sample_factor)
  colnames(M) <- levels(sample_factor)
  pb_counts <- as.matrix(counts %*% M)
  
  pb_meta <- meta_sub %>%
    group_by(sample) %>%
    summarise(
      patient_id = dplyr::first(patient_id),
      group      = dplyr::first(.data[[group_col]]),
      n_cells    = dplyr::n(),
      .groups    = "drop"
    )
  
  pb_meta <- pb_meta[match(colnames(pb_counts), pb_meta$sample), ]
  
  # -------------------------------
  # 3. edgeR DE: E vs NE
  # -------------------------------
  dge <- DGEList(counts = pb_counts, samples = pb_meta)
  dge <- calcNormFactors(dge)
  
  # CPM filter
  keep <- rowSums(cpm(dge) >= min_cpm) >= min_samples
  if (sum(keep) < 50) {
    cat("Too few genes after filtering — skipping.\n")
    return(NULL)
  }
  
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  
  group_factor <- factor(dge$samples$group, levels = group_level)
  design <- model.matrix(~ group_factor)
  
  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design)
  qlf <- glmQLFTest(fit, coef = 2)   # group_factorNE vs group_factorE
  
  res <- topTags(qlf, n = Inf)$table
  res$gene <- rownames(res)
  
  # -------------------------------
  # 4. Write DE results
  # -------------------------------
  label <- sanitize_label(paste(label_prefix, celltype, mode, "E_vs_NE", sep = "_"))
  out_file <- file.path(out_dir, paste0("DEG_", label, ".csv"))
  write.csv(res, out_file, row.names = FALSE)
  
  cat("DE results saved to:", out_file, "\n")
  
  # -------------------------------
  # 5. Volcano
  # -------------------------------
  volc <- res
  volc$log2_FC <- volc$logFC
  volc$negLog10P <- -log10(volc$PValue)
  volc$diffexpressed <- "NS"
  volc$diffexpressed[volc$log2_FC >= fc_cutoff & volc$FDR < fdr_cutoff] <- "Up"
  volc$diffexpressed[volc$log2_FC <= -fc_cutoff & volc$FDR < fdr_cutoff] <- "Down"
  
  idx_top <- order(volc$FDR)[1:min(topN_label, nrow(volc))]
  volc$gene_label <- ""
  volc$gene_label[idx_top] <- volc$gene[idx_top]
  
  p_volcano <- ggplot(volc,
                      aes(x = log2_FC, y = negLog10P, color = diffexpressed)) +
    geom_point(alpha = 0.6, size = 1) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    ggrepel::geom_text_repel(aes(label = gene_label)) +
    theme_bw() +
    labs(title = paste0(celltype, " – ", mode, " (E vs NE)"))
  
  ggsave(file.path(out_dir, paste0("Volcano_", label, ".png")),
         p_volcano, width = 6, height = 5)
  
  # -------------------------------
  # 6. GSEA
  # -------------------------------
  if (do_gsea) {
    stats <- res$logFC
    names(stats) <- res$gene
    
    ego <- run_gseGO_from_stats(stats,
                                minSize = gsea_minSize,
                                maxSize = gsea_maxSize)
    
    if (!is.null(ego)) {
      ego_df <- as.data.frame(ego)
      write.csv(ego_df,
                file.path(out_dir, paste0("GSEA_", label, ".csv")),
                row.names = FALSE)
      
      # dotplot
      try({
        p_dot <- dotplot(ego, showCategory = 20) +
          ggtitle(paste0("GSEA GO BP: ", celltype, " – ", mode, " (E vs NE)"))
        ggsave(file.path(out_dir, paste0("GSEA_dotplot_", label, ".png")),
               p_dot, width = 7, height = 6)
      }, silent = TRUE)
    }
  }
  
  return(res)
}
#====== Pre vs On in E vs NE populations ========
run_DE_GSEA_Pre_vs_On <- function(
    celltype,              # e.g., "T_cells"
    expansion_group,       # "E" or "NE"
    celltype_col = "Idents_new6_collapsed",
    label_prefix = "Pre_vs_On"
) {
  cat("\n=====================================\n")
  cat("Running Pre vs On for:", celltype, "in", expansion_group, "\n")
  cat("=====================================\n")
  
  meta <- tnbc@meta.data
  
  # -------------------------------
  # 1. Subset to requested celltype & expansion group
  # -------------------------------
  cells_keep <- rownames(meta)[
    meta[[celltype_col]] == celltype &
      meta$expansion == expansion_group &
      meta$timepoint %in% c("Pre", "On")
  ]
  
  if (length(cells_keep) < min_cells_total) {
    cat("Skipping", celltype, expansion_group,
        "– only", length(cells_keep), "cells (< min_cells_total).\n")
    return(NULL)
  }
  
  tnbc_sub <- subset(tnbc, cells = cells_keep)
  
  # -------------------------------
  # 2. Pseudobulk per patient
  # -------------------------------
  meta_sub <- tnbc_sub@meta.data
  meta_sub$sample <- paste(meta_sub$patient_id, meta_sub$timepoint, sep = "_")
  
  counts <- GetAssayData(tnbc_sub, layer = "counts")  # use layer= for Seurat v5
  meta_sub <- meta_sub[colnames(counts), , drop = FALSE]
  
  # ensure both timepoints are present
  if (length(unique(meta_sub$timepoint)) < 2) {
    cat("Only one timepoint present — skipping.\n")
    return(NULL)
  }
  
  # remove groups with < min_pb_samples_per_cond
  tab_pat <- table(meta_sub$timepoint)
  if (any(tab_pat < min_pb_samples_per_cond)) {
    cat("Not enough patients per timepoint — skipping.\n")
    return(NULL)
  }
  
  # pseudobulk
  sample_factor <- factor(meta_sub$sample)
  M <- sparse.model.matrix(~ 0 + sample_factor)
  colnames(M) <- levels(sample_factor)
  pb_counts <- as.matrix(counts %*% M)
  
  pb_meta <- meta_sub %>%
    group_by(sample) %>%
    summarise(
      patient_id = dplyr::first(patient_id),
      timepoint  = dplyr::first(timepoint),
      n_cells    = dplyr::n(),
      .groups    = "drop"
    )
  
  pb_meta <- pb_meta[match(colnames(pb_counts), pb_meta$sample), ]
  
  # -------------------------------
  # 3. edgeR DE: Pre vs On
  # -------------------------------
  dge <- DGEList(counts = pb_counts, samples = pb_meta)
  dge <- calcNormFactors(dge)
  
  keep <- rowSums(cpm(dge) >= min_cpm) >= min_samples
  if (sum(keep) < 50) {
    cat("Too few genes after filtering — skipping.\n")
    return(NULL)
  }
  
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  
  group_factor <- factor(dge$samples$timepoint, levels = c("Pre", "On"))
  design <- model.matrix(~ group_factor)
  
  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design)
  qlf <- glmQLFTest(fit, coef = 2)   # On vs Pre
  
  res <- topTags(qlf, n = Inf)$table
  res$gene <- rownames(res)
  
  # -------------------------------
  # 4. Save results + volcano
  # -------------------------------
  label <- sanitize_label(paste(label_prefix, expansion_group, celltype, sep = "_"))
  
  write.csv(res, file.path(out_dir, paste0("DEG_", label, ".csv")), row.names = FALSE)
  
  volc <- res
  volc$log2_FC <- volc$logFC
  volc$negLog10P <- -log10(volc$PValue)
  volc$diffexpressed <- "NS"
  volc$diffexpressed[volc$log2_FC >=  fc_cutoff & volc$FDR < fdr_cutoff] <- "Up"
  volc$diffexpressed[volc$log2_FC <= -fc_cutoff & volc$FDR < fdr_cutoff] <- "Down"
  volc$diffexpressed <- factor(volc$diffexpressed, levels = c("NS", "Up", "Down"))
  
  volc$gene_label <- ""
  idx_top <- order(volc$FDR)[1:min(topN_label, nrow(volc))]
  volc$gene_label[idx_top] <- volc$gene[idx_top]
  
  p_volcano <- ggplot(volc,
                      aes(x = log2_FC, y = negLog10P, colour = diffexpressed)) +
    geom_point(alpha = 0.6, size = 1) +
    geom_vline(xintercept = c(-fc_cutoff, fc_cutoff), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    scale_color_manual(values = c("NS"="black","Up"="red","Down"="blue")) +
    ggrepel::geom_text_repel(aes(label = gene_label),
                             max.overlaps = Inf, size = 3, box.padding = 0.3,
                             segment.color = "grey50") +
    theme_bw(base_size = 12) +
    labs(title = paste0(celltype, " – ", expansion_group, " (Pre vs On)"),
         x = "log2 Fold Change", y = "-log10(P-value)", colour="DE status")
  
  ggsave(file.path(out_dir, paste0("Volcano_", label, ".png")), p_volcano,
         width = 6, height = 5)
  ggsave(file.path(out_dir, paste0("Volcano_", label, ".pdf")), p_volcano,
         width = 6, height = 5)
  
  # -------------------------------
  # 5. GSEA
  # -------------------------------
  if (do_gsea) {
    stats <- res$logFC
    names(stats) <- res$gene
    
    ego <- run_gseGO_from_stats(stats,
                                minSize = gsea_minSize,
                                maxSize = gsea_maxSize)
    
    if (!is.null(ego)) {
      ego_df <- as.data.frame(ego)
      write.csv(ego_df,
                file.path(out_dir, paste0("GSEA_", label, ".csv")),
                row.names = FALSE)
      # Dotplot like in other functions
      ego@result$Description <- shorten(ego@result$Description, 45)
      p_dot <- dotplot(ego, showCategory=20) +
        ggtitle(paste0("GSEA GO BP: ", celltype, " – ", expansion_group, " (Pre vs On)"))
      ggsave(file.path(out_dir, paste0("GSEA_dotplot_", label, ".png")), p_dot,
             width=7, height=6)
    }
    
  }
  
  return(res)
}


## ----------------------------------------
## 7. Determine which requested levels actually exist
## ----------------------------------------
meta_all <- tnbc@meta.data

if (!target_group_col %in% colnames(meta_all)) {
  stop("ERROR: target_group_col = '", target_group_col, "' not found in tnbc@meta.data")
}

## handle "DC." vs "DC" robustly
requested_levels <- unique(c(
  requested_levels_raw,
  sub("\\.$", "", requested_levels_raw)
))

existing_levels_all <- sort(unique(na.omit(as.character(meta_all[[target_group_col]]))))
existing_requested_levels <- requested_levels[requested_levels %in% existing_levels_all]

missing_levels <- setdiff(requested_levels_raw, existing_levels_all)
if (length(missing_levels) > 0) {
  cat("\nWARNING: These requested Idents_new6 levels were NOT found in the data:\n")
  print(missing_levels)
  cat("Continuing with the levels that exist.\n\n")
}

cat("Target column:", target_group_col, "\n")
cat("Existing requested levels (n=", length(existing_requested_levels), "):\n", sep = "")
print(existing_requested_levels)

## ----------------------------------------
## 8. Run ALL CELLS together
## ----------------------------------------
if (isTRUE(run_mode_all_cells)) {
  run_DE_GSEA_all_cells(label_prefix = "All_cells")
}

## ----------------------------------------
## 9. Run each requested category separately
## ----------------------------------------
for (lvl in existing_requested_levels) {
  run_DE_GSEA_for_levels(
    group_col    = target_group_col,
    group_levels = lvl,
    label_prefix = paste0(target_group_col, "_", lvl)
  )
}

## ----------------------------------------
## 10. Run combined groups: CD8_all, CD4_all, Tcells_all
## ----------------------------------------
cd8_levels <- existing_requested_levels[grepl("CD8", existing_requested_levels, ignore.case = FALSE)]
cd4_levels <- existing_requested_levels[grepl("CD4", existing_requested_levels, ignore.case = FALSE)]

if ("TH1_CD4" %in% existing_requested_levels && !"TH1_CD4" %in% cd4_levels) {
  cd4_levels <- unique(c(cd4_levels, "TH1_CD4"))
}

tcell_levels <- sort(unique(c(cd8_levels, cd4_levels)))

if (length(tcell_levels) > 0) {
  run_DE_GSEA_for_levels(
    group_col    = target_group_col,
    group_levels = tcell_levels,
    label_prefix = paste0(target_group_col, "_Tcells_all")
  )
} else {
  cat("No T-cell levels found among requested levels; skipping Tcells_all.\n")
}

if (length(cd8_levels) > 0) {
  run_DE_GSEA_for_levels(
    group_col    = target_group_col,
    group_levels = cd8_levels,
    label_prefix = paste0(target_group_col, "_CD8_all")
  )
} else {
  cat("No CD8 levels found among requested levels; skipping CD8_all.\n")
}

if (length(cd4_levels) > 0) {
  run_DE_GSEA_for_levels(
    group_col    = target_group_col,
    group_levels = cd4_levels,
    label_prefix = paste0(target_group_col, "_CD4_all")
  )
} else {
  cat("No CD4 levels found among requested levels; skipping CD4_all.\n")
}

## ----------------------------------------
## 11. Write GSEA summary table (one row per run)  [FILENAME INCLUDES min_cpm + min_samples]
## ----------------------------------------
gsea_summary_tbl <- dplyr::bind_rows(gsea_summary_rows)

if (!is.null(gsea_summary_tbl) && nrow(gsea_summary_tbl) > 0) {
  
  out_sum <- file.path(
    out_dir,
    paste0(
      "GSEA_DE_summary_", target_group_col, "_On_vs_Pre_",
      "minCPM", min_cpm_tag, "_minSamples", min_samples_tag,
      ".csv"
    )
  )
  
  write.csv(gsea_summary_tbl, out_sum, row.names = FALSE)
    cat("\nWrote GSEA/DE summary table to:", out_sum, "\n")
  print(gsea_summary_tbl[order(-gsea_summary_tbl$n_sig_pathways, -gsea_summary_tbl$n_sig_genes), ])
  
} else {
  cat("\nNo GSEA/DE summary rows collected.\n")
}

## ----------------------------------------
## 12. OPTIONAL: expanders (E) vs non-expanders (NE)   [README issue 8]
##     Moved here from between sections 8 and 9. In that position it set
##     target_group_col <- "Idents_new6_collapsed", so sections 9-10 then looked
##     for the T-cell subsets in a column that no longer contains them and
##     skipped them. Not part of the 12.11 draft; off by default.
##     Rows these runs add to gsea_summary_rows are NOT in the section-11 file.
## ----------------------------------------
if (isTRUE(RUN_E_VS_NE)) {
  target_group_col_main <- target_group_col
  idents_main <- Idents(tnbc)

#Run each requested category separately- but with E vs NE

tnbc$Idents_new6_collapsed <- tnbc$Idents_new6
levels(tnbc$Idents_new6_collapsed) <- c(levels(tnbc$Idents_new6_collapsed), "T_cells")

tcell_types <- c(
  "CD4_effector_memory",
  "TH1_CD4",
  "CD8_effector_memory",
  "Activated_CD8"
)

tnbc$Idents_new6_collapsed[tnbc$Idents_new6 %in% tcell_types] <- "T_cells"

tnbc$Idents_new6_collapsed <- factor(tnbc$Idents_new6_collapsed)

Idents(tnbc) <- "Idents_new6_collapsed"


target_group_col <- "Idents_new6_collapsed"

celltypes <- unique(tnbc$Idents_new6_collapsed)
for (mode in c("On", "Pre")) {
  for (celltype in celltypes) {
    run_DE_GSEA_E_vs_NE(
      mode       = mode,
      celltype   = celltype,
      group_col  = "expansion",
      group_level = c("E", "NE"),
      label_prefix = paste0("E_vs_NE_", mode)
    )
  }
}

#Run On vs Pre but with E or NE only each time

celltypes <- unique(tnbc$Idents_new6_collapsed)

for (exp_group in c("E", "NE")) {
  for (celltype in celltypes) {
    run_DE_GSEA_Pre_vs_On(celltype, exp_group)
  }
}

  target_group_col <- target_group_col_main
  Idents(tnbc) <- idents_main
}
