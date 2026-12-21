## =============================================================================
## 04_FigS4_T_myeloid_subsets.R
## Bassez TNBC cohort: T-cell subsets and pooled T cells, de novo myeloid
## subclustering, paired subset-abundance test, subset-level DE/GSEA, Fig S4
## panels and supplementary tables.
##
## Source file: "Final scripts for paper/Reanalyzing_TNBC_scRNA_PB_NB_GSEA_17.R",
## lines 1332-2120.
## Run from the repository root, AFTER 03 in the same R session (it reuses
## 03's objects and functions; if they are missing, 03 is sourced first).
##
## Output: results/bassez/pseudobulk/FigS4_addendum/
##
## Changes from the source file (README issue 9):
##   - auto-source of 03 when its objects are missing
##   - SHOW_AS_ON_VS_PRE now follows cond_levels instead of being fixed to TRUE,
##     and the NES axis label is always "On - Pre". The panel reads the same as
##     before; only the stored sign changed, because 03 now fits On - Pre.
## =============================================================================

if (!exists("run_DE_GSEA_for_levels") || !exists("tnbc")) {
  message("03 objects not found in this session - sourcing 03_pseudobulk_DE_GSEA.R")
  source("human_TNBC_Bassez/03_pseudobulk_DE_GSEA.R")
}

###############################################################################
# FIGURE S4 ADDENDUM  (complete, revised)
#
# Source AFTER your December script, in the same session. It does not modify
# your code, parameters or functions. It calls your run_DE_GSEA_for_levels()
# for every new contrast, so all DE and GSEA output comes from your pipeline
# with whatever settings are current in your session.
#
# DIRECTION: written when 03 used cond_levels = c("On","Pre") (stored NES =
# Pre - On). 03 now uses c("Pre","On") (stored NES = On - Pre).
# SHOW_AS_ON_VS_PRE is derived from cond_levels below, so the figure always
# displays On - Pre.
#
# Adds:
#   1. per-T-subset and pooled-T contrasts on Idents_new6
#      (your section 9 passes Idents_new6 level names with group_col set to
#       Idents_new6_collapsed, where those levels no longer exist, so those runs
#       match zero cells and skip. This calls the same function with the column
#       the levels actually live in. Your code is untouched.)
#   2. de novo myeloid subclustering, written to a NEW metadata column, then the
#      same function run per myeloid subset
#   3. a paired subset-abundance test
#   4. Figure S4, revised against the figure review
#   5. supplementary tables
#
# The dry-run diagnostic is NOT included here: it overwrites `ecm` and
# redefines several globals. Keep it in its own file and run it separately.
#
# Outputs go to <out_dir>/FigS4_addendum.
###############################################################################

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork); library(stringr); library(scales)
})
ADD_USE_HARMONY <- TRUE
if (ADD_USE_HARMONY && requireNamespace("harmony", quietly = TRUE))
  suppressPackageStartupMessages(library(harmony)) else ADD_USE_HARMONY <- FALSE
HAS_GGH4X <- requireNamespace("ggh4x", quietly = TRUE)
if (!HAS_GGH4X) message("install.packages('ggh4x') to colour the E/F facet strips ",
                        "by subset; falling back to plain strips.")
set.seed(1234)

## ---- guard ----------------------------------------------------------------
need_obj <- c("tnbc", "paired_patients", "out_dir", "cond_levels",
              "min_cpm", "min_samples", "gsea_minSize")
need_fun <- c("run_DE_GSEA_for_levels", "sanitize_label", "sanitize_num_for_fname")
miss <- c(need_obj[!vapply(need_obj, exists, logical(1))],
          need_fun[!vapply(need_fun, exists, logical(1))])
if (length(miss))
  stop("Run your December script first in this session. Missing: ",
       paste(miss, collapse = ", "))

ADD_DIR <- file.path(out_dir, "FigS4_addendum")
dir.create(ADD_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- addendum parameters --------------------------------------------------
T_LEVELS   <- c("CD4_effector_memory", "TH1_CD4", "CD8_effector_memory", "Activated_CD8")
MY_LEVELS  <- c("Macrophages", "Monocyte", "DC")
MY_COL     <- "Idents_myeloid"
RES_MY     <- 0.5
NPC        <- 30
ABUND_MIN_CELLS <- 20
ABUND_MIN_FRAC  <- 0.01

## negate NES for display only when the stored NES is Pre - On
SHOW_AS_ON_VS_PRE <- identical(cond_levels, c("On", "Pre"))
COLLAPSE_NESTED   <- FALSE   # TRUE collapses the three nested ECM terms to one row
SPLIT_FIGURE      <- FALSE    # two supplementary figures instead of one tall page
FIG_W_MM          <- 170
BASE_SIZE         <- 7
CROP_Q            <- c(0.002, 0.998)

ECM_TERMS <- c("extracellular matrix organization","extracellular structure organization",
               "external encapsulating structure organization","collagen fibril organization",
               "collagen metabolic process","extracellular matrix assembly",
               "elastic fiber assembly","basement membrane organization","basement membrane assembly",
               "supramolecular fiber organization")
NESTED <- ECM_TERMS[1:3]

min_cpm_tag_add     <- sanitize_num_for_fname(min_cpm)
min_samples_tag_add <- sanitize_num_for_fname(min_samples)

de_path   <- function(lbl) file.path(out_dir, paste0(
  "DEG_pseudobulk_", sanitize_label(lbl), "_", cond_levels[2], "_vs_", cond_levels[1],
  "_minCPM", min_cpm_tag_add, "_minSamples", min_samples_tag_add, ".csv"))
gsea_path <- function(lbl) file.path(out_dir, paste0(
  "GSEA_GO_BP_pseudobulk_", sanitize_label(lbl), "_", cond_levels[2], "_vs_", cond_levels[1],
  "_minGSSize", gsea_minSize, "_minCPM", min_cpm_tag_add,
  "_minSamples", min_samples_tag_add, ".csv"))

message("\n################ FIGURE S4 ADDENDUM ################")
message("settings in this session: min_cpm = ", min_cpm, ", min_samples = ", min_samples,
        ", gsea_minSize = ", gsea_minSize)
message("contrast: ", cond_levels[2], " - ", cond_levels[1],
        if (identical(cond_levels, c("Pre", "On")))
          " (positive logFC/NES = higher on treatment)" else
          " (positive logFC/NES = higher at baseline = depleted on treatment)")

## =====================================================================
## 1. T SUBSETS AND POOLED T, VIA YOUR FUNCTION ON Idents_new6
## =====================================================================

present_T <- intersect(T_LEVELS, unique(as.character(tnbc$Idents_new6)))
message("\n--- T subsets in Idents_new6: ", paste(present_T, collapse = ", "))

T_LABELS <- character(0)
for (lvl in present_T) {
  lbl <- paste0("Idents_new6_", lvl)
  T_LABELS <- c(T_LABELS, lbl)
  if (file.exists(gsea_path(lbl))) { message("[skip, already written] ", lbl); next }
  run_DE_GSEA_for_levels(group_col = "Idents_new6", group_levels = lvl, label_prefix = lbl)
}
lbl_T_all <- "Idents_new6_AllTcells"
if (!file.exists(gsea_path(lbl_T_all)))
  run_DE_GSEA_for_levels(group_col = "Idents_new6", group_levels = present_T,
                         label_prefix = lbl_T_all)

## =====================================================================
## 2. DE NOVO MYELOID SUBCLUSTERING -> NEW COLUMN -> YOUR FUNCTION
## =====================================================================

my_cells <- colnames(tnbc)[as.character(tnbc$Idents_new6) %in% MY_LEVELS]
message("\n--- myeloid cells (", paste(MY_LEVELS, collapse = "+"), "): ", length(my_cells))

my_cache <- file.path(ADD_DIR, "myeloid_subclustered.rds")
if (file.exists(my_cache)) { Mysub <- readRDS(my_cache); message("myeloid: cache hit") } else {
  Mysub <- subset(tnbc, cells = my_cells)
  Mysub <- NormalizeData(Mysub, verbose = FALSE)
  Mysub <- FindVariableFeatures(Mysub, nfeatures = 2000, verbose = FALSE)
  VariableFeatures(Mysub) <- grep("^MT-|^RP[SL]|^HB[ABDGQZ]", VariableFeatures(Mysub),
                                  value = TRUE, invert = TRUE)
  Mysub <- ScaleData(Mysub, verbose = FALSE)
  Mysub <- RunPCA(Mysub, npcs = NPC, verbose = FALSE)
  red <- "pca"
  if (ADD_USE_HARMONY) {
    Mysub <- RunHarmony(Mysub, group.by.vars = "patient_id", dims.use = 1:NPC, verbose = FALSE)
    red <- "harmony"
  }
  Mysub <- FindNeighbors(Mysub, reduction = red, dims = 1:NPC, verbose = FALSE)
  Mysub <- FindClusters(Mysub, resolution = RES_MY, verbose = FALSE)
  Mysub <- RunUMAP(Mysub, reduction = red, dims = 1:NPC,
                   reduction.name = "umap_My", verbose = FALSE)
  saveRDS(Mysub, my_cache)
}
message("myeloid clusters: ", nlevels(Idents(Mysub)))
print(table(Idents(Mysub), Mysub$Idents_new6))

markers_My_score <- list(
  Mono_classical    = c("FCN1","S100A8","S100A9","VCAN","CD14","LYZ"),
  Mono_nonclassical = c("FCGR3A","MS4A7","CDKN1C","LST1"),
  Macro_C1Q         = c("C1QA","C1QB","C1QC","APOE","TREM2","SELENOP"),
  Macro_SPP1        = c("SPP1","FN1","MMP9","CCL18","MARCO"),
  Macro_ISG         = c("ISG15","IFIT1","IFIT3","CXCL10","CXCL9","GBP1"),
  cDC1              = c("CLEC9A","XCR1","BATF3","IDO1","CADM1"),
  cDC2              = c("CD1C","FCER1A","CLEC10A","CD1E"),
  DC_LAMP3          = c("LAMP3","CCR7","CCL19","CCL22","FSCN1"),
  My_proliferating  = c("MKI67","TOP2A","STMN1","UBE2C"),
  pDC               = c("LILRA4","GZMB","IRF7","JCHAIN"))

ml <- lapply(markers_My_score, function(g) intersect(g, rownames(Mysub)))
ml <- ml[lengths(ml) >= 3]
Mysub <- AddModuleScore(Mysub, features = ml, name = "ADDMS_", seed = 1234)
sc <- paste0("ADDMS_", seq_along(ml))
colnames(Mysub@meta.data)[match(sc, colnames(Mysub@meta.data))] <- names(ml)
mat <- Mysub@meta.data %>% dplyr::select(dplyr::all_of(names(ml))) %>%
  dplyr::mutate(cl = as.character(Idents(Mysub))) %>% dplyr::group_by(cl) %>%
  dplyr::summarise(dplyr::across(dplyr::everything(), mean), .groups = "drop")
m <- as.data.frame(mat[, -1]); rownames(m) <- mat$cl
mz <- as.data.frame(scale(m))
auto <- colnames(mz)[apply(mz, 1, which.max)]; names(auto) <- rownames(mz)
write.csv(cbind(cluster = rownames(mz), round(mz, 3), auto_label = auto),
          file.path(ADD_DIR, "TableS4d_myeloid_annotation_scores.csv"), row.names = FALSE)
message("\nprovisional myeloid labels:")
print(data.frame(cluster = names(auto), label = unname(auto)), row.names = FALSE)

## ---- edit if a label is wrong, then re-source; NULL accepts the above ------
MANUAL_MY <- NULL
labm <- auto; if (!is.null(MANUAL_MY)) labm[names(MANUAL_MY)] <- MANUAL_MY
Mysub$subset <- factor(unname(labm[as.character(Idents(Mysub))]))
Idents(Mysub) <- "subset"

mk_My <- FindAllMarkers(Mysub, only.pos = TRUE, min.pct = 0.25,
                        logfc.threshold = 0.25, verbose = FALSE)
write.csv(mk_My, file.path(ADD_DIR, "TableS4e_myeloid_cluster_markers.csv"), row.names = FALSE)

tnbc@meta.data[[MY_COL]] <- NA_character_
tnbc@meta.data[colnames(Mysub), MY_COL] <- as.character(Mysub$subset)
message("\nwrote new metadata column '", MY_COL, "'; cells labelled: ",
        sum(!is.na(tnbc@meta.data[[MY_COL]])))

MY_SUBSETS <- levels(Mysub$subset)
MY_LABELS <- character(0)
for (lvl in MY_SUBSETS) {
  lbl <- paste0("Myeloid_", lvl)
  MY_LABELS <- c(MY_LABELS, lbl)
  if (file.exists(gsea_path(lbl))) { message("[skip, already written] ", lbl); next }
  run_DE_GSEA_for_levels(group_col = MY_COL, group_levels = lvl, label_prefix = lbl)
}
lbl_My_all <- "Myeloid_AllMyeloid"
if (!file.exists(gsea_path(lbl_My_all)))
  run_DE_GSEA_for_levels(group_col = MY_COL, group_levels = MY_SUBSETS,
                         label_prefix = lbl_My_all)

## =====================================================================
## 3. PAIRED SUBSET ABUNDANCE TEST
## =====================================================================

abundance_test <- function(label_vec, cells, compartment) {
  md <- data.frame(patient = tnbc@meta.data[cells, "patient_id"],
                   timepoint = factor(as.character(tnbc@meta.data[cells, "timepoint"]),
                                      levels = c("Pre","On")),
                   subset = label_vec, stringsAsFactors = FALSE) %>%
    dplyr::filter(patient %in% paired_patients, !is.na(subset))
  counts <- md %>% dplyr::count(patient, timepoint, subset, name = "n_cells")
  tot    <- md %>% dplyr::count(patient, timepoint, name = "n_total")
  ok <- tot %>% dplyr::group_by(patient) %>%
    dplyr::summarise(k = all(n_total >= ABUND_MIN_CELLS) & dplyr::n() == 2, .groups = "drop") %>%
    dplyr::filter(k) %>% dplyr::pull(patient)
  if (length(setdiff(paired_patients, ok)))
    message("[", compartment, "] patients dropped from abundance test (<",
            ABUND_MIN_CELLS, " cells): ", paste(setdiff(paired_patients, ok), collapse = ", "))
  props <- tidyr::expand_grid(patient = ok,
                              timepoint = factor(c("Pre","On"), levels = c("Pre","On")),
                              subset = sort(unique(md$subset))) %>%
    dplyr::left_join(counts, by = c("patient","timepoint","subset")) %>%
    dplyr::left_join(tot,    by = c("patient","timepoint")) %>%
    dplyr::mutate(n_cells = tidyr::replace_na(n_cells, 0), prop = n_cells / n_total)
  keep <- props %>% dplyr::group_by(subset) %>%
    dplyr::summarise(mx = max(prop), .groups = "drop") %>%
    dplyr::filter(mx >= ABUND_MIN_FRAC) %>% dplyr::pull(subset)
  props <- dplyr::filter(props, subset %in% keep)
  res <- props %>% dplyr::select(patient, timepoint, subset, prop) %>%
    tidyr::pivot_wider(names_from = timepoint, values_from = prop) %>%
    dplyr::group_by(subset) %>%
    dplyr::summarise(n_patients = sum(!is.na(Pre) & !is.na(On)),
                     median_pre = median(Pre, na.rm = TRUE), median_on = median(On, na.rm = TRUE),
                     median_delta = median(On - Pre, na.rm = TRUE),
                     p_value = tryCatch(wilcox.test(Pre, On, paired = TRUE, exact = FALSE)$p.value,
                                        error = function(e) NA_real_), .groups = "drop") %>%
    dplyr::mutate(compartment = compartment, q_value = p.adjust(p_value, method = "BH"),
                  direction = ifelse(median_delta > 0, "up on-treatment", "down on-treatment")) %>%
    dplyr::arrange(p_value)
  attr(res, "p_floor") <- 2 / (2^max(res$n_patients, na.rm = TRUE))
  list(res = res, props = props)
}

t_cells_all <- colnames(tnbc)[as.character(tnbc$Idents_new6) %in% present_T]
aT  <- abundance_test(as.character(tnbc@meta.data[t_cells_all, "Idents_new6"]),
                      t_cells_all, "T cells")
aMy <- abundance_test(as.character(tnbc@meta.data[colnames(Mysub), MY_COL]),
                      colnames(Mysub), "Myeloid cells")
tab_ab <- dplyr::bind_rows(aT$res, aMy$res)
write.csv(tab_ab, file.path(ADD_DIR, "TableS4b_subset_abundance.csv"), row.names = FALSE)
message("\n== subset abundance, pre vs on ==")
print(as.data.frame(tab_ab %>% dplyr::mutate(dplyr::across(where(is.numeric), ~signif(.x, 3)))))
message("minimum attainable paired p at n=", max(tab_ab$n_patients), ": ",
        signif(attr(aT$res, "p_floor"), 3))

## =====================================================================
## 4. COLLECT GSEA OUTPUT FOR PANEL G
## =====================================================================

collect <- function(labels, display, compartment) {
  out <- list()
  for (i in seq_along(labels)) {
    p <- gsea_path(labels[i])
    if (!file.exists(p)) {
      message("[missing GSEA] ", labels[i], " -- skipped by your filters"); next }
    d <- read.csv(p, stringsAsFactors = FALSE)
    if (!nrow(d)) next
    d$subset <- display[i]; d$compartment <- compartment; d$label <- labels[i]
    out[[labels[i]]] <- d
  }
  dplyr::bind_rows(out)
}
gsea_T  <- collect(c(lbl_T_all, T_LABELS), c("All T cells", present_T), "T cells")
gsea_My <- collect(c(lbl_My_all, MY_LABELS), c("All myeloid cells", MY_SUBSETS), "Myeloid cells")
gsea_all <- dplyr::bind_rows(gsea_T, gsea_My)
write.csv(gsea_all, file.path(ADD_DIR, "TableS4c_GSEA_all_contrasts.csv"), row.names = FALSE)
message("\nGSEA rows collected: ", nrow(gsea_all), " across ",
        dplyr::n_distinct(gsea_all$subset), " contrasts")

npat <- sapply(c(lbl_T_all, T_LABELS, lbl_My_all, MY_LABELS), function(l) {
  cells <- if (grepl("AllTcells", l)) t_cells_all else
    if (grepl("AllMyeloid", l)) colnames(Mysub) else
      if (grepl("^Idents_new6_", l))
        colnames(tnbc)[as.character(tnbc$Idents_new6) == sub("^Idents_new6_", "", l)] else
          colnames(tnbc)[which(tnbc@meta.data[[MY_COL]] == sub("^Myeloid_", "", l))]
  if (!length(cells)) return(0L)
  md <- tnbc@meta.data[cells, , drop = FALSE]
  md <- md[md$patient_id %in% paired_patients, , drop = FALSE]
  if (!nrow(md)) return(0L)
  tb <- table(md$patient_id, as.character(md$timepoint))
  tb <- tb[, intersect(c("Pre","On"), colnames(tb)), drop = FALSE]
  if (ncol(tb) < 2) return(0L)
  sum(rowSums(tb > 0) == 2)
})
disp_map <- setNames(c("All T cells", present_T, "All myeloid cells", MY_SUBSETS),
                     c(lbl_T_all, T_LABELS, lbl_My_all, MY_LABELS))
npat_df <- data.frame(subset = unname(disp_map[names(npat)]),
                      n_patients = as.integer(npat), stringsAsFactors = FALSE)
message("\npaired patients per contrast:"); print(npat_df, row.names = FALSE)

## ecm stays raw; everything display-related happens in section 5
ecm <- gsea_all %>% dplyr::filter(tolower(Description) %in% tolower(ECM_TERMS))

if (nrow(ecm)) {
  chk <- ecm %>% dplyr::filter(tolower(Description) %in% tolower(NESTED)) %>%
    dplyr::group_by(compartment, subset) %>%
    dplyr::summarise(n_terms_returned = dplyr::n(),
                     distinct_NES = dplyr::n_distinct(round(NES, 6)), .groups = "drop")
  if (nrow(chk)) {
    message("\nnested ECM terms: identical NES in ", sum(chk$distinct_NES == 1),
            " of ", nrow(chk), " contrasts where at least one was returned")
    print(as.data.frame(chk), row.names = FALSE)
  }
  ecm_plot <- ecm
  if (COLLAPSE_NESTED) {
    ecm_plot <- ecm_plot %>%
      dplyr::mutate(Description = ifelse(tolower(Description) %in% tolower(NESTED),
                                         "extracellular matrix organization (and 2 nested GO terms)", Description)) %>%
      dplyr::group_by(compartment, subset, Description) %>%
      dplyr::slice_min(p.adjust, n = 1, with_ties = FALSE) %>% dplyr::ungroup()
  }
  ecm_plot <- ecm_plot %>% dplyr::left_join(npat_df, by = "subset")
  write.csv(ecm_plot, file.path(ADD_DIR, "TableS4c_ECM_terms.csv"), row.names = FALSE)
  message("\n== ECM terms across contrasts ==")
  print(as.data.frame(ecm_plot %>%
                        dplyr::select(compartment, subset, n_patients, Description, NES, pvalue, p.adjust) %>%
                        dplyr::mutate(dplyr::across(where(is.numeric), ~signif(.x, 3))) %>%
                        dplyr::arrange(compartment, subset, Description)), row.names = FALSE)
} else { ecm_plot <- ecm; message("\nNo ECM terms returned in any contrast.") }

## =====================================================================
## 5. PANELS  (revised against the figure review)
## =====================================================================

PRETTY <- c(
  CD4_effector_memory = "CD4 effector memory", TH1_CD4 = "TH1 CD4",
  CD8_effector_memory = "CD8 effector memory", Activated_CD8 = "Activated CD8",
  Mono_classical = "Classical monocytes", Mono_nonclassical = "Non-classical monocytes",
  Macro_C1Q = "C1Q+ macrophages", Macro_SPP1 = "SPP1+ macrophages",
  Macro_ISG = "ISG+ macrophages", My_proliferating = "Proliferating myeloid",
  DC_LAMP3 = "LAMP3+ DC", cDC1 = "cDC1", cDC2 = "cDC2", pDC = "pDC")
pretty_lab <- function(x) {
  x <- as.character(x); o <- unname(PRETTY[x])
  ifelse(is.na(o), gsub("_", " ", x), o)
}
T_ORDER  <- c("CD4 effector memory", "TH1 CD4", "CD8 effector memory", "Activated CD8")
MY_ORDER <- c("Classical monocytes", "Non-classical monocytes", "C1Q+ macrophages",
              "SPP1+ macrophages", "ISG+ macrophages", "cDC1", "cDC2",
              "LAMP3+ DC", "pDC", "Proliferating myeloid")

Tplot <- subset(tnbc, cells = t_cells_all)
Tplot$subset <- factor(as.character(Tplot$Idents_new6), levels = present_T)
Idents(Tplot) <- "subset"
T_RED <- grep("umap", Reductions(Tplot), ignore.case = TRUE, value = TRUE)[1]
if (is.na(T_RED)) {
  message("no stored UMAP; computing one for panel A")
  Tplot <- NormalizeData(Tplot, verbose = FALSE)
  Tplot <- FindVariableFeatures(Tplot, nfeatures = 2000, verbose = FALSE)
  VariableFeatures(Tplot) <- grep("^TR[ABGD][VDJC]|^MT-|^RP[SL]",
                                  VariableFeatures(Tplot), value = TRUE, invert = TRUE)
  Tplot <- ScaleData(Tplot, verbose = FALSE)
  Tplot <- RunPCA(Tplot, npcs = NPC, verbose = FALSE)
  rr <- "pca"
  if (ADD_USE_HARMONY) { Tplot <- RunHarmony(Tplot, group.by.vars = "patient_id",
                                             dims.use = 1:NPC, verbose = FALSE); rr <- "harmony" }
  Tplot <- RunUMAP(Tplot, reduction = rr, dims = 1:NPC,
                   reduction.name = "umap_T", verbose = FALSE)
  T_RED <- "umap_T"
}
Tplot$lab <- factor(pretty_lab(Tplot$subset),
                    levels = intersect(T_ORDER, pretty_lab(levels(droplevels(Tplot$subset)))))
Mysub$lab <- factor(pretty_lab(Mysub$subset),
                    levels = intersect(MY_ORDER, pretty_lab(levels(droplevels(Mysub$subset)))))
Idents(Tplot) <- "lab"; Idents(Mysub) <- "lab"

all_subsets <- c(levels(Tplot$lab), levels(Mysub$lab))
SUBSET_COL  <- setNames(hue_pal(l = 55, c = 100)(length(all_subsets)), all_subsets)
EXPR_LIM <- c(-2, 2); SIZE_LIM <- c(0, 100); SIZE_BREAK <- c(25, 50, 75)

base_theme <- theme_bw(base_size = BASE_SIZE) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = BASE_SIZE + 2),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = BASE_SIZE - 0.5),
        legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = BASE_SIZE - 1.5),
        legend.title = element_text(size = BASE_SIZE - 1))

## ---- A, B ------------------------------------------------------------------
umap_df <- function(o, red) {
  e <- Embeddings(o, red); data.frame(x = e[,1], y = e[,2], subset = o$lab)
}
p_umap <- function(d, title) {
  xl <- quantile(d$x, CROP_Q); yl <- quantile(d$y, CROP_Q)
  n_out <- sum(d$x < xl[1] | d$x > xl[2] | d$y < yl[1] | d$y > yl[2])
  if (n_out) message(title, ": ", n_out, " cells outside the cropped view")
  ggplot(d, aes(x, y, colour = subset)) +
    geom_point(size = 0.15, alpha = 0.7, stroke = 0) +
    scale_colour_manual(values = SUBSET_COL, drop = TRUE, name = NULL,
                        guide = guide_legend(override.aes = list(size = 1.6, alpha = 1), ncol = 1)) +
    coord_equal(xlim = xl, ylim = yl) +
    labs(title = title, x = "UMAP 1", y = "UMAP 2") +
    base_theme +
    theme(panel.grid.major = element_blank(),
          axis.text = element_text(size = BASE_SIZE - 1.5), legend.position = "right")
}
A <- p_umap(umap_df(Tplot, T_RED), "T cell subsets")
B <- p_umap(umap_df(Mysub, "umap_My"), "Myeloid subsets")

## ---- C, D ------------------------------------------------------------------
MARKERS_T <- list(
  "CD4 effector memory" = c("CD4","IL7R","CCR7"),
  "TH1 CD4"             = c("CXCL13","IFNG","TBX21"),
  "CD8 effector memory" = c("CD8A","GZMK","EOMES"),
  "Activated CD8"       = c("PDCD1","HAVCR2","MKI67"))
MARKERS_MY <- list(
  "Classical monocytes"     = c("FCN1","S100A8","VCAN"),
  "Non-classical monocytes" = c("FCGR3A","MS4A7","CDKN1C"),
  "C1Q+ macrophages"        = c("C1QA","C1QB","APOE"),
  "SPP1+ macrophages"       = c("SPP1","FN1","MMP9"),
  "ISG+ macrophages"        = c("ISG15","IFIT1","CXCL10"),
  "cDC1"                    = c("CLEC9A","XCR1","BATF3"),
  "cDC2"                    = c("CD1C","FCER1A","CLEC10A"),
  "LAMP3+ DC"               = c("LAMP3","CCL19","FSCN1"),
  "pDC"                     = c("LILRA4","IRF7","JCHAIN"),
  "Proliferating myeloid"   = c("MKI67","TOP2A","STMN1"))

p_dot <- function(o, mlist, title) {
  mlist <- mlist[names(mlist) %in% levels(droplevels(o$lab))]
  g <- intersect(unique(unlist(mlist)), rownames(o))
  d <- DotPlot(o, features = g, group.by = "lab")$data
  d$id <- factor(as.character(d$id), levels = rev(levels(droplevels(o$lab))))
  d$features.plot <- factor(as.character(d$features.plot), levels = g)
  ggplot(d, aes(features.plot, id)) +
    geom_hline(yintercept = seq_along(levels(d$id)), colour = "grey92", linewidth = 0.25) +
    geom_point(aes(size = pct.exp, fill = avg.exp.scaled), shape = 21, stroke = 0.1) +
    scale_fill_gradient2(low = "#2166AC", mid = "grey92", high = "#B2182B", midpoint = 0,
                         limits = EXPR_LIM, oob = squish, name = "Scaled expression") +
    scale_size(limits = SIZE_LIM, breaks = SIZE_BREAK, range = c(0.3, 3),
               name = "% expressing") +
    labs(title = title, x = NULL, y = NULL) + base_theme +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                     size = BASE_SIZE - 1.5, face = "italic"),
          axis.text.y = element_text(size = BASE_SIZE - 1),
          panel.grid.major = element_blank(), legend.position = "bottom")
}
C <- p_dot(Tplot, MARKERS_T,  "T cell subset markers")
D <- p_dot(Mysub, MARKERS_MY, "Myeloid subset markers")
write.csv(data.frame(subset = rep(names(c(MARKERS_T, MARKERS_MY)),
                                  lengths(c(MARKERS_T, MARKERS_MY))),
                     gene = unlist(c(MARKERS_T, MARKERS_MY)), row.names = NULL),
          file.path(ADD_DIR, "TableS4g_markers_plotted.csv"), row.names = FALSE)

###############################################################################
# NEW PANEL: lineage-level marker dot plot, all Idents_new6 cell types
#
# WHERE: paste into section 5 of the addendum, immediately after the block that
#        creates C and D (after the write.csv of TableS4g_markers_plotted.csv)
#        and before the "## ---- E, F" header.
#
# Then replace the assembly block at the end of section 5 with the version at
# the bottom of this file.
#
# Nothing upstream reruns. This needs only `tnbc`, pretty_lab(), base_theme,
# EXPR_LIM / SIZE_LIM / SIZE_BREAK, all of which already exist in the session.
###############################################################################

## ---- display names for the lineages not already in PRETTY ------------------
PRETTY <- c(PRETTY,
            B_memory      = "B memory",
            B_plasma_cell = "B plasma cells",
            Macrophages   = "Macrophages",
            Monocyte      = "Monocytes",
            DC            = "DC")

LIN_ORDER <- c("CD4 effector memory", "TH1 CD4", "CD8 effector memory", "Activated CD8",
               "B memory", "B plasma cells", "Monocytes", "Macrophages", "DC")

## ---- 3 markers per lineage, grouped by compartment -------------------------
MARKERS_LIN <- list(
  "CD4 effector memory" = c("CD3D", "CD4", "IL7R"),
  "TH1 CD4"             = c("CXCL13", "IFNG", "TBX21"),
  "CD8 effector memory" = c("CD8A", "GZMK", "EOMES"),
  "Activated CD8"       = c("PDCD1", "HAVCR2", "MKI67"),
  "B memory"            = c("MS4A1", "CD79A", "BANK1"),
  "B plasma cells"      = c("MZB1", "JCHAIN", "DERL3"),
  "Monocytes"           = c("FCN1", "S100A8", "VCAN"),
  "Macrophages"         = c("CD68", "C1QA", "APOE"),
  "DC"                  = c("CD1C", "CLEC10A", "LILRA4"))

## ---- build the panel -------------------------------------------------------
Linplot <- tnbc
Linplot$lab <- factor(pretty_lab(Linplot$Idents_new6),
                      levels = intersect(LIN_ORDER,
                                         pretty_lab(unique(as.character(tnbc$Idents_new6)))))
Linplot <- subset(Linplot, cells = colnames(Linplot)[!is.na(Linplot$lab)])
Idents(Linplot) <- "lab"
message("lineage panel: ", ncol(Linplot), " cells in ", nlevels(droplevels(Linplot$lab)),
        " lineages")
print(table(Linplot$lab))

Lin <- local({
  ml <- MARKERS_LIN[names(MARKERS_LIN) %in% levels(droplevels(Linplot$lab))]
  g  <- intersect(unique(unlist(ml)), rownames(Linplot))
  miss <- setdiff(unique(unlist(ml)), rownames(Linplot))
  if (length(miss)) message("markers not in the object, dropped: ",
                            paste(miss, collapse = ", "))
  d <- DotPlot(Linplot, features = g, group.by = "lab")$data
  d$id <- factor(as.character(d$id), levels = rev(levels(droplevels(Linplot$lab))))
  d$features.plot <- factor(as.character(d$features.plot), levels = g)
  ggplot(d, aes(features.plot, id)) +
    geom_hline(yintercept = seq_along(levels(d$id)), colour = "grey92", linewidth = 0.25) +
    geom_point(aes(size = pct.exp, fill = avg.exp.scaled), shape = 21, stroke = 0.1) +
    scale_fill_gradient2(low = "#2166AC", mid = "grey92", high = "#B2182B", midpoint = 0,
                         limits = EXPR_LIM, oob = squish, name = "Scaled expression") +
    scale_size(limits = SIZE_LIM, breaks = SIZE_BREAK, range = c(0.3, 3),
               name = "% expressing") +
    labs(title = "Major immune lineages: marker expression", x = NULL, y = NULL) +
    base_theme +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                     size = BASE_SIZE - 1.5, face = "italic"),
          axis.text.y = element_text(size = BASE_SIZE - 1),
          panel.grid.major = element_blank(), legend.position = "bottom")
})

## cells per lineage per timepoint, for the supplementary table
write.csv(as.data.frame.matrix(table(Linplot$lab, Linplot$timepoint)) |>
            (\(x) cbind(lineage = rownames(x), x))(),
          file.path(ADD_DIR, "TableS4h_cells_per_lineage_panel.csv"), row.names = FALSE)
write.csv(data.frame(lineage = rep(names(MARKERS_LIN), lengths(MARKERS_LIN)),
                     gene = unlist(MARKERS_LIN), row.names = NULL),
          file.path(ADD_DIR, "TableS4i_lineage_markers_plotted.csv"), row.names = FALSE)

## ---- E, F ------------------------------------------------------------------
PRE_COL <- "#4D4D4D"; ON_COL <- "#E08214"

p_prop <- function(a, order_vec, ncol_facet) {
  st <- a$res %>% dplyr::mutate(lab = pretty_lab(subset),
                                strip = sprintf("%s\np = %.3f, q = %.3f", lab, p_value, q_value))
  st$lab <- factor(st$lab, levels = intersect(order_vec, st$lab))
  st <- st %>% dplyr::filter(!is.na(lab)) %>% dplyr::arrange(lab)
  st$strip <- factor(st$strip, levels = st$strip)
  d <- a$props %>% dplyr::mutate(lab = pretty_lab(subset)) %>%
    dplyr::left_join(st[, c("lab","strip")], by = "lab") %>%
    dplyr::filter(!is.na(strip)) %>%
    dplyr::mutate(strip = factor(strip, levels = levels(st$strip)))
  p <- ggplot(d, aes(timepoint, 100 * prop)) +
    geom_line(aes(group = patient), colour = "grey60", linewidth = 0.2, alpha = 0.35) +
    geom_point(aes(colour = timepoint), size = 0.8, alpha = 0.9) +
    stat_summary(fun = median, geom = "crossbar", width = 0.35, linewidth = 0.3,
                 colour = "black", fatten = 0) +
    scale_colour_manual(values = c(Pre = PRE_COL, On = ON_COL), guide = "none") +
    scale_x_discrete(expand = expansion(add = 0.45)) +
    labs(x = NULL, y = NULL) + expand_limits(y = 0) + base_theme +
    theme(panel.grid.major.x = element_blank(),
          axis.text = element_text(size = BASE_SIZE - 1.5),
          strip.text = element_text(size = BASE_SIZE - 1.5, lineheight = 1.1))
  if (HAS_GGH4X) {
    cols <- SUBSET_COL[as.character(st$lab)]
    p + ggh4x::facet_wrap2(~ strip, scales = "free_y", ncol = ncol_facet,
                           strip = ggh4x::strip_themed(background_x = lapply(unname(cols), function(cc)
                             element_rect(fill = alpha(cc, 0.18), colour = NA))))
  } else p + facet_wrap(~ strip, scales = "free_y", ncol = ncol_facet)
}
## pooled CD4 and CD8 as extra facets in the T abundance panel
CD8_LEVELS <- c("CD8_effector_memory", "Activated_CD8")
CD4_LEVELS <- c("CD4_effector_memory", "TH1_CD4")

pool_props <- aT$props %>%
  dplyr::mutate(pool = dplyr::case_when(
    subset %in% CD8_LEVELS ~ "CD8 T cells (pooled)",
    subset %in% CD4_LEVELS ~ "CD4 T cells (pooled)", TRUE ~ NA_character_)) %>%
  dplyr::filter(!is.na(pool)) %>%
  dplyr::group_by(patient, timepoint, subset = pool, n_total) %>%
  dplyr::summarise(n_cells = sum(n_cells), .groups = "drop") %>%
  dplyr::mutate(prop = n_cells / n_total)

pool_res <- pool_props %>%
  dplyr::select(patient, timepoint, subset, prop) %>%
  tidyr::pivot_wider(names_from = timepoint, values_from = prop) %>%
  dplyr::group_by(subset) %>%
  dplyr::summarise(
    n_patients = sum(!is.na(Pre) & !is.na(On)),
    median_pre = median(Pre, na.rm = TRUE), median_on = median(On, na.rm = TRUE),
    median_delta = median(On - Pre, na.rm = TRUE),
    p_value = wilcox.test(Pre, On, paired = TRUE, exact = FALSE)$p.value,
    .groups = "drop") %>%
  dplyr::mutate(compartment = "T cells",
                q_value = p.adjust(p_value, method = "BH"),
                direction = ifelse(median_delta > 0, "up on-treatment", "down on-treatment"))

aT_ext <- list(res   = dplyr::bind_rows(aT$res, pool_res),
               props = dplyr::bind_rows(aT$props, pool_props))

T_ORDER_EXT <- c(T_ORDER, "CD4 T cells (pooled)", "CD8 T cells (pooled)")
SUBSET_COL  <- c(SUBSET_COL,
                 "CD4 T cells (pooled)" = "grey65",
                 "CD8 T cells (pooled)" = "grey45")

E <- p_prop(aT_ext, T_ORDER_EXT, 3) + labs(y = "% of T cells")
F_p <- p_prop(aMy, MY_ORDER, 3) + labs(y = "% of myeloid cells")

## ---- G ---------------------------------------------------------------------
if (is.data.frame(ecm_plot) && nrow(ecm_plot)) {
  gd <- ecm_plot %>% dplyr::mutate(
    NES_disp = if (SHOW_AS_ON_VS_PRE) -NES else NES,
    sig      = ifelse(p.adjust < 0.05, "q < 0.05", "q \u2265 0.05"),
    subset_l = pretty_lab(subset),
    term     = str_wrap(Description, 30))
  ord <- c("All T cells", intersect(T_ORDER, gd$subset_l),
           "All myeloid cells", intersect(MY_ORDER, gd$subset_l))
  gd$subset_l <- factor(gd$subset_l, levels = rev(unique(ord[ord %in% gd$subset_l])))
  tl <- if (COLLAPSE_NESTED)
    c("extracellular matrix organization (and 2 nested GO terms)",
      setdiff(ECM_TERMS, NESTED)) else ECM_TERMS
  gd$term <- factor(gd$term, levels = str_wrap(tl, 30)[str_wrap(tl, 30) %in% gd$term])
  rng <- range(c(0, gd$NES_disp), na.rm = TRUE)
  szr <- range(gd$setSize, na.rm = TRUE)
  szb <- pretty(szr, n = 3); szb <- szb[szb >= szr[1] & szb <= szr[2]]
  n_const <- dplyr::n_distinct(gd$n_patients) == 1
  n_note  <- if (n_const) paste0("n = ", gd$n_patients[1], " paired patients") else
    "paired patients per subset in Table S4c"
  nes_name <- "NES (On \u2212 Pre)"   # NES_disp is On - Pre for either cond_levels
  G <- ggplot(gd, aes(term, subset_l)) +
    geom_point(data = dplyr::filter(gd, sig == "q \u2265 0.05"), aes(size = setSize),
               shape = 21, fill = NA, colour = "grey55", stroke = 0.35) +
    geom_point(data = dplyr::filter(gd, sig == "q < 0.05"),
               aes(size = setSize, fill = NES_disp), shape = 21,
               colour = "grey20", stroke = 0.25) +
    scale_fill_gradient2(low = "#2166AC", mid = "grey92", high = "#B2182B",
                         midpoint = 0, limits = rng, name = nes_name) +
    scale_size(range = c(1, 4.5), breaks = szb, name = "Genes in term") +
    labs(title = "ECM-associated GO terms", subtitle = n_note, x = NULL, y = NULL) +
    base_theme +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, size = BASE_SIZE - 1.5),
          axis.text.y = element_text(size = BASE_SIZE - 1),
          plot.subtitle = element_text(size = BASE_SIZE - 1, colour = "grey35"),
          legend.position = "right")
} else G <- patchwork::plot_spacer()
###############################################################################
# NEW PANEL I: CD4 and CD8 cells recovered per patient, pre vs on
#
# WHERE: paste into section 5 of the addendum, immediately AFTER the block that
#        builds G (the ECM dot plot, currently panel H) and BEFORE
#        "## ---- assembly".
#
# Then replace the assembly block with the version at the bottom of this file.
#
# Styling matches panels F and G: same base_theme, same Pre/On colours, same
# crossbar and line treatment, p value in the facet strip.
#
# Needs only objects already in the session: tnbc, base_theme, BASE_SIZE,
# PRE_COL, ON_COL, ADD_DIR, paired_patients.
###############################################################################

## ---- pool the T lineages ---------------------------------------------------
CD8_LEVELS <- c("CD8_effector_memory", "Activated_CD8")
CD4_LEVELS <- c("CD4_effector_memory", "TH1_CD4")

cnt_df <- tnbc@meta.data %>%
  dplyr::mutate(Tpool = dplyr::case_when(
    Idents_new6 %in% CD8_LEVELS ~ "CD8 T cells",
    Idents_new6 %in% CD4_LEVELS ~ "CD4 T cells",
    TRUE ~ NA_character_)) %>%
  dplyr::filter(!is.na(Tpool), patient_id %in% paired_patients) %>%
  dplyr::count(patient_id, expansion, Tpool, timepoint, name = "n_cells") %>%
  dplyr::mutate(timepoint = factor(as.character(timepoint), levels = c("Pre", "On")))

## patients absent from a pool at one timepoint contribute no pair
cnt_wide <- cnt_df %>%
  dplyr::select(patient_id, Tpool, timepoint, n_cells) %>%
  tidyr::pivot_wider(names_from = timepoint, values_from = n_cells)

cnt_stats <- cnt_wide %>%
  dplyr::group_by(Tpool) %>%
  dplyr::summarise(
    n_pat = sum(!is.na(Pre) & !is.na(On)),
    p_value = tryCatch(wilcox.test(Pre, On, paired = TRUE, exact = FALSE)$p.value,
                       error = function(e) NA_real_),
    median_pre = median(Pre, na.rm = TRUE),
    median_on  = median(On,  na.rm = TRUE),
    .groups = "drop") %>%
  dplyr::mutate(strip = sprintf("%s\nn = %d patients, p = %.3f",
                                Tpool, n_pat, p_value))
cnt_stats$Tpool <- factor(cnt_stats$Tpool, levels = c("CD4 T cells", "CD8 T cells"))
cnt_stats <- cnt_stats %>% dplyr::arrange(Tpool)
cnt_stats$strip <- factor(cnt_stats$strip, levels = cnt_stats$strip)

message("\n== cells per patient, CD4 vs CD8 pools ==")
print(as.data.frame(cnt_stats %>%
                      dplyr::select(Tpool, n_pat, median_pre, median_on, p_value) %>%
                      dplyr::mutate(dplyr::across(where(is.numeric), ~signif(.x, 3)))), row.names = FALSE)
below <- cnt_df %>% dplyr::filter(n_cells < 10)
if (nrow(below))
  message("patient-timepoints below 10 cells (a pseudobulk sample built on almost ",
          "nothing): ", nrow(below), " -- ",
          paste(sprintf("%s %s %s (%d)", below$patient_id, below$Tpool,
                        below$timepoint, below$n_cells), collapse = "; "))

write.csv(cnt_df,   file.path(ADD_DIR, "TableS4k_cells_per_patient_CD4_CD8.csv"),
          row.names = FALSE)
write.csv(cnt_stats, file.path(ADD_DIR, "TableS4k_cellcount_tests.csv"), row.names = FALSE)
# REPLACEMENT ASSEMBLY BLOCK
# Replace from "## ---- assembly" to the end of section 5 with this.
# Panels: A lineages, B/C UMAPs, D/E dot plots, F/G abundance, H ECM, I counts.
###############################################################################

tag_theme <- theme(plot.tag = element_text(face = "bold", size = BASE_SIZE + 4))

fig <- Lin / (A | B) / (C | D) / E / F_p / G  +
  plot_layout(heights = c(0.95, 1, 1.15, 1, 1.35, 1.1, 0.7)) +
  plot_annotation(tag_levels = "A") & tag_theme

FIG_H_MM <- 390
ggsave(file.path(ADD_DIR, "FigureS4.pdf"), fig, width = FIG_W_MM, height = FIG_H_MM,
       units = "mm", device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(ADD_DIR, "FigureS4.png"), fig, width = FIG_W_MM, height = FIG_H_MM,
       units = "mm", dpi = 300, limitsize = FALSE)
message("wrote FigureS4.pdf at ", FIG_W_MM, " x ", FIG_H_MM, " mm, panels A-I")
message("NOTE: 390 mm is well past an A4 page. Splitting is now the sensible option: ",
        "A-E annotation, F-I treatment. Set SPLIT at the bottom of this file.")

## ---- optional split, two page-sized figures --------------------------------
SPLIT <- FALSE
if (SPLIT) {
  f1 <- Lin / (A | B) / (C | D) + plot_layout(heights = c(0.95, 1, 1.15)) +
    plot_annotation(tag_levels = "A") & tag_theme
  ggsave(file.path(ADD_DIR, "FigureS4_part1_annotation.pdf"), f1,
         width = FIG_W_MM, height = 200, units = "mm", device = cairo_pdf)
  f2 <- E / F_p / G  + plot_layout(heights = c(1, 1.35, 1.1, 0.7)) +
    plot_annotation(tag_levels = list(c("F","G","H","I"))) & tag_theme
  ggsave(file.path(ADD_DIR, "FigureS4_part2_treatment.pdf"), f2,
         width = FIG_W_MM, height = 215, units = "mm", device = cairo_pdf)
  message("also wrote the two-part version")
}

## =====================================================================
## 6. SUPPLEMENTARY TABLES
## =====================================================================

pt <- tnbc@meta.data %>%
  dplyr::transmute(patient = patient_id, timepoint = as.character(timepoint),
                   expansion = as.character(expansion)) %>%
  dplyr::count(patient, expansion, timepoint, name = "n_cells") %>%
  tidyr::pivot_wider(names_from = timepoint, values_from = n_cells, values_fill = 0)
if (!"Pre" %in% names(pt)) pt$Pre <- 0L
if (!"On"  %in% names(pt)) pt$On  <- 0L
pt <- pt %>% dplyr::mutate(total = Pre + On,
                           paired = ifelse(Pre > 0 & On > 0, "Yes", "No")) %>%
  dplyr::arrange(expansion, patient)
write.csv(pt, file.path(ADD_DIR, "TableS4a_patients.csv"), row.names = FALSE)
message("\n== Table S4a: patients ==")
print(as.data.frame(pt), row.names = FALSE)
message("paired patients: ", sum(pt$paired == "Yes"), "; total cells: ", sum(pt$total))

lin <- tnbc@meta.data %>%
  dplyr::transmute(patient = patient_id, timepoint = as.character(timepoint),
                   lineage = as.character(Idents_new6)) %>%
  dplyr::count(patient, lineage, timepoint, name = "n_cells") %>%
  tidyr::pivot_wider(names_from = timepoint, values_from = n_cells, values_fill = 0) %>%
  dplyr::arrange(patient, lineage)
write.csv(lin, file.path(ADD_DIR, "TableS4a2_cells_per_lineage.csv"), row.names = FALSE)

sig <- tab_ab %>% dplyr::filter(q_value < 0.05)
message("\nsubsets changing in abundance at q<0.05: ",
        if (nrow(sig)) paste(sprintf("%s (%s, q=%.3f)", sig$subset, sig$direction,
                                     sig$q_value), collapse = "; ") else "none")

ran <- data.frame(label = c(lbl_T_all, T_LABELS, lbl_My_all, MY_LABELS),
                  subset = unname(disp_map[c(lbl_T_all, T_LABELS, lbl_My_all, MY_LABELS)]),
                  stringsAsFactors = FALSE)
ran$n_paired_patients <- npat_df$n_patients[match(ran$subset, npat_df$subset)]
ran$DE_written   <- file.exists(vapply(ran$label, de_path, character(1)))
ran$GSEA_written <- file.exists(vapply(ran$label, gsea_path, character(1)))
write.csv(ran, file.path(ADD_DIR, "TableS4f_contrast_inventory.csv"), row.names = FALSE)
message("\n== contrast inventory ==")
print(ran, row.names = FALSE)
if (any(!ran$GSEA_written))
  message("contrasts with no GSEA output: ",
          paste(ran$label[!ran$GSEA_written], collapse = ", "),
          "\n  -> note that gseGO's pvalueCutoff defaults to 0.05, so a contrast can ",
          "also be absent because no term reached q < 0.05, not only because of the ",
          "expression filters.")

message("\n################ ADDENDUM COMPLETE ################")
message("outputs in: ", ADD_DIR)
message("\nYour own files in ", out_dir, " are untouched; the new contrasts were written ",
        "there by your function under the labels Idents_new6_* and Myeloid_*.")