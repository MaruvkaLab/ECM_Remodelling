## =============================================================================
## hollern_analysis.R
## Hollern et al. 2019 (GSE136206; KPB25Luv and T11-Apobec, ICI 7 d vs untreated):
## QC, Harmony integration, immune selection, annotation (marker genes +
## ProjecTILs), and tiered pseudobulk DE (limma-voom + duplicateCorrelation)
## with GO ORA / GSEA (immune, T cell, CD8 tiers).
## Produces: Fig S1C (UMAP); tables behind Fig S1D-F (README issue 14).
##
## Source file: "holern et al/holern.R". Run from the repository root.
##
## Input : data/Hollern_GSE136206/GSM404258[5-8]_*.{matrix.mtx,barcodes.tsv,features.tsv}.gz
## Output: results/hollern/ (hollern_processed.rds, Hollern_UMAP.*, tiered_DE/)
##
## Changes from the source file: relative paths; commented-out GSE124821 lines
## and a View() call removed; the superseded first annotation block removed
## (README issue 15). Cluster IDs are hard-coded (README issue 15).
## =============================================================================


library(Seurat)
library(dplyr)

data_dir <- "data/Hollern_GSE136206"
out_dir  <- "results/hollern"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
samples <- c(
  "GSM4042585_T11-Apobec-7daytreated",
  "GSM4042586_T11-Apobec-Nottreated",
  "GSM4042587_KPB25Luv-7daytreated",
  "GSM4042588_KPB25Luv-Nottreated"
)


obj_list <- lapply(samples, function(s) {
  counts <- ReadMtx(
    mtx      = file.path(data_dir, paste0(s, ".matrix.mtx.gz")),
    cells    = file.path(data_dir, paste0(s, ".barcodes.tsv.gz")),
    features = file.path(data_dir, paste0(s, ".features.tsv.gz")),
    feature.column = 2        # col2 = gene symbols; use 1 if the file is single-column
  )
  CreateSeuratObject(counts = counts, project = s,
                     min.cells = 3, min.features = 200)
})

combined <- merge(
  x            = obj_list[[1]],
  y            = obj_list[-1],
  add.cell.ids = samples,     # prefixes barcodes so they stay unique across samples
  project      = "Hollern2019"
)

# Parse metadata from orig.ident
combined$model     <- ifelse(grepl("T11-Apobec", combined$orig.ident),
                             "T11-Apobec", "KPB25Luv")
combined$treatment <- ifelse(grepl("7daytreated", combined$orig.ident),
                             "ICI_7d", "untreated")


combined[["percent.mt"]]   <- PercentageFeatureSet(combined, pattern = "^mt-")
combined[["percent.ribo"]] <- PercentageFeatureSet(combined, pattern = "^Rp[sl]")

VlnPlot(combined, c("nFeature_RNA","nCount_RNA","percent.mt"),
        group.by = "orig.ident", pt.size = 0, ncol = 3)

# Set thresholds AFTER looking at the violins — these are reasonable starting points
combined <- subset(combined,
                   subset = nFeature_RNA > 200 &
                     nFeature_RNA < 6000 &
                     percent.mt   < 15)

library(harmony)   # install.packages("harmony") if needed

combined[["percent.mt"]] <- PercentageFeatureSet(combined, pattern = "^mt-")
summary(combined$percent.mt)   # confirm it's non-zero — mouse mito is lowercase ^mt-

combined <- NormalizeData(combined) |>
  FindVariableFeatures(nfeatures = 2000) |>
  ScaleData(vars.to.regress = "percent.mt") |>
  RunPCA(npcs = 30)

combined <- IntegrateLayers(combined,
                            method        = HarmonyIntegration,
                            orig.reduction = "pca",
                            new.reduction  = "harmony")

combined <- combined |>
  FindNeighbors(reduction = "harmony", dims = 1:30) |>
  FindClusters(resolution = 0.4) |>          # low res = major compartments
  RunUMAP(reduction = "harmony", dims = 1:30)

DotPlot(combined, features = c(
  "Ptprc",                       # pan-immune (CD45)
  "Epcam","Krt8","Krt18",        # tumor/epithelial
  "Pecam1","Col1a1","Pdgfrb"     # stroma
)) + RotatedAxis()

DimPlot(combined, label = TRUE) | FeaturePlot(combined, "Ptprc",label=TRUE)

## CD45+ clusters at resolution 0.4 in the original run. Hard-coded: re-check
## against the DotPlot/FeaturePlot above if clustering changes (README issue 15).
immune_clusters <- c(5,16,9,3,6,4,13,7,8,20,12,1,11)
immune <- subset(combined, idents = immune_clusters)

DefaultAssay(immune) <- "RNA"
immune <- NormalizeData(immune) |>
  FindVariableFeatures(nfeatures = 2000) |>
  ScaleData(vars.to.regress = "percent.mt") |>
  RunPCA(npcs = 30)

immune <- IntegrateLayers(immune,
                          method = HarmonyIntegration,
                          orig.reduction = "pca",
                          new.reduction  = "harmony")
immune <- immune |>
  FindNeighbors(reduction = "harmony", dims = 1:30) |>
  FindClusters(resolution = 0.2) |>          # higher res for immune subsets
  RunUMAP(reduction = "harmony", dims = 1:30)

DotPlot(immune, features = c(
  "Cd3d","Cd3e","Cd8a","Cd4",          # T cells
  "Foxp3","Il2ra",                      # Tregs
  "Cxcr5","Pdcd1","Il21",               # Tfh (a key finding in the paper)
  "Cd19","Ms4a1","Cd79a",               # B cells
  "Jchain","Mzb1","Sdc1",               # plasma cells
  "Nkg7","Ncr1","Klrb1c",               # NK
  "Lyz2","Csf1r","Adgre1","Cd68",       # macrophages/monocytes
  "Itgax","Flt3",                       # DC
  "S100a8","S100a9"                     # neutrophils
)) + RotatedAxis()

# DimPlot(immune,group.by = "RNA_snn_res.0.4",label=TRUE) | DimPlot(immune,group.by = "RNA_snn_res.0.8",label=TRUE)

DimPlot(immune,group.by = "RNA_snn_res.0.2",label=TRUE) | FeaturePlot(immune,"Cd8a",label=TRUE)
library(patchwork)

(FeaturePlot(immune, "Cd3d", label = TRUE) | FeaturePlot(immune, "Cd3e", label = TRUE)) /
  (FeaturePlot(immune, "Cd8a", label = TRUE) | FeaturePlot(immune, "Cd4", label = TRUE))

library(Seurat); library(dplyr); library(ggplot2)

immune <- JoinLayers(immune)                      # v5: needed to pull a single matrix
stopifnot("Bmp1" %in% rownames(immune))           # mouse = lowercase Bmp1

## ProjecTILs reference (mouse TIL atlas v1). Install ProjecTILs beforehand:
##   remotes::install_github("carmonalab/ProjecTILs")
library(ProjecTILs)
ref.til <- load.reference.map()                 # mouse TIL atlas
ref.til <- UpdateSeuratObject(ref.til) # migrate to current schema

## (The first annotation attempt - celltype_map keyed to the wrong clustering,
##  ProjecTILs on clusters 3/6/7/13 - was removed here; it was superseded by
##  the block below and its output was overwritten.)

library(Seurat); library(ProjecTILs)
Idents(immune) <- "seurat_clusters"

# 1. resolve the uncertain clusters before committing labels
DotPlot(immune, idents = c("10","12","13","14"), features = c(
  "Siglech","Bst2","Ly6c2",               # pDC
  "Jchain","Mzb1","Sdc1","Xbp1",          # plasma cells
  "Cd79a","Ms4a1","Cd3e",                 # B / T
  "Cpa3","Fcer1a","Gata2",                # mast / basophil
  "Mki67")) + RotatedAxis()
VlnPlot(immune, c("nCount_RNA","nFeature_RNA"),
        idents = c("3","10","5"), pt.size = 0)   # cluster 10 doublet check

# 2. manual map keyed to the CURRENT clusters (edit 10/12/13/14 after step 1)
celltype_map <- c(
  "0"  = "TAM",          "1"  = "T_cell",     "2"  = "T_cell",
  "3"  = "B",            "4"  = "T_cell",     "5"  = "T_cell",
  "6"  = "Neutrophil",   "7"  = "NK",         "8"  = "Macrophage_cycling",
  "9"  = "T_cell",       "10" = "B",          "11" = "DC",
  "12" = "pDC",          "13" = "unresolved", "14" = "Plasmablast",
  "15" = "mregDC")
stopifnot(all(levels(immune$seurat_clusters) %in% names(celltype_map)))
immune$cell_type <- setNames(unname(celltype_map[as.character(immune$seurat_clusters)]),
                             colnames(immune))

# 3. ProjecTILs on confirmed T clusters only
t_clusters <- c("1","2","4","5","9")
tcells <- subset(immune, idents = t_clusters)
tcells <- ProjecTILs.classifier(tcells, ref = ref.til)
print(table(tcells$functional.cluster, useNA = "ifany"))

# 4. final labels: ProjecTILs where it made a call, manual label otherwise
immune$cell_type_final <- immune$cell_type
til <- setNames(as.character(tcells$functional.cluster), colnames(tcells))
til <- til[!is.na(til)]                 # unclassified T cells keep "T_cell"
immune$cell_type_final[names(til)] <- til

# 5. sanity check: every ProjecTILs label should sit in clusters 1/2/4/5/9 only
print(table(immune$cell_type_final, immune$seurat_clusters))
saveRDS(immune, file.path(out_dir, "hollern_processed.rds"))
p = DimPlot(immune,group.by="cell_type_final",label=T,label.size = 3.5)
ggsave(plot=p,filename=file.path(out_dir, "Hollern_UMAP.pdf"),dpi=600,width=9,height=9)
ggsave(plot=p,filename=file.path(out_dir, "Hollern_UMAP.png"),dpi=600,width=9,height=7)

# =============================================================================
# Hollern et al. 2019 -- TIERED pseudobulk DE + GO/GSEA
#
#   Tier 1  immune : all CD45+ cells
#   Tier 2  Tcell  : CD4 + CD8 + Treg + Tfh/Th1 (+ ProjecTILs-unclassified T)
#   Tier 3  CD8    : ProjecTILs CD8 states only
#
# Drop this in AFTER  saveRDS(immune, "hollern_processed.rds").
# Contrast is always ICI_7d vs untreated, blocked on model, with mouse
# (= orig.ident) as the correlated block via duplicateCorrelation.
#
# WHY TIERS: if an ECM/collagen program appears with the same sign and roughly
# the same magnitude in all three tiers -- including in pure CD8 states that
# have no business transcribing collagen -- that is the ambient soup, not
# biology. Narrowing the compartment while holding the contrast fixed is the
# cheapest ambient test available short of SoupX / CellBender.
#
# POWER WARNING: biological n = 2 mice per arm regardless of tier. Pseudobulking
# per (sample x cell state) buys residual df, not biological replication. Treat
# every FDR here as a ranking device, not proof.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(Matrix)
  library(edgeR);  library(limma)
  library(clusterProfiler); library(org.Mm.eg.db); library(enrichplot)
  library(dplyr);  library(tidyr); library(ggplot2)
})

# --------------------------- global parameters -------------------------------
obj_all      <- JoinLayers(immune)      # v5: single counts layer
sample_col   <- "orig.ident"            # one mouse per sample
treat_col    <- "treatment"             # "untreated" / "ICI_7d"
model_col    <- "model"                 # "KPB25Luv" / "T11-Apobec"
pop_col_raw  <- if ("cell_type_final" %in% colnames(obj_all@meta.data))
  "cell_type_final" else "cell_type"
min_cells_pb <- 10                      # drop pseudobulk libs thinner than this
min_cells_tier <- 50                    # skip a tier below this many cells
fdr_cut      <- 0.05
outdir       <- file.path(out_dir, "tiered_DE")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 0. Repair labels
#    ProjecTILs.classifier returns NA for cells it refuses to call, and your
#    line  immune$cell_type_final[names(til)] <- til  writes those NAs straight
#    into cell_type_final. Left alone they silently vanish from every subset.
# =============================================================================
lab    <- as.character(obj_all@meta.data[[pop_col_raw]])
manual <- as.character(obj_all$cell_type)
manual[is.na(manual)] <- "unassigned"

na_i <- is.na(lab) | lab == "NA"
lab[na_i] <- paste0("unclassified_", manual[na_i])
obj_all$pop_use <- lab

cat("\n== label inventory (pop_use) ==\n")
print(sort(table(obj_all$pop_use), decreasing = TRUE))
cat("\nProjecTILs declined to classify", sum(na_i), "cells\n")

# =============================================================================
# 1. Define the three tiers
# =============================================================================
all_labs <- sort(unique(obj_all$pop_use))

# Manual "CD8_T" cells that ProjecTILs would not place are EXCLUDED from the CD8
# tier by default: an unplaceable CD8 cell is usually a doublet or a
# low-complexity cell, i.e. exactly the population that drags ambient RNA in.
# Flip to TRUE and re-run to check the conclusion is not sensitive to this.
include_unclassified_CD8 <- FALSE

cd8_labs <- grep("^CD8", all_labs, value = TRUE)
if (include_unclassified_CD8)
  cd8_labs <- union(cd8_labs, grep("^unclassified_CD8", all_labs, value = TRUE))

t_labs <- unique(c(
  grep("^CD8", all_labs, value = TRUE),
  grep("^CD4|^Th[0-9]$|^Tfh$|^Treg$|^T_cell$", all_labs, value = TRUE),
  grep("^unclassified_(CD8|CD4|T)", all_labs, value = TRUE)
))

tiers <- list(immune = all_labs, Tcell = t_labs, CD8 = cd8_labs)

cat("\n== tier membership ==\n")
for (nm in names(tiers))
  cat(sprintf("%-7s (%2d labels): %s\n", nm, length(tiers[[nm]]),
              paste(tiers[[nm]], collapse = ", ")))
cat("\nExcluded from the T tier (should be myeloid / B / NK / DC only):\n")
print(setdiff(all_labs, t_labs))

# cell census -- read this BEFORE trusting any p-value from the CD8 tier
cell_census <- bind_rows(lapply(names(tiers), function(nm) {
  sel <- obj_all$pop_use %in% tiers[[nm]]
  tibble(tier      = nm,
         sample    = obj_all@meta.data[[sample_col]][sel],
         treatment = obj_all@meta.data[[treat_col]][sel]) |>
    count(tier, sample, treatment, name = "n_cells")
}))
cat("\n== cells per sample per tier ==\n")
print(pivot_wider(cell_census, names_from = tier, values_from = n_cells), n = Inf)
write.csv(cell_census, file.path(outdir, "cell_census_by_tier.csv"), row.names = FALSE)

# =============================================================================
# 2. Helpers: GO ORA and GSEA
# =============================================================================
go_ora <- function(symbols, universe, tag) {
  if (length(symbols) < 10) {
    message("[", tag, "] <10 DEGs -- skipping ORA."); return(NULL)
  }
  eg <- suppressWarnings(bitr(symbols,  "SYMBOL", "ENTREZID", org.Mm.eg.db))
  bg <- suppressWarnings(bitr(universe, "SYMBOL", "ENTREZID", org.Mm.eg.db))$ENTREZID
  ego <- enrichGO(eg$ENTREZID, OrgDb = org.Mm.eg.db, ont = "BP", universe = bg,
                  pvalueCutoff = 0.05, qvalueCutoff = 0.1, readable = TRUE)
  if (is.null(ego) || nrow(ego) < 5) {
    message("[", tag, "] <5 enriched GO terms."); return(ego)
  }
  ego <- simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
  ego <- pairwise_termsim(ego)
  ggsave(file.path(outdir, paste0("GO_ORA_treeplot_", tag, ".pdf")),
         treeplot(ego, showCategory = 30) + ggtitle(paste("GO ORA -", tag)),
         width = 14, height = 10)
  write.csv(as.data.frame(ego),
            file.path(outdir, paste0("GO_ORA_", tag, ".csv")), row.names = FALSE)
  ego
}

gsea_rank <- function(res, tag) {
  rk <- res |>
    filter(!is.na(t)) |>
    mutate(EID = suppressMessages(
      mapIds(org.Mm.eg.db, gene, "ENTREZID", "SYMBOL"))) |>
    filter(!is.na(EID)) |>
    arrange(desc(t))
  ranks <- setNames(rk$t, rk$EID)
  ranks <- ranks[!duplicated(names(ranks))]
  g <- gseGO(sort(ranks, decreasing = TRUE), OrgDb = org.Mm.eg.db, ont = "BP",
             pvalueCutoff = 0.1, eps = 0, verbose = FALSE)
  if (is.null(g) || nrow(g) == 0) {
    message("[", tag, "] no significant GSEA terms."); return(g)
  }
  write.csv(as.data.frame(g),
            file.path(outdir, paste0("GSEA_", tag, ".csv")), row.names = FALSE)
  if (nrow(g) >= 5) {
    g2 <- pairwise_termsim(g)
    ggsave(file.path(outdir, paste0("GSEA_treeplot_", tag, ".pdf")),
           treeplot(g2, showCategory = 30) + ggtitle(paste("GSEA -", tag)),
           width = 14, height = 10)
  }
  g
}

# =============================================================================
# 3. The tier engine
#    collapse_celltype = FALSE : pseudobulk per sample x cell state (default;
#                                states act as correlated replicates)
#    collapse_celltype = TRUE  : one library per mouse -- the strict n=4 test
# =============================================================================
run_tier <- function(obj, labs, tag, collapse_celltype = FALSE) {
  
  cells <- colnames(obj)[obj$pop_use %in% labs]
  if (length(cells) < min_cells_tier) {
    message("[", tag, "] only ", length(cells), " cells -- skipping."); return(NULL)
  }
  o <- subset(obj, cells = cells)
  
  counts <- GetAssayData(o, assay = "RNA", layer = "counts")
  md     <- o@meta.data
  stopifnot(identical(rownames(md), colnames(counts)))
  
  md$ct_key <- if (collapse_celltype) "all" else as.character(md$pop_use)
  md$pb_key <- factor(paste(md[[sample_col]], md$ct_key, sep = "__"))
  
  mm <- sparse.model.matrix(~ 0 + pb_key, data = md)
  colnames(mm) <- levels(md$pb_key)
  pb      <- as.matrix(counts %*% mm)          # genes x pseudobulk libraries
  n_cells <- Matrix::colSums(mm)
  
  libs <- colnames(pb)
  cd <- data.frame(
    lib       = libs,
    sample    = sub("__.*$", "", libs),        # sample names carry no "__"
    cell_type = sub("^.*?__", "", libs),
    n_cells   = as.integer(n_cells[libs]),
    stringsAsFactors = FALSE
  )
  meta_map <- unique(md[, c(sample_col, treat_col, model_col)])
  names(meta_map) <- c("sample", "treatment", "model")
  cd <- merge(cd, meta_map, by = "sample", all.x = TRUE, sort = FALSE)
  cd <- cd[match(libs, cd$lib), ]               # merge reorders -- realign
  rownames(cd) <- cd$lib
  stopifnot(!anyNA(cd$treatment))
  
  keep <- cd$n_cells >= min_cells_pb
  pb   <- pb[, keep, drop = FALSE]
  cd   <- cd[keep, , drop = FALSE]
  
  cd$treatment <- factor(cd$treatment, levels = c("untreated", "ICI_7d"))
  cd$model     <- droplevels(factor(cd$model))
  cd$cell_type <- droplevels(factor(cd$cell_type))
  
  cat("\n----------------------------------------------------------\n")
  cat("[", tag, "] libraries:", ncol(pb), " cells:", sum(cd$n_cells), "\n")
  print(table(cd$model, cd$treatment))
  
  if (nlevels(droplevels(cd$treatment)) < 2 || min(table(cd$treatment)) < 2) {
    message("[", tag, "] too few libraries per arm -- skipping."); return(NULL)
  }
  
  # richest design that still leaves residual df >= 2
  build <- function(use_model, use_ct) {
    rhs <- c(if (use_model && nlevels(cd$model)     > 1) "model",
             if (use_ct    && nlevels(cd$cell_type) > 1) "cell_type",
             "treatment")
    model.matrix(as.formula(paste("~", paste(rhs, collapse = " + "))), data = cd)
  }
  design <- build(TRUE, TRUE)
  if (ncol(pb) - qr(design)$rank < 2) {
    message("[", tag, "] dropping cell_type from design (residual df too low).")
    design <- build(TRUE, FALSE)
  }
  if (ncol(pb) - qr(design)$rank < 2) {
    message("[", tag, "] dropping model from design (residual df too low).")
    design <- build(FALSE, FALSE)
  }
  cat("design:", paste(colnames(design), collapse = " | "),
      "| residual df =", ncol(pb) - qr(design)$rank, "\n")
  
  dge   <- DGEList(counts = pb)
  keepG <- filterByExpr(dge, design = design)
  dge   <- dge[keepG, , keep.lib.sizes = FALSE]
  dge   <- calcNormFactors(dge)
  cat("genes kept:", nrow(dge), "\n")
  
  blocked <- length(unique(cd$sample)) < ncol(pb)   # some mouse has >1 library
  if (blocked) {
    v  <- voom(dge, design)
    cf <- duplicateCorrelation(v, design, block = cd$sample)
    if (is.finite(cf$consensus)) {
      v   <- voom(dge, design, block = cd$sample, correlation = cf$consensus)
      cf  <- duplicateCorrelation(v, design, block = cd$sample)
      fit <- lmFit(v, design, block = cd$sample, correlation = cf$consensus)
      cat("duplicateCorrelation consensus =", round(cf$consensus, 3), "\n")
    } else {
      message("[", tag, "] duplicateCorrelation failed -- unblocked fit.")
      fit <- lmFit(v, design)
    }
  } else {
    v <- voom(dge, design); fit <- lmFit(v, design)
    cat("one library per mouse -> no blocking (strict n=4 test)\n")
  }
  fit <- eBayes(fit)
  
  coef_name <- grep("^treatment", colnames(design), value = TRUE)
  res <- topTable(fit, coef = coef_name, number = Inf, sort.by = "P")
  res$gene      <- rownames(res)
  res$tier      <- tag
  res$direction <- ifelse(res$logFC > 0, "up_ICI", "down_ICI")
  write.csv(res, file.path(outdir, paste0("DE_", tag, ".csv")), row.names = FALSE)
  cat("DE genes at FDR <", fdr_cut, ":",
      sum(res$adj.P.Val < fdr_cut, na.rm = TRUE), "\n")
  
  universe_sym <- rownames(res)
  deg_sym <- res$gene[which(res$adj.P.Val < fdr_cut)]
  
  list(tag     = tag,
       res     = res,
       ego     = go_ora(deg_sym, universe_sym, tag),
       gsea    = gsea_rank(res, tag),
       coldata = cd,
       design  = design)
}

# =============================================================================
# 4. Run all three tiers
# =============================================================================
tier_res <- list()
for (nm in c("immune", "Tcell", "CD8"))
  tier_res[[nm]] <- run_tier(obj_all, tiers[[nm]], nm)

# strict sample-level version of the CD8 tier (one library per mouse).
# If the CD8 result survives this, it is not an artefact of state-level
# pseudo-replication. Expect very low power.
tier_res[["CD8_strict"]] <- run_tier(obj_all, tiers$CD8, "CD8_strict",
                                     collapse_celltype = TRUE)

saveRDS(tier_res, file.path(outdir, "tier_results.rds"))

# =============================================================================
# 5. Cross-tier comparison -- this is the actual ambient test
# =============================================================================
de_all <- bind_rows(lapply(tier_res, function(x) if (is.null(x)) NULL else x$res))
write.csv(de_all, file.path(outdir, "DE_all_tiers_long.csv"), row.names = FALSE)
library(dplyr)
# 5a. gene-level agreement between tiers
wide_fc <- de_all |> select(gene, tier, logFC) |>
  pivot_wider(names_from = tier, values_from = logFC)
cat("\n== Spearman correlation of logFC between tiers ==\n")
print(round(cor(as.matrix(wide_fc[, -1]), use = "pairwise.complete.obs",
                method = "spearman"), 3))
cat("Interpretation: rho(immune, CD8) > ~0.6 for a program CD8 cells should not\n",
    "express is the ambient signature. Genuine T-intrinsic programs should\n",
    "diverge as the compartment narrows.\n")

# 5b. explicit ECM / ambient-suspect panel
ecm_re <- paste0("^Col[0-9]|^Lox$|^Loxl|^Bmp1$|^Dcn$|^Lum$|^Fn1$|^Mmp|^Postn$|",
                 "^Sparc$|^Timp[0-9]$|^Fbn1$|^Serpinf1$|^Eln$|^Vim$")
cat("\n== ECM / ambient-suspect genes across tiers ==\n")
print(de_all |> filter(grepl(ecm_re, gene)) |>
        select(gene, tier, logFC, adj.P.Val) |>
        pivot_wider(names_from = tier, values_from = c(logFC, adj.P.Val)) |>
        arrange(gene), n = Inf)

cat("\n== Bmp1 across tiers ==\n")
print(de_all |> filter(gene == "Bmp1") |>
        select(tier, logFC, AveExpr, t, P.Value, adj.P.Val))

# 5c. GO terms shared by every tier
go_all <- bind_rows(lapply(tier_res, function(x) {
  if (is.null(x) || is.null(x$gsea) || nrow(x$gsea) == 0) return(NULL)
  as.data.frame(x$gsea) |> transmute(tier = x$tag, ID, Description, NES, p.adjust)
}))
if (nrow(go_all)) {
  write.csv(go_all, file.path(outdir, "GSEA_all_tiers.csv"), row.names = FALSE)
  n_tiers <- length(unique(go_all$tier))
  shared  <- go_all |> count(ID) |> filter(n == n_tiers)
  cat("\n== GO terms significant in EVERY tier ==\n")
  print(go_all |> filter(ID %in% shared$ID) |>
          select(Description, tier, NES) |>
          pivot_wider(names_from = tier, values_from = NES), n = Inf)
  
  # NES heatmap of the top shared terms
  top_shared <- go_all |> filter(ID %in% shared$ID) |>
    group_by(ID) |> mutate(minp = min(p.adjust)) |> ungroup() |>
    arrange(minp) |> filter(ID %in% head(unique(ID), 30))
  if (nrow(top_shared)) {
    p_hm <- ggplot(top_shared,
                   aes(tier, reorder(Description, NES), fill = NES)) +
      geom_tile(colour = "grey90") +
      scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b") +
      labs(x = NULL, y = NULL, title = "GSEA NES, terms shared across tiers") +
      theme_minimal(base_size = 9)
    ggsave(file.path(outdir, "GSEA_shared_terms_heatmap.pdf"),
           p_hm, width = 9, height = 9)
  }
}

# 5d. Bmp1 detection rate per tier per sample (descriptive companion to the DE)
det_all <- GetAssayData(obj_all, assay = "RNA", layer = "counts")["Bmp1", ] > 0
bmp1_tab <- bind_rows(lapply(names(tiers), function(nm) {
  sel <- obj_all$pop_use %in% tiers[[nm]]
  tibble(tier      = nm,
         sample    = obj_all@meta.data[[sample_col]][sel],
         treatment = obj_all@meta.data[[treat_col]][sel],
         model     = obj_all@meta.data[[model_col]][sel],
         det       = det_all[sel]) |>
    group_by(tier, sample, model, treatment) |>
    summarise(n_cells = n(), n_pos = sum(det),
              pct = 100 * mean(det), .groups = "drop")
}))
cat("\n== Bmp1 detection rate by tier and sample ==\n")
print(bmp1_tab, n = Inf)
write.csv(bmp1_tab, file.path(outdir, "Bmp1_detection_by_tier.csv"), row.names = FALSE)

cat("\nDone. Outputs in:", normalizePath(outdir), "\n")
