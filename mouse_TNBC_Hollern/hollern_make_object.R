## =============================================================================
## hollern_make_object.R
## Hollern et al. 2019 (GSE136206; KPB25Luv and T11-Apobec, ICI 7 d vs untreated):
## QC, Harmony integration, immune (CD45+) selection, re-clustering, annotation
## (marker-based cluster map + ProjecTILs on T-cell clusters).
##
## Run from the repository root:   Rscript mouse_TNBC_Hollern/hollern_make_object.R
## Then run:                       Rscript mouse_TNBC_Hollern/hollern_analysis.R
##
## Input : data/hollern/GSM404258[5-8]_*.{matrix.mtx,barcodes.tsv,features.tsv}.gz
## Output: results/hollern/hollern_processed.rds
##         results/hollern/make_object_diagnostics.pdf  (QC + gating plots)
##
## Cluster IDs below (CD45+ clusters at res 0.4, cell-type map at res 0.2,
## T-cell clusters for ProjecTILs) are hard-coded from the original run. If the
## clustering comes out differently, they no longer point at the right cells.
## The check at the end compares the result with the deposited object
## (data/hollern/hollern_processed.rds, Zenodo) cell by cell.
## =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)     # install.packages("harmony")
  library(ProjecTILs)  # remotes::install_github("carmonalab/ProjecTILs")
  library(patchwork)
  library(dplyr)
  library(ggplot2)
})

data_dir <- "data/hollern"
out_dir  <- "results/hollern"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## Harmony initialises with k-means and is the only unseeded random step
## (PCA, clustering and UMAP use Seurat's fixed default seeds).
HARMONY_SEED <- 1

## All diagnostic plots go to one PDF
pdf(file.path(out_dir, "make_object_diagnostics.pdf"), width = 12, height = 7)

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
print(summary(combined$percent.mt))   # must be non-zero: mouse mito genes are lowercase ^mt-

print(VlnPlot(combined, c("nFeature_RNA","nCount_RNA","percent.mt"),
              group.by = "orig.ident", pt.size = 0, ncol = 3))

## QC thresholds (Supplementary Methods)
n_before <- ncol(combined)
combined <- subset(combined,
                   subset = nFeature_RNA > 200 &
                     nFeature_RNA < 6000 &
                     percent.mt   < 15)
cat("Cells after QC:", ncol(combined), "of", n_before, "\n")
print(table(combined$treatment))

combined <- NormalizeData(combined) |>
  FindVariableFeatures(nfeatures = 2000) |>
  ScaleData(vars.to.regress = "percent.mt") |>
  RunPCA(npcs = 30)

set.seed(HARMONY_SEED)
combined <- IntegrateLayers(combined,
                            method        = HarmonyIntegration,
                            orig.reduction = "pca",
                            new.reduction  = "harmony")

combined <- combined |>
  FindNeighbors(reduction = "harmony", dims = 1:30) |>
  FindClusters(resolution = 0.4) |>          # low res = major compartments
  RunUMAP(reduction = "harmony", dims = 1:30)

print(DotPlot(combined, features = c(
  "Ptprc",                       # pan-immune (CD45)
  "Epcam","Krt8","Krt18",        # tumor/epithelial
  "Pecam1","Col1a1","Pdgfrb"     # stroma
)) + RotatedAxis())

print(DimPlot(combined, label = TRUE) | FeaturePlot(combined, "Ptprc", label = TRUE))

## CD45+ clusters at resolution 0.4 in the original run. Hard-coded: check them
## against the DotPlot/FeaturePlot above if the clustering changes.
immune_clusters <- c(5,16,9,3,6,4,13,7,8,20,12,1,11)
stopifnot(all(as.character(immune_clusters) %in% levels(combined$seurat_clusters)))

## Ptprc detection per res-0.4 cluster, selected vs not (should separate cleanly)
## ("data" = log-normalised; > 0 exactly when the raw count is > 0)
ptprc_det <- tapply(FetchData(combined, vars = "Ptprc", layer = "data")[colnames(combined), 1] > 0,
                    combined$seurat_clusters, mean)
print(data.frame(cluster = names(ptprc_det),
                 Ptprc_detected = round(as.numeric(ptprc_det), 2),
                 selected = names(ptprc_det) %in% as.character(immune_clusters)))

immune <- subset(combined, idents = immune_clusters)

DefaultAssay(immune) <- "RNA"
immune <- NormalizeData(immune) |>
  FindVariableFeatures(nfeatures = 2000) |>
  ScaleData(vars.to.regress = "percent.mt") |>
  RunPCA(npcs = 30)

set.seed(HARMONY_SEED)
immune <- IntegrateLayers(immune,
                          method = HarmonyIntegration,
                          orig.reduction = "pca",
                          new.reduction  = "harmony")
immune <- immune |>
  FindNeighbors(reduction = "harmony", dims = 1:30) |>
  FindClusters(resolution = 0.2) |>          # immune subsets
  RunUMAP(reduction = "harmony", dims = 1:30)

print(DotPlot(immune, features = c(
  "Cd3d","Cd3e","Cd8a","Cd4",          # T cells
  "Foxp3","Il2ra",                      # Tregs
  "Cxcr5","Pdcd1","Il21",               # Tfh (a key finding in the paper)
  "Cd19","Ms4a1","Cd79a",               # B cells
  "Jchain","Mzb1","Sdc1",               # plasma cells
  "Nkg7","Ncr1","Klrb1c",               # NK
  "Lyz2","Csf1r","Adgre1","Cd68",       # macrophages/monocytes
  "Itgax","Flt3",                       # DC
  "S100a8","S100a9"                     # neutrophils
)) + RotatedAxis())

print(DimPlot(immune, group.by = "RNA_snn_res.0.2", label = TRUE) |
        FeaturePlot(immune, "Cd8a", label = TRUE))

print((FeaturePlot(immune, "Cd3d", label = TRUE) | FeaturePlot(immune, "Cd3e", label = TRUE)) /
        (FeaturePlot(immune, "Cd8a", label = TRUE) | FeaturePlot(immune, "Cd4", label = TRUE)))

immune <- JoinLayers(immune)                      # v5: needed to pull a single matrix
stopifnot("Bmp1" %in% rownames(immune))           # mouse = lowercase Bmp1

## ProjecTILs reference (mouse TIL atlas v1); downloaded to the working
## directory on first use (ref_TILAtlas_mouse_v1.rds, git-ignored)
ref.til <- load.reference.map()
ref.til <- UpdateSeuratObject(ref.til)            # migrate to current schema

Idents(immune) <- "seurat_clusters"

# 1. markers used to resolve the uncertain clusters (10/12/13/14)
print(DotPlot(immune, idents = c("10","12","13","14"), features = c(
  "Siglech","Bst2","Ly6c2",               # pDC
  "Jchain","Mzb1","Sdc1","Xbp1",          # plasma cells
  "Cd79a","Ms4a1","Cd3e",                 # B / T
  "Cpa3","Fcer1a","Gata2",                # mast / basophil
  "Mki67")) + RotatedAxis())
print(VlnPlot(immune, c("nCount_RNA","nFeature_RNA"),
              idents = c("3","10","5"), pt.size = 0))   # cluster 10 doublet check

# 2. manual map keyed to the res-0.2 immune clusters of the original run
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

dev.off()   # diagnostics PDF

saveRDS(immune, file.path(out_dir, "hollern_processed.rds"))
cat("Saved", file.path(out_dir, "hollern_processed.rds"), "\n")

## -----------------------------------------------------------------------------
## Reproducibility check against the deposited object (Zenodo copy)
## -----------------------------------------------------------------------------
dep_path <- file.path(data_dir, "hollern_processed.rds")
if (file.exists(dep_path)) {
  dep    <- readRDS(dep_path)
  common <- intersect(colnames(immune), colnames(dep))
  new_lab <- as.character(immune$cell_type_final[common])
  dep_lab <- as.character(dep$cell_type_final[common])
  agree  <- mean(new_lab == dep_lab, na.rm = TRUE)
  cat("\n== Comparison with the deposited object ==\n",
      "immune cells: new", ncol(immune), "| deposited", ncol(dep),
      "| shared", length(common), "\n")
  cat(sprintf("cell_type_final identical on %.2f%% of shared cells\n", 100 * agree))
  print(table(new = new_lab, deposited = dep_lab, useNA = "ifany"))
  if (length(common) != ncol(dep) || ncol(immune) != ncol(dep) || agree < 0.999)
    warning("The new object differs from the deposited one. Use OBJECT <- \"deposited\" ",
            "in hollern_analysis.R to reproduce the published results.")
  rm(dep); invisible(gc())
} else {
  message("No deposited object at ", dep_path, " - comparison skipped.")
}