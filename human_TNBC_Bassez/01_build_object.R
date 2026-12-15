## =============================================================================
## 01_build_object.R
## Bassez et al. (BIOKEY cohort 1): build the Seurat object, QC, clustering,
## immune-cell selection and SingleR annotation.
##
## Source file: "Final scripts for paper/TNBC_Object_From_Raw_Counts.R"
## Run from the repository root.
##
## Input : data/Bassez/1863-counts_cells_cohort1.rds
##         data/Bassez/1872-BIOKEY_metaData_cohort1_web.csv
##         human_TNBC_Bassez/label_fine_to_idents_new6.csv   (MISSING, README issue 2)
## Output: results/bassez/Bassez_Full_Obj_Annotated.rds
##
## WARNING: this script does NOT run end-to-end as it stands. The SingleR /
## relabelling section has known errors, marked "FIXME (README issue 3)".
## Changes from the source file: relative paths; View()/str() calls commented
## out; FIXME comments added. No analysis code was changed.
## =============================================================================

dir.create("results/bassez", recursive = TRUE, showWarnings = FALSE)

library(Seurat)
library(ggplot2)       
library(SingleR)
library(celldex)      
library(SingleCellExperiment)
data <- readRDS("data/Bassez/1863-counts_cells_cohort1.rds")

#read meta data
meta <- read.csv("data/Bassez/1872-BIOKEY_metaData_cohort1_web.csv")
SeuratObjectmerge <- CreateSeuratObject(counts= data,meta.data = meta,project="Bassez")

# View(SeuratObjectmerge@meta.data)

SeuratObjectmerge[["percent.mt"]] <- PercentageFeatureSet(SeuratObjectmerge, pattern = "^MT-")
# View(SeuratObjectmerge@meta.data)

VlnPlot(SeuratObjectmerge, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
FeatureScatter(SeuratObjectmerge, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  geom_smooth(method = 'lm')

# Filteration, change the cat off according to the data. 
SeuratObjectmerge <- subset(SeuratObjectmerge, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & 
                              percent.mt < 5)


# Normalize data

SeuratObjectmerge <- NormalizeData(SeuratObjectmerge)
# str(SeuratObjectmerge)

# 4. Identify highly variable features
SeuratObjectmerge <- FindVariableFeatures(SeuratObjectmerge, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(SeuratObjectmerge), 10)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(SeuratObjectmerge)
LabelPoints(plot = plot1, points = top10)

# Scaling 
all.genes <- rownames(SeuratObjectmerge)
SeuratObjectmerge <- ScaleData(SeuratObjectmerge)


# Perform Linear dimensional reduction
SeuratObjectmerge <- RunPCA(SeuratObjectmerge, features = VariableFeatures(object = SeuratObjectmerge))

# visualize PCA results
print(SeuratObjectmerge[["pca"]], dims = 1:5, nfeatures = 5)
DimHeatmap(SeuratObjectmerge, dims = 1, cells = 500, balanced = TRUE)


# determine dimensionality of the data
ElbowPlot(SeuratObjectmerge)

# Clustering 
SeuratObjectmerge <- FindNeighbors(SeuratObjectmerge, dims = 2:15)

# understanding resolution
SeuratObjectmerge <- FindClusters(SeuratObjectmerge, resolution = c(0.4))
# View(SeuratObjectmerge@meta.data)

DimPlot(SeuratObjectmerge, group.by = "RNA_snn_res.0.4", label = TRUE)

# setting identity of clusters
Idents(SeuratObjectmerge) <- "RNA_snn_res.0.4"

# non-linear dimensional reduction 
SeuratObjectmerge <- RunUMAP(SeuratObjectmerge, dims = 2:15)
DimPlot(SeuratObjectmerge, group.by = "RNA_snn_res.0.4", label = TRUE,reduction="umap")

# individual clusters
DimPlot(SeuratObjectmerge, reduction = "umap")

# Filter the Triple negative breast cancer pateint 
# TNBC <- SeuratObjectmerge[,SeuratObjectmerge$BC_type=="TNBC"]

# In a similar way, we will filter out all the cells that are not immune cells and remain with only the immune cells.
# Based on the metadata of the article from which the data was taken 
immune <- SeuratObjectmerge[,SeuratObjectmerge$cellType %in% c("T_cell","B_cell","pDC","Mast_cell","Myeloid_cell")]


#Identify the cells using SingleR
## FIXME (README issue 3): Supplementary Methods say SingleR with the Blueprint/ENCODE
## reference; the code below uses HumanPrimaryCellAtlasData().

DefaultAssay(immune) <- "RNA"
immune[["RNA"]] <- JoinLayers(immune[["RNA"]])

# verify you now have single layers
Layers(immune[["RNA"]])         # should be "counts" and "data" (not counts.1, counts.2, ...)

mob <- as.SingleCellExperiment(DietSeurat(immune))

ref <- HumanPrimaryCellAtlasData()
gc()
mob_TNBC <- mob[, mob$BC_type == "TNBC"]   # or subset the Seurat object before conversion
mob_HER2 <- mob[, mob$BC_type == "HER2+"]   # or subset the Seurat object before conversion
mob_ER <- mob[, mob$BC_type == "ER+"]   # or subset the Seurat object before conversion
## FIXME (README issue 3): `clusters` is taken from `immune` (all BC types) but
## mob_TNBC holds TNBC cells only -> length mismatch. RNA_snn_res.0.5 (HER2/ER
## calls) does not exist (only res 0.4 is computed), and `pred` is overwritten
## by each call, so the last (ER) result is what gets assigned below.
pred <- SingleR(mob_TNBC, ref = ref, labels = ref$label.fine,
                clusters = immune$RNA_snn_res.0.4)
pred <- SingleR(mob_HER2, ref = ref, labels = ref$label.fine,
                clusters = SeuratObjectmerge$RNA_snn_res.0.5)
pred <- SingleR(mob_ER, ref = ref, labels = ref$label.fine,
                clusters = SeuratObjectmerge$RNA_snn_res.0.5)


# pred <- SingleR(mob,ref = ref, labels = ref$label.fine,check.missing = T)

plotScoreHeatmap(pred,clusters = SeuratObjectmerge$RNA_snn_res.0.5, order.by = "clusters")

## FIXME (README issue 3): cluster-level `pred` assigned to a cell-level column of
## the full object (all cell types, all BC types).
SeuratObjectmerge$label.fine <- pred$pruned.labels

library(Seurat)
library(dplyr)

# ---- 1. Build the label.fine -> idents_new6 lookup from the cross-tab CSV ----
## FIXME (README issue 2): this file is not in the repository.
ct <- read.csv("human_TNBC_Bassez/label_fine_to_idents_new6.csv", row.names = 1, check.names = FALSE)

# For each label.fine (row), pick the idents_new6 (column) with the most cells
lookup <- setNames(colnames(ct)[max.col(ct, ties.method = "first")], rownames(ct))

# Inspect the mapping if you want
print(lookup)

# ---- 2. Apply to a Seurat object ----
# Assumes label.fine is a column in obj@meta.data (e.g. from SingleR)
labs <- as.character(SeuratObjectmerge$label.fine)

mapped <- lookup[labs]
n_unmapped <- sum(is.na(mapped))
if (n_unmapped > 0) {
  warning(n_unmapped, " cells had label.fine values not in the lookup; set to NA. ",
          "Unmapped labels: ",
          paste(unique(labs[is.na(mapped)]), collapse = ", "))
}

## FIXME (README issue 3): downstream scripts use `Idents_new6` (capital I).
SeuratObjectmerge$idents_new6 <- factor(mapped, levels = colnames(ct))

# Optionally make it the active identity
Idents(SeuratObjectmerge) <- "idents_new6"

## FIXME (README issue 3): `obj` is undefined here (should be SeuratObjectmerge).
table(obj$idents_new6, useNA = "ifany")
#export and read label.fine

me <- SeuratObjectmerge$label.fine
## FIXME (README issue 3): manual step - label.txt was edited by hand between the
## write and the read below. The edited file is not in the repository.
write.table(me,"results/bassez/label.txt",sep = "\t",quote = F)

#after changing the labels
metadata <- read.table("results/bassez/label.txt",header = T,sep = "\t")

SeuratObjectmerge$label.clean <- metadata$label

# After combining the two ways to determine the type of cluster, change the name of the cluster 
## FIXME (README issue 3): renames cluster 0 only.
SeuratObjectmerge<- RenameIdents(SeuratObjectmerge, `0` = 'T cells')
SeuratObjectmerge$Idents <- Idents(SeuratObjectmerge)

# Saves the FULL object (all cell types, all BC types). The TNBC immune object
# used downstream (TNBC_1.rds) is made in 02 (MISSING, README issue 1).
saveRDS(SeuratObjectmerge, file = "results/bassez/Bassez_Full_Obj_Annotated.rds")