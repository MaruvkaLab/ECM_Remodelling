library(Seurat)
library(ggplot2)       
library(SingleR)
library(celldex)      
library(SingleCellExperiment)

### Set the pathway of the files of the data###
setwd("C:/Users/stavnaky/Desktop/Chen Sharon")
### Read the data from the folders contain file of bacrodes, features and matrix, and create the seurat object###
raw <- readRDS("1863-counts_cells_cohort1.rds")
data <- list()
folders <- list.dirs(path = getwd(), full.names = TRUE, recursive = FALSE)
file_names <- list()
file_names<- append(file_names,c("A","B","C1","C2","CK","E","F","G","H","J","K","L","M","N","O","P","Q","R","S1","S2","SK1","SK2","T","U","W"))

for (k in 1:length(folders)){
  
  data[[k]]<-Read10X(folders[k])
  
}

objects<-list()

for (m in 1:length(folders)){
  
  objects[[m]]<-CreateSeuratObject(data[[m]], min.cells=3,min.features = 200) }
### Add the name of each patient to the corresponding data###
for (i in 1:25) {
  objects[[i]]$orig.ident <- file_names[i]
}
num_list <- list()
for (i in 2:25){
  num_list <- append(num_list,i)
}
list_of_obj <- list()

### Merge all of the seurat object files of all the patients###
SeuratObjectmerge <- merge(x=objects[[1]], y=c(objects[[2]],objects[[3]],objects[[4]],objects[[5]],objects[[6]],objects[[7]],objects[[8]],objects[[9]],objects[[10]],objects[[11]],objects[[12]],objects[[13]],objects[[14]],objects[[15]],objects[[16]],objects[[17]],objects[[18]],objects[[19]],objects[[20]],objects[[21]],objects[[22]],objects[[23]],objects[[24]],objects[[25]])) 
### Filtering and dividing the data###
# QC tests
View(SeuratObjectmerge@meta.data)

SeuratObjectmerge[["percent.mt"]] <- PercentageFeatureSet(SeuratObjectmerge, pattern = "^MT-")
View(SeuratObjectmerge@meta.data)

VlnPlot(SeuratObjectmerge, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
FeatureScatter(SeuratObjectmerge, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  geom_smooth(method = 'lm')

# Filteration, change the cat off according to the data. 
SeuratObjectmerge <- subset(SeuratObjectmerge, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & 
                              percent.mt < 5)


# Normalize data

SeuratObjectmerge <- NormalizeData(SeuratObjectmerge)
str(SeuratObjectmerge)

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

str(SeuratObjectmerge)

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
View(SeuratObjectmerge@meta.data)

DimPlot(SeuratObjectmerge, group.by = "RNA_snn_res.0.4", label = TRUE)

# setting identity of clusters
Idents(SeuratObjectmerge)
Idents(SeuratObjectmerge) <- "RNA_snn_res.0.4"
Idents(SeuratObjectmerge)

# non-linear dimensional reduction 
SeuratObjectmerge <- RunUMAP(SeuratObjectmerge, dims = 2:15)
DimPlot(SeuratObjectmerge, group.by = "RNA_snn_res.0.4", label = TRUE,reduction="umap")

# individual clusters
DimPlot(SeuratObjectmerge, reduction = "umap")



# Filter the Triple negative breast cancer pateint 
TNBC <- SeuratObjectmerge[,SeuratObjectmerge$BC_type=="TNBC"]

# In a similar way, we will filter out all the cells that are not immune cells and remain with only the immune cells.
# Based on the metadata of the article from which the data was taken 
TNBC <- TNBC[,TNBC_1$cellType!=c("Tumor cells","Fibroblast","Endotilial")] 


#Identify the cells using SingleR

mob <- as.SingleCellExperiment(DietSeurat(SeuratObjectmerge))

ref <- HumanPrimaryCellAtlasData()

pred <- SingleR(mob,ref = ref, labels = ref$label.fine,check.missing = T)

plotScoreHeatmap(pred,clusters = SeuratObjectmerge$RNA_snn_res.0.5, order.by = "clusters")

SeuratObjectmerge$label.fine <- pred$pruned.labels

#export and read label.fine

me <- SeuratObjectmerge$label.fine
write.table(me,"label.txt",sep = "\t",quote = F)

#after changing the labels
metadata <- read.table("label.txt",header = T,sep = "\t")

SeuratObjectmerge$label.clean <- metadata$label

# After combining the two ways to determine the type of cluster, change the name of the cluster 
SeuratObjectmerge<- RenameIdents(SeuratObjectmerge, `0` = 'T cells')
SeuratObjectmerge$Idents <- Idents(SeuratObjectmerge)

# save and analyse, change the pathway
saveRDS(SeuratObjectmerge, file = "TNBC_1.rds")
