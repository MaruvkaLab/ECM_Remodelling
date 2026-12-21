## =============================================================================
## 05_Fig1A_FigS1A.R
## Bassez TNBC cohort: Fig 1A (UMAP of immune cell types) and Fig S1A (cell-type
## abundance per patient, Pre vs On).
##
## Source file: "R for paper.R" (Jan 2026), lines 633-690 (Fig 1A) and
## 731-786 (Supp Fig 1A). Everything else in that file (old single-cell
## Wilcoxon "Fig1B" volcano, Fig 3 code, exploratory analyses) is not included.
## Run from the repository root.
##
## Input : results/bassez/TNBC_1.rds   (from 02, MISSING - README issue 1)
## Output: results/bassez/figures/Fig1A.*, FigS1A.*
##
## Changes from the source file: relative paths, output names, the
## library() calls reduced to the ones these blocks use, a label check added.
## =============================================================================

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)    # stat_compare_means
## plyr must be installed (plyr::mapvalues below) but is NOT attached:
## library(plyr) after dplyr would mask summarise()/mutate() and break Fig S1A.

fig_dir <- "results/bassez/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS("results/bassez/TNBC_1.rds")

## The mapping below is applied to the object's ACTIVE identity, as in the
## source file. It must be Idents_new6 (README issue 12).
print(table(Idents(obj)))

## ---------------------------------------------------------------------------
## Fig 1A
## ---------------------------------------------------------------------------
# Rename clusters

# Define the mapping from fine clusters to broader categories
new_cluster_ids <- c(
  "CD4_effector_memory" = "T cells",
  "CD8_effector_memory" = "T cells",
  "Activated_CD8"       = "T cells",
  "TH1_CD4"             = "T cells",
  "B_plasma_cell"       = "Plasma cells",
  "B_memory"            = "B cells",
  "Macrophages"         = "Macrophages",
  "Monocyte"            = "Monocytes",
  "DC"                  = "DCs"
)

# Create a new identity class with these broader labels
obj$celltype_broad <- plyr::mapvalues(
  x = Idents(obj),
  from = names(new_cluster_ids),
  to = new_cluster_ids
)

n <- length(unique(obj$celltype_broad))
# colors <- RColorBrewer::brewer.pal(n, "Set3")  # or use other palette names like "Paired", "Dark2"
custom_colors <- c(
    "T cells" = "#1f77b4",
    "B cells" = "#ff7f0e",
    "Macrophages" = "#2ca02c",
    "Monocytes" = "#d62728",
    "DCs" = "#9467bd",
    "Plasma cells" = "#8c564b"
  )
p <- DimPlot(obj, group.by = "celltype_broad", label = TRUE, repel = TRUE,
             label.size = 4, label.box = TRUE, pt.size = 0.8)

# Now modify label box fill
p <- p + theme(
  legend.text = element_text(size = 18),
  axis.text.x = element_text(size = 14),  # enlarge x-axis ticks
  axis.text.y = element_text(size = 14),   # enlarge y-axis ticks
  axis.title.x = element_text(size = 16),
  axis.title.y = element_text(size = 16)
) +
  scale_fill_manual(values = rep("white", length(unique(Idents(obj)))))+
  ggtitle("")+
  scale_color_manual(values = custom_colors)

  ggsave(file.path(fig_dir, "Fig1A.png"), plot = p, width = 8, height = 6, dpi = 1200)
  ggsave(file.path(fig_dir, "Fig1A.pdf"), plot = p, width = 8, height = 6, dpi = 1200)
  
  # scale_color_manual(values = c(
  #   "T cells" = "#1f77b4",
  #   "B cells" = "#ff7f0e",
  #   "Macrophages" = "#2ca02c",
  #   "Monocytes" = "#d62728",
  #   "DCs" = "#9467bd",
  #   "Plasma cells" = "#8c564b"
  # ))

## Labels not covered by the mapping (e.g. "DC." instead of "DC") would appear
## uncoloured in Fig 1A and as their own facet in Fig S1A (README issue 12).
unmapped <- setdiff(unique(as.character(obj$celltype_broad)), names(custom_colors))
if (length(unmapped)) warning("celltype_broad labels without a colour: ",
                              paste(unmapped, collapse = ", "))

## ---------------------------------------------------------------------------
## Fig S1A
## ---------------------------------------------------------------------------
  
  # Get the data with celltype_broad and timepoint
  Idents(obj) = "celltype_broad"
  df <- obj@meta.data %>%
    select(celltype_broad, timepoint) %>%
    group_by(celltype_broad, timepoint) %>%
    summarise(count = n(), .groups = "drop") %>%
    group_by(celltype_broad) %>%
    mutate(percentage = 100 * count / sum(count))

  meta <- obj@meta.data %>%
    select(patient_id, timepoint, celltype_broad)
  
  # Remove NA values in celltype_broad (if any)
  meta <- meta %>% filter(!is.na(celltype_broad))
  
  # Count cells per patient per cell type
  cell_counts <- meta %>%
    group_by(patient_id, timepoint, celltype_broad) %>%
    summarise(count = n(), .groups = "drop")
  
  # Total number of cells per patient
  total_counts <- meta %>%
    group_by(patient_id, timepoint) %>%
    summarise(total = n(), .groups = "drop")
  
  # Join and compute percentages
  df <- left_join(cell_counts, total_counts,
                  by = c("patient_id", "timepoint")) %>%
    mutate(percentage = 100 * count / total)
  
  # View
  head(df)
  
  df$timepoint <- factor(df$timepoint,levels=c("Pre","On"))
  
  p<-ggplot(df, aes(x = timepoint, y = percentage, color = timepoint)) +
    geom_violin(scale = "width", trim = TRUE) +
    geom_jitter(width = 0.15, size = 1, alpha = 0.7) +
    geom_boxplot(width = 0.1, color = "black", outlier.colour = NA) +
    theme_bw(base_size = 17) +
    labs(y = "Percentage of cells per patient",
         x = "Cell Type",
         fill = "Timepoint",
         color = "Timepoint") +  # ensure the color legend is labeled
    theme(axis.text.x = element_text(angle = 0)) +
    facet_wrap(~celltype_broad) +
    ## CHECK (README issue 12): default = unpaired Wilcoxon, all patients in the object
    stat_compare_means(label.y = 80) +
    guides(color = guide_legend(override.aes = list(
      shape = 16,    # solid circle
      size = 1,      # increase size
      linetype = 1   # remove line (if line appears)
    )))
  ggsave(file.path(fig_dir, "FigS1A.pdf"), plot = p, width = 10, height = 8, dpi = 600)
  ggsave(file.path(fig_dir, "FigS1A.png"), plot = p, width = 10, height = 8, dpi = 600)
  
