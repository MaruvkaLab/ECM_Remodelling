# ECM_Remodelling

Analysis code for the single-cell RNA-seq parts of:

> Manobla B, Haj-Shomaly J, Naky S, *et al.* **Immune checkpoint blockade induces extracellular matrix remodeling through cytotoxic T cells expressing BMP1.**

## Contents

| Script | Produces |
|---|---|
| `human_TNBC_Bassez/01_pseudobulk_DE_GSEA.R` | Fig 1B, Fig S1B, Tables S3–S4 |
| `human_TNBC_Bassez/02_FigS4_T_myeloid_subsets.R` | Fig S4A–G and its tables |
| `human_TNBC_Bassez/03_Fig1A_FigS1A.R` | Fig 1A, Fig S1A |
| `mouse_TNBC_Hollern/hollern_make_object.R` | Annotated Hollern immune object, built from the GEO files |
| `mouse_TNBC_Hollern/hollern_analysis.R` | Fig S1C; tables behind Fig S1D–F |

## Data

None of the data are included. Put the files in place as below; `data/` and `results/` are git-ignored.

```
data/
├── Bassez/
│   ├── TNBC_1.rds                  # annotated immune cells, 13 TNBC patients (Zenodo)
│   └── myeloid_subclustered.rds    # myeloid subclusters behind Fig S4 (Zenodo)
└── hollern/
    ├── GSM4042585_T11-Apobec-7daytreated.{matrix.mtx,barcodes.tsv,features.tsv}.gz
    ├── GSM4042586_T11-Apobec-Nottreated.{...}.gz
    ├── GSM4042587_KPB25Luv-7daytreated.{...}.gz
    ├── GSM4042588_KPB25Luv-Nottreated.{...}.gz
    └── hollern_processed.rds       # annotated immune object behind the published results (Zenodo)
```

- **Human TNBC:** Bassez *et al.*, *Nat Med* 2021; raw data EGA EGAS00001004809. `TNBC_1.rds` was built from the authors' processed count matrix; cell types were assigned with SingleR followed by manual curation.
- **Mouse TNBC:** Hollern *et al.*, *Cell* 2019; GEO GSE136206.

## How to run

Run everything from the repository root.

1. In one R session: `source("human_TNBC_Bassez/01_pseudobulk_DE_GSEA.R")`, then `source("human_TNBC_Bassez/02_FigS4_T_myeloid_subsets.R")` → `results/bassez/pseudobulk/`. Script 02 reuses objects from 01 and sources 01 itself if they are missing.
2. `Rscript human_TNBC_Bassez/03_Fig1A_FigS1A.R` → `results/bassez/figures/`
3. `Rscript mouse_TNBC_Hollern/hollern_make_object.R` → `results/hollern/hollern_processed.rds` (optional; see To do 5)
4. `Rscript mouse_TNBC_Hollern/hollern_analysis.R` → `results/hollern/`

Packages: Seurat (v5), edgeR, limma, clusterProfiler, enrichplot, GOSemSim, org.Hs.eg.db, org.Mm.eg.db, harmony, ProjecTILs (`remotes::install_github("carmonalab/ProjecTILs")`), dplyr, tidyr, stringr, ggplot2, ggrepel, ggpubr, patchwork, scales, plyr, Matrix, and ggh4x (optional).

The Bassez scripts were run end to end on 17.12.2026 and reproduce the December 2025 analysis exactly (19 DEGs and 19 GO BP terms in all immune cells; CH25H log2FC +4.47).

## Changes from the original scripts

| Repo file | Original file (lab folder "Chen Sharon") | Changes |
|---|---|---|
| `01_pseudobulk_DE_GSEA.R` | `Final scripts for paper/Reanalyzing_TNBC_scRNA_PB_NB_GSEA_17.R`, lines 1–1331 | `cond_levels` set to `c("Pre","On")` so results are On − Pre; `min_samples` 10 and `gsea_minSize` 5 (the settings of the runs behind the submitted figures); the expanders (E vs NE) block moved to the end and switched off (`RUN_E_VS_NE`), because in its original position it made sections 9–10 skip the T-cell runs |
| `02_FigS4_T_myeloid_subsets.R` | same file, lines 1332–2120 | Sources 01 if needed; NES display follows `cond_levels` |
| `03_Fig1A_FigS1A.R` | `R for paper.R`, lines 633–690 and 731–786 | Only the Fig 1A and Supp Fig 1A blocks; label check added |
| `hollern_make_object.R`, `hollern_analysis.R` | `holern et al/holern.R` | Split into object building and analysis; superseded first annotation block removed; Harmony seeded; check against the deposited object added |

## Known differences from the submitted manuscript

Running this code gives the following, which differ from numbers in the submitted text:

- **All immune cells, GO BP GSEA:** 19 significantly altered terms (text: 21). The four ECM terms named in the text are all reproduced (NES ≈ −2.07).
- **Macrophages, GO BP GSEA:** 61 significant terms, 3 of them ECM-related (text: 3/33).
- **ECM term count in the summary table** (`n_sig_pathways_ecm`): 3 for all immune cells, because the regex used for that column does not match "external encapsulating structure organization"; the text names 4.

All DE results are reproduced exactly (e.g. 19 DEGs in all immune cells, CH25H log2FC +4.47).

## To do

**Scripts**

1. **`01_pseudobulk_DE_GSEA.R`:** delete `setwd("C:/Users/stavnaky/ECM_Remodelling")` and set `tnbc_rds_path <- "data/Bassez/TNBC_1.rds"` (it now points to the Chen Sharon folder).
2. **`03_Fig1A_FigS1A.R`:** change `readRDS("results/bassez/TNBC_1.rds")` to `data/Bassez/TNBC_1.rds`.
3. **`02_FigS4_T_myeloid_subsets.R`:** load `myeloid_subclustered.rds` from `data/Bassez/` when it exists (it now looks only in `results/bassez/pseudobulk/FigS4_addendum/` and otherwise re-clusters).
4. **Script headers and comments:** they still use the old file names (03/04/05), say `TNBC_1.rds` comes "from 02, MISSING", and cite "README issue N" numbers that no longer exist.
5. **Hollern object:** rebuilding from GEO does not reproduce the deposited object. The 21.12 run of `hollern_make_object.R` gives different cell counts per tier (e.g. CD8 in the untreated T11-Apobec tumour: 244 vs 351), because Harmony's random start changes the clustering and the hard-coded cluster IDs then point at different cells. Set `OBJECT <- "deposited"` in `hollern_analysis.R`, rerun it, and say in this README that the published results come from the deposited object.
6. **Hollern Fig S1D–F:** add the plotting code (volcano from `tiered_DE/DE_immune.csv`; GO dot plots from `GSEA_immune.csv` and `GSEA_CD8.csv`).
7. **Hollern Fig S1C–F:** decide with Yosi whether to state here that the submitted panels were drawn before the 16.11 annotation fix.

**Checks against the submitted figures**

8. **Fig S4 panel G:** compare with the submitted figure (the NES display was adapted to the new `cond_levels`).
9. **Fig 1A / Fig S1A:**
   - The broad-label mapping uses the object's active identity, which must be `Idents_new6`.
   - Dendritic cells may be labelled `"DC."` in the object while the mapping uses `"DC"` (the script warns if so).
   - Fig S1A uses an unpaired Wilcoxon test over all patients; check that the legend matches.
10. **Fig 1B:** confirm that `GSEA_Treeplot_All_cells` matches the figure (number of terms, clustering).
11. **Hollern accession:** confirm that GSM4042585–GSM4042588 belong to GSE136206.

**Zenodo, release and housekeeping**

12. **Zenodo data record:** upload `TNBC_1.rds`, `myeloid_subclustered.rds` and the deposited `hollern_processed.rds` with an `md5sums.txt`, reserve the DOI and add it to the Data section.
13. **Data sources:** add the download URL of the Bassez processed count matrix that `TNBC_1.rds` was built from.
14. **Software versions:** add `sessionInfo()` output or an `renv.lock` for the human and mouse analyses.
15. **License:** choose one and add a `LICENSE` file.
16. **Release:** tag a GitHub release and archive it on Zenodo for a code DOI.