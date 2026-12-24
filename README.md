# ECM_Remodelling

Analysis code for the single-cell RNA-seq analyses in:

> Manobla B, Haj-Shomaly J, Naky S, *et al.* **Immune checkpoint blockade induces extracellular matrix remodeling through cytotoxic T cells expressing BMP1.**

Processed data objects: Zenodo, [10.5281/zenodo.25288738](https://doi.org/10.5281/zenodo.25288738)

## Contents

| Script | Produces |
|---|---|
| `human_TNBC_Bassez/01_pseudobulk_DE_GSEA.R` | Fig 1B, Fig S1B, Tables S3–S4 |
| `human_TNBC_Bassez/02_FigS4_T_myeloid_subsets.R` | Fig S4A–G and associated tables |
| `human_TNBC_Bassez/03_Fig1A_FigS1A.R` | Fig 1A, Fig S1A |
| `mouse_TNBC_Hollern/hollern_make_object.R` | Annotated mouse immune object, built from the GEO files (optional) |
| `mouse_TNBC_Hollern/hollern_analysis.R` | Fig S1C and the tables behind Fig S1D–F |

## Data

No data are stored in this repository. Download the files and place them as below (`data/` and `results/` are git-ignored):

```
data/
├── Bassez/
│   ├── TNBC_1.rds                  # Zenodo
│   └── myeloid_subclustered.rds    # Zenodo
└── hollern/
    ├── hollern_processed.rds       # Zenodo
    └── GSM404258[5-8]_*.gz         # GEO; only needed for hollern_make_object.R
```

- **Human TNBC (Bassez *et al.*, *Nat Med* 2021):** raw data at EGA (EGAS00001004809). The processed count matrix is available from the Lambrechts lab (https://lambrechtslab.sites.vib.be/en/single-cell). `TNBC_1.rds` contains the immune cells of the 13 TNBC patients with paired pre- and on-treatment samples. Cell types were assigned with SingleR followed by manual curation.
- **Mouse TNBC (Hollern *et al.*, *Cell* 2019):** GEO GSE136206. `hollern_processed.rds` is the annotated immune object used for the published results.

## Usage

Run all scripts from the repository root.

1. Human TNBC, pseudobulk DE/GSEA and Fig S4. Run both in the same R session; script 02 reuses objects from 01 and sources it if they are missing:
   ```r
   source("human_TNBC_Bassez/01_pseudobulk_DE_GSEA.R")
   source("human_TNBC_Bassez/02_FigS4_T_myeloid_subsets.R")
   ```
   Output: `results/bassez/pseudobulk/`
2. Human TNBC, Fig 1A and Fig S1A:
   ```
   Rscript human_TNBC_Bassez/03_Fig1A_FigS1A.R
   ```
3. Mouse TNBC:
   ```
   Rscript mouse_TNBC_Hollern/hollern_analysis.R
   ```
   By default this uses the deposited object (`data/hollern/hollern_processed.rds`). `hollern_make_object.R` rebuilds the object from the GEO files. The clustering depends on Harmony's random initialisation, so a rebuild may not match the deposited object cell for cell. To reproduce the published results, use the deposited object.

## Requirements

R with Seurat (v5), edgeR, limma, clusterProfiler, enrichplot, GOSemSim, org.Hs.eg.db, org.Mm.eg.db, harmony, ProjecTILs (`remotes::install_github("carmonalab/ProjecTILs")`), dplyr, tidyr, stringr, ggplot2, ggrepel, ggpubr, patchwork, scales, plyr, Matrix and, optionally, ggh4x.

## Citation

If you use this code or data, please cite the paper above and the Zenodo record ([10.5281/zenodo.25288738](https://doi.org/10.5281/zenodo.25288738)).