# ECM_Remodelling

Analysis code for the single-cell RNA-seq parts of:

> Manobla B, Haj-Shomaly J, Naky S, *et al.* **Immune checkpoint blockade induces extracellular matrix remodeling through cytotoxic T cells expressing BMP1.**

The repository matches the manuscript draft of **12 Nov 2026** ("BMP1 ECM 121126"). The scripts have been assembled and checked for R syntax, but **not run** (see [Open issues](#open-issues)).

## Contents

| Script | Produces | Status |
|---|---|---|
| `human_TNBC_Bassez/01_build_object.R` | Bassez Seurat object: QC, clustering, immune selection, SingleR | Does not run as is (issues 2, 3) |
| `human_TNBC_Bassez/02_make_TNBC_immune_object.R` | `TNBC_1.rds` (immune cells, 13 TNBC patients) | **Placeholder: code missing** (issue 1) |
| `human_TNBC_Bassez/03_pseudobulk_DE_GSEA.R` | Fig 1B, Fig S1B, Tables S3–S4 | Edited (issues 5–8) |
| `human_TNBC_Bassez/04_FigS4_T_myeloid_subsets.R` | Fig S4A–G and its tables | Edited (issue 9) |
| `human_TNBC_Bassez/05_Fig1A_FigS1A.R` | Fig 1A, Fig S1A | Check (issue 12) |
| `mouse_TNBC_Hollern/hollern_analysis.R` | Fig S1C; tables behind Fig S1D–F | Check (issues 14–16) |
| — | Fig 6G (NSCLC, HNSCC) | **Code missing** (issue 4) |

## Data

None of the data are included. Put the files in place as below; `data/` and `results/` are git-ignored.

```
data/
├── Bassez/
│   ├── 1863-counts_cells_cohort1.rds            # count matrix, BIOKEY cohort 1 (Bassez et al. 2021)
│   └── 1872-BIOKEY_metaData_cohort1_web.csv     # cell metadata
└── Hollern_GSE136206/
    ├── GSM4042585_T11-Apobec-7daytreated.{matrix.mtx,barcodes.tsv,features.tsv}.gz
    ├── GSM4042586_T11-Apobec-Nottreated.{...}.gz
    ├── GSM4042587_KPB25Luv-7daytreated.{...}.gz
    └── GSM4042588_KPB25Luv-Nottreated.{...}.gz
```

- **Human TNBC:** Bassez *et al.*, *Nat Med* 2021; raw data EGA EGAS00001004809. The analysis starts from the authors' processed count matrix and metadata (file names above). The download URL still needs adding (issue 18).
- **Mouse TNBC:** Hollern *et al.*, *Cell* 2019; GEO GSE136206.
- **Fig 6G:** Liu *et al.*, *Nat Cancer* 2022 (GSE179994) and Luoma *et al.*, *Cell* 2022 (GSE200996). No code yet (issue 4).

## How to run

Run everything from the repository root.

1. `Rscript human_TNBC_Bassez/01_build_object.R` → `results/bassez/Bassez_Full_Obj_Annotated.rds`
2. `Rscript human_TNBC_Bassez/02_make_TNBC_immune_object.R` → `results/bassez/TNBC_1.rds` *(missing)*
3. In one R session, run `source("human_TNBC_Bassez/03_pseudobulk_DE_GSEA.R")` and then `source("human_TNBC_Bassez/04_FigS4_T_myeloid_subsets.R")` → `results/bassez/pseudobulk/`. Script 04 reuses objects and functions from 03, and sources 03 itself if they are missing.
4. `Rscript human_TNBC_Bassez/05_Fig1A_FigS1A.R` → `results/bassez/figures/`
5. `Rscript mouse_TNBC_Hollern/hollern_analysis.R` → `results/hollern/`

Packages: Seurat (v5), SingleR, celldex, SingleCellExperiment, edgeR, limma, clusterProfiler, enrichplot, GOSemSim, org.Hs.eg.db, org.Mm.eg.db, harmony, ProjecTILs (`remotes::install_github("carmonalab/ProjecTILs")`), dplyr, tidyr, stringr, ggplot2, ggrepel, ggpubr, patchwork, scales, plyr, Matrix, and ggh4x (optional). Versions: issue 17.

## Changes from the original scripts

| Repo file | Original file (lab folder "Chen Sharon") | Changes |
|---|---|---|
| `01_build_object.R` | `Final scripts for paper/TNBC_Object_From_Raw_Counts.R` | Relative paths; `View()`/`str()` commented out; `FIXME` comments added. No analysis code changed |
| `03_pseudobulk_DE_GSEA.R` | `Final scripts for paper/Reanalyzing_TNBC_scRNA_PB_NB_GSEA_17.R`, lines 1–1331 | Relative paths; `cond_levels`, `min_samples`, `gsea_minSize` (issues 5, 6); expanders block moved and switched off (issue 8) |
| `04_FigS4_T_myeloid_subsets.R` | same file, lines 1332–2120 | Sources 03 if needed; NES display follows `cond_levels` (issue 9) |
| `05_Fig1A_FigS1A.R` | `R for paper.R`, lines 633–690 and 731–786 | Only the Fig 1A and Supp Fig 1A blocks; relative paths; label check added |
| `hollern_analysis.R` | `holern et al/holern.R` | Relative paths; dead GSE124821 lines and `View()` removed; superseded first annotation block removed (issue 15) |

Not included, because they are not in the 12.11 draft or have been superseded: `R for paper (not final)` and the older copies currently on GitHub; `Bassez et al/scripts/*` (FigS15/16/17 drafts, condor pipeline, patient table); `shared_PB_edgeR_QL_GSEA_2.R`; earlier `Reanalyzing_TNBC_*` versions; and the Zhang, Yost, Bi, Pozniak and Alvarez analyses.

## Open issues

Each issue is labelled: **Missing** (code or file not available), **Won't run** (known error), **Changed** (edited here, needs a rerun to confirm), **Check** (may not match the manuscript), or **Housekeeping**.

1. **Missing: the code that makes `TNBC_1.rds`.** Scripts 03, 04 and 05 all read it, and no script in the project folder writes it. It needs to go from the 01 output (full object, all cell types and BC types) to immune cells of the 13 TNBC patients, with `patient_id`, `timepoint` (Pre/On), `expansion` (E/NE), `Idents_new6`, raw counts and the Fig 1A UMAP (23,530 cells). `02_make_TNBC_immune_object.R` is a placeholder that stops with an error.

2. **Missing: `human_TNBC_Bassez/label_fine_to_idents_new6.csv`**, the SingleR label → `Idents_new6` lookup read by 01. Also missing: the hand-edited `label.txt` that 01 writes, expects you to edit by hand, and reads back.

3. **Won't run: the SingleR/relabelling section of 01** (marked `FIXME` in the script).
   - `SingleR(mob_TNBC, …, clusters = immune$RNA_snn_res.0.4)`: the clusters vector covers all BC types but `mob_TNBC` holds TNBC cells only.
   - The HER2/ER calls use `RNA_snn_res.0.5`, which is never computed (only 0.4 is). `pred` is overwritten by each call, so the ER result is the one assigned.
   - `pred` (cluster level) is assigned to a cell-level column of the full object.
   - `table(obj$idents_new6)`: `obj` is undefined.
   - The column is created as `idents_new6`, but all later scripts use `Idents_new6`.
   - `RenameIdents` renames cluster 0 only.
   - The script uses `HumanPrimaryCellAtlasData()`, while the Supplementary Methods say Blueprint/ENCODE.
   - The script saves the full object, not the TNBC immune object (see issue 1).

4. **Missing: Fig 6G code** (BMP1 in CD8⁺ T cells by response; Liu NSCLC GSE179994, Luoma HNSCC GSE200996). The Code Availability statement covers only "the BRCA scRNA data". Decide whether Fig 6G belongs in this repository and, if so, add the code and widen the statement.

5. **Changed: contrast direction.** `cond_levels` was set back to `c("Pre","On")`, so the fitted coefficient is `conditionOn` (On − Pre) and positive logFC/NES means higher on treatment. The source file had `c("On","Pre")`, which reverses every sign and names the outputs `*_Pre_vs_On_*`. Evidence:
   - The Dec 2025 outputs are named `*_On_vs_Pre_*`, and the name is built from `cond_levels`.
   - Those outputs show CH25H at logFC +4.47, described in the text as induced on treatment.
   - `run_DE_GSEA_for_levels` carries the comment `# "conditionOn"`.

   **Verify:** a rerun should give 19 DEGs (FDR < 0.05) in all immune cells, with CH25H ≈ +4.47.

6. **Changed: filtering and GSEA settings.** `min_samples` 6 → 10 and `gsea_minSize` 15 → 5. Both runs behind the 12.11 draft used 10/5: the Dec 2025 main run, and the Nov 11 2026 run that made Fig S4 (output files tagged `minSamples10`, `minGSSize5`). The 6/15 in the source file comes from a later run (Nov 15–17, after the 12.11 draft).

7. **Check: pathway counts are not exactly reproducible.**
   - The 12.11 text says 21 significant GO terms in all immune cells and "3/33" in macrophages. The Dec 29 2025 output gives 19 and 3/61. None of the saved outputs I checked matches 21.
   - `gseGO` runs without a seed and with default permutations, so borderline terms change between runs. To fix this, add a seed and more permutations (the 22.11 rerun used `nPermSimple = 100000`, `sampleSize = 1001`, `eps = 0` and a fixed seed), then update the text to the new counts.
   - The ECM regex used for the summary column `n_sig_pathways_ecm`, `"(extracellular|collagen|ecm|matrix)"`, misses "external encapsulating structure organization". The summary therefore counts 3 ECM terms in all immune cells, while the text names 4.

8. **Changed: expanders (E vs NE) analyses moved and switched off** (`RUN_E_VS_NE <- FALSE`, section 12 of 03). In the source file this block sat between sections 8 and 9 and set `target_group_col <- "Idents_new6_collapsed"`. Sections 9–10 then looked for the T-cell subsets in a column that doesn't contain them, so the per-T-subset, pooled-T, CD8_all and CD4_all runs were skipped. The 12.11 draft does not use E vs NE. If a reviewer response needs it, set the flag to TRUE.

9. **Changed: Fig S4 display.** The Fig S4 code was written for `c("On","Pre")` and negated NES for display. It now negates only if `cond_levels` is `c("On","Pre")`, and the axis label is always "NES (On − Pre)". The stored NES in its tables is now On − Pre. **Verify** that panel G looks the same as the figure in the 12.11 draft.

10. **Check: which manuscript version is submitted.** The 22.11 draft differs from 12.11 in several ways:
    - 50 significant terms instead of 21.
    - GO gene sets of 5–1,000 genes, 100,000 permutations and a fixed seed.
    - Tables S3/S9 marked "final run 21 Nov 2026 (ECM_rerun_hiprec_5to1000)".
    - A pooled CD8/CD4 analysis in place of the subset-level one.

    The script and output folder of that 21.11 run were not found. If 22.11 is submitted, this repository has to be updated to match it.

11. **Check: Harmony is optional in 04.** `ADD_USE_HARMONY` silently falls back to no integration if `harmony` isn't installed, which changes the myeloid subclusters. Install `harmony`. (`ggh4x` only affects facet-strip colours.)

12. **Check: Fig 1A / Fig S1A (05).**
    - The broad-label mapping is applied to the object's active identity, which must be `Idents_new6`.
    - The mapping uses `"DC"`, but 03 lists the level as `"DC."`. If the object has `"DC."`, dendritic cells come out uncoloured in Fig 1A and as a separate facet in Fig S1A (05 warns if so).
    - Fig S1A uses `stat_compare_means()` defaults: an unpaired Wilcoxon test over all patients in the object. Fig S4 uses a paired test on paired patients. Check that the legend matches.

13. **Check: Fig 1B** is the GSEA treeplot that 03 writes for all cells (`GSEA_Treeplot_All_cells`). Confirm that the number of terms and the clustering match the figure. The "Fig1B" in `R for paper.R` is an older single-cell Wilcoxon volcano and was not included.

14. **Missing: plotting code for Hollern Fig S1D–F** (volcano, GSEA dot plots). `hollern_analysis.R` writes the tables these are drawn from (`tiered_DE/DE_immune.csv`, `GSEA_immune.csv`, `GSEA_CD8.csv`) plus treeplots, but not the plots themselves.

15. **Check: Hollern cluster IDs are hard-coded.** The immune clusters at resolution 0.4, the resolution-0.2 `celltype_map` and the T clusters `1/2/4/5/9` fed to ProjecTILs all depend on the exact clustering, and package updates can renumber clusters. The first annotation attempt (map keyed to the wrong clustering, ProjecTILs on clusters 3/6/7/13) was removed, since the later block overwrote its output. Consider depositing `hollern_processed.rds` (e.g. on Zenodo) so the annotation can be reproduced exactly.

16. **Check: Hollern accession.** The script reads GSM4042585–GSM4042588, and the draft cites GSE136206. Confirm that these samples belong to that series.

17. **Housekeeping: software versions.** The Supplementary Methods (taken from the 22.11 draft; the 12.11 supplement was not reviewed) give:
    - Human analysis: R 4.3.2, Seurat 5.0.1, SingleR 2.4.1, clusterProfiler 4.10.1, org.Hs.eg.db 3.18.0, ggplot2 3.5.0.
    - Mouse analysis: R 4.5.1, ProjecTILs 3.7.0, clusterProfiler 4.16.0, org.Mm.eg.db 3.21.0, TIL atlas mouse v1.

    Add `sessionInfo()` output or an `renv.lock` for each.

18. **Housekeeping: data sources.** Add the download URL for the Bassez processed count matrix and metadata files.

19. **Housekeeping: license.** None has been chosen yet.

20. **Housekeeping: manuscript and GitHub.**
    - The Code Availability statement has "it's" for "its" and links to `tree/main`. A tagged release or a Zenodo DOI is more stable.
    - Delete the three old files currently on GitHub when uploading this version.

21. **Not tested.** All scripts parse in R 4.3.3, but none was executed (no data were available while assembling the repository).
