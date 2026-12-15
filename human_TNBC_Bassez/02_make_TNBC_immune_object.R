## =============================================================================
## 02_make_TNBC_immune_object.R   *** MISSING - README issue 1 ***
##
## Expected to turn results/bassez/Bassez_Full_Obj_Annotated.rds (output of 01)
## into results/bassez/TNBC_1.rds, the object every later Bassez script reads:
##   - immune cells only (23,530 cells per Fig 1A)
##   - TNBC patients only (13 patients)
##   - metadata columns used downstream: patient_id, timepoint ("Pre"/"On"),
##     expansion ("E"/"NE"), Idents_new6 (CD8_effector_memory, Activated_CD8,
##     TH1_CD4, CD4_effector_memory, Macrophages, Monocyte, DC, B_memory,
##     B_plasma_cell), label.fine
##   - RNA assay with raw counts (pseudobulk sums the counts layer)
##   - the UMAP shown in Fig 1A
## No script in the project folder writes TNBC_1.rds.
## =============================================================================

stop("02_make_TNBC_immune_object.R is a placeholder: the code that produced ",
     "TNBC_1.rds is missing (README issue 1).")
