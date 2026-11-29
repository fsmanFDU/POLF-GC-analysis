# Analysis inputs

Use repository-relative paths unless an environment variable supplies the input path. See [Data availability](../README.md#data-availability) for access to participant-linked metadata. Keep the authorized CSV files outside this checkout.

## Clinical endpoints

Place the study supplementary workbook at `data/clinical/supplementary_tables.xlsx` or set `POLF_SUPP_XLSX` to its path. To calculate survival and follow-up, set `POLF_FOLLOWUP_CSV` to the adjudicated mITT CSV. Use one row per participant, with `patient,first_dose_date,last_followup_date,progression_date,efs_progression_date,death_date`. Use ISO dates and leave non-events blank. The cutoff is 2026-11-10 by default.

## Bulk RNA-seq

- `data/bulk/stringtie_tpm.tsv` with unique human `gene_symbol` in the first column and sample IDs in the remaining columns. Use the corresponding unnormalized integer matrix at `data/bulk/raw_counts.tsv` for Fig. 4c,d.
- Set `POLF_BULK_SAMPLE_SHEET` to the authorized bulk metadata CSV. Required columns are `sample,patient,condition,tissue,timepoint,response,Lauren`. Use one row per specimen with IDs matching the expression columns. `condition` is one of `tissue_BN`, `tissue_AN`, `PBMC_BN`, or `PBMC_AN`, and `timepoint` is `Pre` or `Post`. Use `RE` for Mandard TRG 1–2 and `NONRE` for TRG 3–5, and leave missing pathology blank. Optional fields are `batch`, `age` (years), `tumor_regression_pct` (100 minus percent residual viable tumor), and `include_bulk` (0/1 for specimen eligibility). Supply the optional fields for analyses that depend on them.
- For pathway enrichment, place the human gene-symbol GMT files in `data/reference/msigdb_v7.5.1/`. Prefixes are `h.all`, `c5.go.bp`, `c2.cp.kegg` and `c2.cp.reactome`; each filename ends in `.v7.5.1.symbols.gmt`.

## Single-cell RNA and TCR

- Set `POLF_SCRNA_SAMPLE_SHEET` to the authorized scRNA-seq metadata CSV. Required columns are `sample,patient,tissue,state,response,lauren`. Use one row per library, with `tissue` as `PBMC` or `Tumor`, `state` as `Pre` or `On`, and `response` as `RE` or `NONRE`. Place the three CeleScope MEX files in `data/scRNA/<sample>/`.
- `data/reference/hg38_gene_order.tsv` for inferCNV, with gene, chromosome, start and end in four tab-separated columns and no header. The optional `hg38_gene_arms.csv` maps `gene` to `arm`.
- Steps 02 and 03 export current cluster marker tables and review templates. Set `POLF_SCRNA_MAJOR_ANNOTATIONS` to the reviewed major-cell CSV and `POLF_SCRNA_SUBCLUSTER_ANNOTATIONS` to a directory of reviewed lineage CSVs as described in the [annotation workflow](../README.md#single-cell-annotation).
- For step 08 use `data/scTCR/<sample>/filtered_contig_annotations.csv` or `data/scTCR/<sample>-T*_matrix.csv`, with columns `barcode,chain,productive,cdr3`. Provide the step 04 RDS or `data/scTCR/rna_cell_metadata.csv` with `cell,sample,celltype_final`.
- Step 09 runs CellChat 1.6.1. By default it uses log-normalized RNA expression and cell annotations from `output/objects/04_final_annotated.rds` (step 04). To supply an equivalent prepared input, set `POLF_CELLCHAT_REFIT_RDS` to an RDS list containing `expression` (gene-by-cell log-normalized matrix) and `metadata` (data frame with row names matching expression columns). The metadata need `tissue` (Tumor), `lauren` (Diffuse), `state` (Pre or On), `lineage` (Endothelial, Mesenchymal or CD8_T), and `celltype_comm` (cell-state label). Include both visits and all three lineages. If prepared metadata include a `sample` column, also set `POLF_SCRNA_SAMPLE_SHEET` to validate the library IDs and visits. Significant ligand–receptor interactions and figure tables are generated under `output/scRNA/cellchat/`. Use the current marker-supported state labels in the prepared input.

### State labels used in the figures

The analysis scripts use named states after marker review. Common examples are T5_CD8_GZMK_IFNG, T6_FOS_NR4A1, T7_CD8_IL17A_CXCR6, T8_CD8_GZMH_NKG7, T9_CD8_GZMK_IL7R, T10_CD8_TCF7_CCR7, EC11_Sphase and EC12_IFN. The endothelial trajectory uses EC1_Junctional as its root and uses the reviewed terminal EC labels defined in step 06. State names carry a biological definition. Cluster IDs are assigned anew in each clustering run.


## External cohorts

Create `data/external/<accession>/expression.tsv` and `metadata.csv`. Use normalized expression with unique human gene symbols in the first column. Metadata always include `sample,patient`. Use source-study response definitions and record the mapping before scoring.

| Accession | Extra metadata |
| --- | --- |
| PRJEB25780 | `response` |
| GSE135222 | `response,pfs_time,pfs_event` |
| GSE126044 | `pfs_time,pfs_event,os_time,os_event` |
| IMvigor210 | `os_time,os_event` |
| GSE191127, GSE179994 | `timepoint` (Pre/Post), `comparison_design` (paired/unpaired, required if pairs are incomplete) |

Use `RE/NONRE` for external response, months for survival time and 0/1 for event indicators. For single-cell-derived public cohorts use the original sample-level normalized pseudobulk and the original pairing design. The script recalculates an exploratory cutoff for each cohort and endpoint. Scores equal to the cutoff are in the low group. Preserve the sample identifiers exactly as spelled in the matrix, including leading zeros.
