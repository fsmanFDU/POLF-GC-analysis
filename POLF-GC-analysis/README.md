# POLF and sintilimab in locally advanced gastric or gastroesophageal junction adenocarcinoma

This repository contains the key analysis scripts for the phase 2 trial. It starts from clinical tables, gene-level RNA-seq matrices, CeleScope expression and V(D)J outputs, and marker-based annotations of the current clusters. It generates analysis tables and intermediate results for the panels below. The figures were assembled separately.

## Data availability

Sequencing data generated in this study are deposited in GSA-Human under accession [PRJCA077585](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA077585). De-identified individual participant data are available from the corresponding author upon reasonable request and execution of a data use agreement. This access route applies to the participant-linked scRNA-seq and bulk RNA-seq sample metadata used by these scripts. Store the authorized CSVs outside this repository and set `POLF_SCRNA_SAMPLE_SHEET` or `POLF_BULK_SAMPLE_SHEET` to the corresponding local path before running the relevant module. The input guide lists the column names and accepted values.

External datasets are available through the European Nucleotide Archive (PRJEB25780), the Gene Expression Omnibus (GSE135222, GSE126044, GSE179994 and GSE191127), and the IMvigor210CoreBiologies R package (IMvigor210). Other supporting data are described in the main text and Supplementary Information.

## Run a module

From the directory containing `run_all.R`:

```sh
Rscript run_all.R --list
Rscript run_all.R clinical
Rscript run_all.R bulk
Rscript run_all.R scRNA
Rscript run_all.R external
```

A step name shown by `--list` also works, for example `Rscript run_all.R 03_bulk_deconvolution_TME`. Run each module in order. Follow [Single-cell annotation](#single-cell-annotation) for the annotation review steps. The runner starts a clean R session for each step, stops on a failed step, and records the packages and R version after a successful run. External cohort inputs are individually tracked in `output/bulk/external_T5/cohort_status.csv`.

| Figures | Script group | Key analysis |
| --- | --- | --- |
| Fig. 1 and Supplementary Fig. 1 | `scripts/clinical` | mITT and PP pathological response, one-sided exact binomial tests, Clopper–Pearson intervals, design power, radiology, safety summaries and Kaplan–Meier survival |
| Fig. 2b–f, Fig. 4a–f and Supplementary Fig. 2 | `scripts/bulk/01–04` | Paired bulk RNA analyses, ESTIMATE, GSVA scoring for the nine immune functional signatures, xCell, LM22 CIBERSORT, TMEclassifier, Spearman correlation and pathway enrichment |
| Fig. 3i, Fig. 4k,l and Supplementary Fig. 8i–l | `scripts/bulk/05` | ssGSEA using the 50-gene marker sets in Supplementary Table 8, paired analyses and baseline ROC on all eligible specimens after aggregation to patients |
| Supplementary Fig. 8d–h | `scripts/bulk/06` | Exploratory external T5 association, longitudinal comparisons and survival by cohort- and endpoint-specific score cutoffs |
| Fig. 3a–f, Fig. 4g–j and selected elements of Supplementary Figs. 3–7, 8c and 9 | `scripts/scRNA/01–07` | QC, Harmony, marker-based cell annotation, composition, inferCNV, module scoring, paired pseudobulk differential expression and trajectories |
| Fig. 3g,h, Fig. 4m,n and Supplementary Fig. 8a,b | `scripts/scRNA/08–09` | Productive paired TRA/TRB, clone size and sharing, within-timepoint STARTRAC pTrans, and CellChat signaling summaries |

## Single-cell annotation

1. Run `Rscript run_all.R 01_qc_doublets`, then `Rscript run_all.R 02_integration_major_annotation`. Step 02 normalizes and integrates the data, clusters the cells, and exports positive markers for each current cluster with Seurat's `FindAllMarkers`.
2. Review the marker table and canonical marker plots in `output/scRNA/major/`. Copy `annotation_review.csv` to a local file and enter a major cell type from `config/cell_annotation.R` and marker evidence for each cluster. Set `POLF_SCRNA_MAJOR_ANNOTATIONS` to this CSV and rerun step 02.
3. Run `Rscript run_all.R 03_subclustering`. This reclusters the T, myeloid, B/plasma, epithelial, endothelial, and mesenchymal lineages separately and exports markers and `annotation_review.csv` templates under `output/scRNA/subclusters/`. Review those profiles as in step 02. Save the completed CSVs as `T_NK.csv`, `Myeloid.csv`, `B_Plasma.csv`, `Epithelial.csv`, `Endothelial.csv`, and `CAF.csv` in the directory set by `POLF_SCRNA_SUBCLUSTER_ANNOTATIONS`, then rerun step 03.
4. Run `03b_epithelial_inferCNV` and `04_final_annotation_composition` in order through `run_all.R`, followed by the downstream single-cell steps. Step 04 joins the current subcluster labels to the atlas by cell barcode.

Keep the template's `cluster_run_id` and `cluster` columns. Fill `label` and `marker_evidence` using the current cluster's expression profile. For example, CD3D/CD3E support a T cell identity, CD8A/CD8B support a CD8 state, PECAM1/VWF support an endothelial identity, and CXCL9/CXCL10/CXCL11 support an interferon-responsive endothelial state. Use combinations of markers and expression patterns for assignment. For named states in the figures, use the biological labels listed in the [input guide](data/README.md) after their markers support the assignment.

## Software and inputs

The manuscript specifies R 4.3.2, Seurat 5.1.0, Harmony 1.2.0, GSVA 1.50.5, ESTIMATE 1.0.13, IOBR 0.99.8, TMEclassifier 0.1.0, inferCNV 1.18.1, Slingshot 2.10.0, Monocle3 1.4.26, Startrac 0.1.0, CellChat 1.6.1 and pROC 1.18.5. Use those versions for numerical reproduction. Use IOBR 0.99.8 for bulk deconvolution. The bulk step reports a missing TMEclassifier package separately from the ESTIMATE, xCell and CIBERSORT methods. The scRNA module includes inferCNV and requires its dependency and gene-order input before proceeding to later steps. Individual steps can be run with their required inputs.

- The bulk workflow defaults to nonnegative gene-level TPM. Set `archived_combat` in `config/config.R` only for an original linear ComBat export. Paired tests combine multiple specimens from one participant and time point before testing. TMEclassifier frequencies describe classified specimens and separately report unique patient denominators. `config/gene_sets.R` loads the marker lists and nine immune signatures.
- Fig. 3d uses patient-paired tests within tissue for inference, with BH adjustment across the displayed tests within tissue. Fig. 3e contrasts T5 against the other four displayed CD8 states using patient-blocked pseudobulk analysis. Fig. 3f plots five states and includes early activated T6 when standardizing scores. See [the exact heatmap module gene sets](config/reference/fig3f_module_gene_sets.tsv).
- The T cell trajectory compares Slingshot with Monocle3 across five CD8 states and early activated T6. The endothelial trajectories use Slingshot. Supplementary Fig. 9e uses the paired, two-sided exact signed-rank analysis across five branches, with at least 30 endothelial cells at both visits and BH adjustment.
- Supplementary Fig. 8a uses the five CD8 states and T6 in the candidate denominator. Supplementary Fig. 8b compares cell states within the same patient, tissue and treatment time point. Step 09 runs CellChat 1.6.1 on pooled Lauren diffuse tumors and computes the signaling and ligand–receptor summaries for Fig. 4m,n. It uses the annotated atlas generated by step 04 or the equivalent expression and cell metadata supplied as described in the [input guide](data/README.md).
