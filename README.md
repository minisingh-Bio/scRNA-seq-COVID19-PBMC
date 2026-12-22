# Single-Cell RNA-seq Analysis: COVID-19 vs. Healthy PBMCs

An end-to-end single-cell RNA sequencing (scRNA-seq) analysis pipeline in R comparing peripheral blood mononuclear cells (PBMCs) from three COVID-19 patients and one healthy donor.

> *Coursework project developed as part of the M.Sc. in Bioinformatics program at Saarland University.*

## Dataset Overview
Four PBMC samples (exon-count matrices used for downstream mature mRNA analysis; raw `.rds` count matrices are excluded due to file size):
- **COVID-19 samples:** `COVID556` (C2), `COVID557` (C3), `COVID558` (C4)
- **Healthy control:** `HIP043` (H4)

| Sample | Condition | Raw Cells | Post-QC Cells | Doublets Removed | Final Cells |
| :--- | :--- | ---: | ---: | ---: | ---: |
| `COVID556` | COVID-19 | 7,465 | 3,836 | 97 | 3,739 |
| `COVID557` | COVID-19 | 16,536 | 8,778 | 219 | 8,559 |
| `COVID558` | COVID-19 | 21,215 | 10,669 | 263 | 10,406 |
| `HIP043` | Healthy | 12,578 | 7,379 | 189 | 7,190 |

## Analysis Workflow
1. **Quality Control & Filtering:** Filtered cells by `nFeature_RNA`, `nCount_RNA`, and `percent.mt < 15%`, plus intronic UMI fraction validation on kept vs. removed cells.
2. **Normalization & Doublet Removal:** Log-normalization (`scale.factor = 10000`), top 2,000 variable features (`vst`), and per-sample doublet removal using `DoubletFinder` (optimal `pK` via `paramSweep` / `BCmetric`).
3. **Integration & Clustering:** Compared merged vs. anchor-integrated Seurat objects (`dims = 1:15`), followed by UMAP and Louvain/Leiden clustering.
4. **Cell-Type Annotation:** Combined automated annotation (`SingleR` with `HumanPrimaryCellAtlasData`) and manual curation using canonical PBMC markers (`DotPlot`, `VlnPlot`, `FeaturePlot`).
5. **Differential Expression & GO Enrichment:** Identified condition-specific DEGs in `Mono`, `CD4 T`, `CD8 T`, `NK`, and `B` cells (`FindMarkers`) and performed GO Biological Process (2021) enrichment with `enrichR`.
6. **Trajectory Analysis:** Subclustered B cells/plasmablasts and monocytes and inferred pseudotime trajectories with `monocle3`.
7. **Cell–Cell Communication:** Compared ligand–receptor signaling networks and MHC-II pathways between Healthy and COVID-19 using `CellChat`.

## Key Highlights
- **Monocyte DEGs (COVID-19 vs. Healthy):** Strong upregulation of interferon-stimulated and inflammatory genes (`IFI27`, `S100A8`, `S100A9`, `S100A12`) and downregulation of antigen presentation/non-classical markers (`FCGR3A`, `CDKN1C`, `HLA-DRA`, `HLA-DPA1`, `HLA-DPB1`).
- **GO Enrichment:** Upregulated pathways in COVID-19 monocytes include neutrophil degranulation and type I interferon signaling; downregulated pathways include cytoplasmic translation and antigen processing/presentation.
- **Cell–Cell Communication:** Higher overall inferred interactions in COVID-19 (**395**, strength **27.656**) compared to Healthy (**247**, strength **11.071**), with reduced MHC-II information flow in COVID-19.

## Tools & Packages
- **Language:** R
- **Packages:** `Seurat`, `DoubletFinder`, `SingleR`, `celldex`, `SummarizedExperiment`, `monocle3`, `CellChat`, `enrichR`, `ggplot2`, `patchwork`, `ggrepel`, `dplyr`, `Matrix`, `BiocParallel`, `igraph`

## Repository Files
- `project1_7082869.R` – Full end-to-end R analysis script *(update this name if you rename the file)*
