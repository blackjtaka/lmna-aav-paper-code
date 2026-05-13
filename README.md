# LMNA AAV — code repository

Code accompanying the study:

> **Cardiomyocyte-specific lamin A re-expression via AAV-Lmna/DJ8 ameliorates cardiac dysfunction in *Lmna⁻/⁻* mice**
> Izawa M, Jimba T, Onoue K, Hikoso S.

## Data availability

Single-cell RNA-seq raw and processed data are deposited in the NCBI Gene Expression Omnibus (GEO) under accession **[GSE319519](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE319519)**.

Six samples are included:

| Sample ID | Genotype / Treatment |
|---|---|
| L4, L6 | Control (`Ctrl1`, `Ctrl2`) |
| S1, T1 | *Lmna⁻/⁻* KO (`KO1`, `KO2`) |
| L1, Q2 | *Lmna⁻/⁻* + AAV-Lmna/DJ8 (`AAV1`, `AAV2`) |

Platform: Illumina NovaSeq 6000. Organism: *Mus musculus*.

## Scripts

Run in the following order:

| Order | File | Purpose |
|---|---|---|
| 1 | `scripts/Analytic_script_LMNA_main.R` | Full pipeline: CellBender h5 → DoubletFinder → SCT integration → cardiomyocyte (CM) subclustering → cluster fraction / DEG / GO across CM0–CM3 and sample comparisons (AAV vs KO vs Ctrl) |
| 2 | `scripts/Analytic_script_LMNA_R1.R` | CM3-cluster-specific *Lmna* expression plots (revision figures) |
| 3 | `scripts/Analytic_script_LMNA_R2.R` | CM3 vs CM2 differential expression, curated 4-axis GO enrichment (ribosome biogenesis / RNA processing / nuclear transport / ER stress), CM3 marker rank plots |

### Local paths

All scripts assume `setwd("~/Desktop/project/LMNA/")` and read input files from sub-directories such as `h5file/` and `RDS/`. Adjust the working directory and file paths to match your local environment.

Input files referenced by the scripts:

- `h5file/NARA_{L1,L4,L6,Q2,S1,T1}_cellbender_filtered.h5` — CellBender-filtered count matrices (download raw data from GEO and re-run CellBender, or contact the authors for the filtered h5 files)
- `RDS/LMNA_annotated_250121.rds`, `RDS/LMNA_curated_31Mar26.rds`, `RDS/LMNA_CM_250125.rds`, `RDS/LMNA_CM_singlet_260105.rds` — intermediate Seurat objects produced along the pipeline

## Dependencies

R 4.x with the following CRAN / Bioconductor packages:

```
Seurat (v5), hdf5r, tidyverse, RColorBrewer, GO.db, clusterProfiler,
org.Hs.eg.db, org.Mm.eg.db, ComplexHeatmap, circlize, venn, dplyr,
ggplot2, ggrepel, ggnewscale, gridExtra, stringr, tidyr, msigdbr,
UCell, EnsDb.Mmusculus.v79, ensembldb, DoubletFinder, scales,
viridis, pheatmap, enrichplot, grid
```

See `sessionInfo.txt` for the exact package versions used to produce the published figures.

## License

Code released under the MIT License — see [LICENSE](LICENSE).

## Contact

Takahiro Jimba — The University of Tokyo (corresponding contact for GEO).
