# LMNA AAV — code repository

Code accompanying the study:

> **Cardiomyocyte-specific lamin A re-expression via AAV-Lmna/DJ8 ameliorates cardiac dysfunction in *Lmna⁻/⁻* mice**
> Izawa M, Jimba T, Onoue K, Hikoso S et al.

## Data availability

Single-cell RNA-seq raw and processed data are deposited in the NCBI Gene Expression Omnibus (GEO) under accession **[GSE319519](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE319519)**.


## Scripts


| Order | File | Purpose |
|---|---|---|
| 1 | `scripts/Analytic_script_LMNA_main.R` | Full pipeline |
| 2 | `scripts/Analytic_script_LMNA_R1.R` | CM3-cluster-specific *Lmna* expression plots |
| 3 | `scripts/Analytic_script_LMNA_R2.R` | CM3 vs CM2 differential expression, curated 4-axis GO enrichment (ribosome biogenesis / RNA processing / nuclear transport / ER stress), CM3 marker rank plots |

### Local paths

All scripts assume `setwd("~/Desktop/project/LMNA/")` and read input files from sub-directories such as `h5file/` and `RDS/`. Adjust the working directory and file paths to match your local environment.

## Dependencies

R 4.x with the following CRAN / Bioconductor packages:

```
Seurat (v5), hdf5r, tidyverse, RColorBrewer, GO.db, clusterProfiler,
org.Hs.eg.db, org.Mm.eg.db, ComplexHeatmap, circlize, venn, dplyr,
ggplot2, ggrepel, ggnewscale, gridExtra, stringr, tidyr, msigdbr,
UCell, EnsDb.Mmusculus.v79, ensembldb, DoubletFinder, scales,
viridis, pheatmap, enrichplot, grid
```

## License

Code released under the MIT License — see [LICENSE](LICENSE).

