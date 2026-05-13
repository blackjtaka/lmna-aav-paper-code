library(Seurat)
library(hdf5r)
library(tidyverse)
library(RColorBrewer)
library(GO.db)
library(clusterProfiler)
library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(ComplexHeatmap)
library(venn)
library(dplyr)
library(ggplot2)
library(gridExtra)

setwd("~/Desktop/project/LMNA/")
CM <- readRDS("./RDS/LMNA_curated_31Mar26.rds")
Idents(CM)
CM3 <- subset(CM, idents = "CM3")


VlnPlot(CM3, "Lmna", group.by = "sample", pt.size = 0)
FeaturePlot(CM, features = "Lmna")
DimPlot(CM, reduction = "umap", group.by = "sample")
DimPlot(CM, reduction = "umap")

CM$CM3_sample <- "Other"

CM$CM3_sample[
  Idents(CM) == "CM3" & CM$sample == "AAV"
] <- "CM3_AAV"

CM$CM3_sample[
  Idents(CM) == "CM3" & CM$sample == "KO"
] <- "CM3_KO"

DimPlot(
  CM,
  reduction = "umap",
  group.by = "CM3_sample",
  cols = c(
    "Other" = "grey80",
    "CM3_AAV" = "red",
    "CM3_KO" = "blue"
  )
)


# Lmna expression ---------------------------------------------------------

LMNA.combined <- readRDS("~/Desktop/project/LMNA/RDS/LMNA_annotated_250121.rds")
AAV <- subset(LMNA.combined, subset=sample=="AAV")
p <- VlnPlot(AAV, "Lmna", group.by="celltype",assay = "RNA")
print(p)

DefaultAssay(AAV) <- "RNA"

FeaturePlot(
  AAV,
  features = "Lmna",
  min.cutoff = 0,
  max.cutoff = 3
)

WT <- subset(LMNA.combined, subset=sample=="Ctrl")
p <- VlnPlot(WT, "Lmna", group.by="celltype",assay = "RNA")
print(p)

DefaultAssay(WT) <- "RNA"

FeaturePlot(
  WT,
  features = "Lmna",
  min.cutoff = 0,
  max.cutoff = 3
)

KO <- subset(LMNA.combined, subset=sample=="KO")
p <- VlnPlot(KO, "Lmna", group.by="celltype",assay = "RNA")
print(p)

DefaultAssay(KO) <- "RNA"

FeaturePlot(
  KO,
  features = "Lmna",
  min.cutoff = 0,
  max.cutoff = 3
)
