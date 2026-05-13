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
sessionInfo()

packageVersion("Seurat")
packageVersion("clusterProfiler")

setwd("~/Desktop/project/LMNA/")
Resultdir <- "~/Desktop/project/LMNA/result/"

# helper function for dotplot
create_dotplot <- function(data, title, num_category = 10,fontsize = 8) {
  p <- dotplot(data, showCategory = num_category, font.size=fontsize) +
    scale_y_discrete(labels = function(x) str_wrap(x, width = 50))
  return(p + ggtitle(title))
}



# load seurat object ------------------------------------------------------
sample <- c("L1", "L4", "L6", "Q2",
            "S1", "T1")
seurat_objects <- list()
sample_paths <- c("~/Desktop/project/LMNA/h5file/NARA_L1_cellbender_filtered.h5",
                  "~/Desktop/project/LMNA/h5file/NARA_L4_cellbender_filtered.h5",
                  "~/Desktop/project/LMNA/h5file/NARA_L6_cellbender_filtered.h5",
                  "~/Desktop/project/LMNA/h5file/NARA_Q2_cellbender_filtered.h5",
                  "~/Desktop/project/LMNA/h5file/NARA_S1_cellbender_filtered.h5",
                  "~/Desktop/project/LMNA/h5file/NARA_T1_cellbender_filtered.h5")

for (i in seq_along(sample)) {
  # Load the dataset
  data <- Read10X_h5(sample_paths[i], use.names = TRUE)

  # Initialize the Seurat object with the raw (non-normalized data).
  seurat_obj <- CreateSeuratObject(counts = data, project = sample[i], min.cells = 3, min.features = 200)

  # Compute percent.mt
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")

  # Save Seurat object
  seurat_objects[[sample[i]]] <- seurat_obj
}



# Save Seurat object
for (i in seq_along(sample)) {

  saveRDS(seurat_objects[[sample[i]]],paste("~/Desktop/project/LMNA/RDS/seuratobject_",sample[i],".RDS"))
}

# Doublet finder ----------------------------------------------------------
library(DoubletFinder)

# load Seurat object
for (i in seq_along(sample)) {

  seurat_objects[[sample[i]]] <- readRDS(paste("~/Desktop/project/LMNA/RDS/seuratobject_",sample[i],".RDS"))
}

# exclude low quality cell
for (i in seq_along(sample)) {
  seurat_objects[[sample[i]]] <- seurat_objects[[sample[i]]] %>%
    subset(subset = nFeature_RNA > 300 & nFeature_RNA < 5000 & nCount_RNA > 300 & nCount_RNA < 20000 & percent.mt < 1) %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
    ScaleData() %>%
    RunPCA() %>%
    RunUMAP(dims = 1:10)
}



# define variables for doublet finder

Dblist=NULL
Dbstats=NULL
bcmvn=NULL
nExp=NULL
Elbow=NULL
UMAP=NULL
DimPlot=NULL

for(i in seq_along(sample)){
  Elbow[i] = paste("Elbowplot_",sample[i],sep="")
  Dblist[i] = paste("sweep.res.list_",sample[i],sep="")
  Dbstats[i] = paste("sweep.stats_",sample[i],sep="")
  bcmvn[i] = paste("bcmvn_",sample[i],sep="")
  nExp[i] = paste("nExp_poi_",sample[i],sep="")
  UMAP[i] = paste("UMAP_",sample[i],sep="")
}

# Define functions
paramSweepFn <- function(sample_data) {
  paramSweep(sample_data, PCs = 1:10, sct = FALSE)
}

summarizeSweepFn <- function(sweep_result) {
  summarizeSweep(sweep_result, GT = FALSE)
}

findPKFn <- function(sweep_stats) {
  find.pK(sweep_stats)
}

# Lists to store the results
Dbstats_list <- lapply(sample, function(sample) paste("sweep.stats_", sample, sep = ""))
bcmvn_list <- lapply(sample, function(sample) paste("bcmvn_", sample, sep = ""))
sweep_res_list <- lapply(seurat_objects, paramSweepFn)


Dbstats_list <- lapply(sweep_res_list, summarizeSweepFn)
bcmvn_list <- lapply(Dbstats_list, findPKFn)

# Obtain Pk minimizes value of bcmvn
MinpkFn <- function(bcmvn_list){
  bcmvn_list[bcmvn_list$BCmetric == min(bcmvn_list$BCmetric), "pK"]
}
pK_vector <- sapply(bcmvn_list, MinpkFn)
pK_vector <- as.numeric(as.character(pK_vector))

#obtain nEXP
nExpFn <- function(seurat_objects){
  0.000008*nrow(seurat_objects@meta.data)*nrow(seurat_objects@meta.data)
}
nExp_poi_vector  <- sapply(seurat_objects, nExpFn)
names(nExp_poi_vector) <- sapply(sample, function(sample) paste("nExp_poi_", sample, sep = ""))


for(i in seq_along(sample)){
  seurat_objects[[sample[i]]] <- doubletFinder(seurat_objects[[sample[i]]], PCs = 1:10, pN = 0.25, pK = pK_vector[i], nExp = nExp_poi_vector[i], reuse.pANN = FALSE, sct = FALSE)
}

# creste singlet seurat object
sample_singlet <- paste0(sample,"_singlet")
seurat_objects_DF <- list()

for(i in seq_along(sample)){
  colnames(seurat_objects[[sample[i]]]@meta.data)[grepl("DF.classification", colnames(seurat_objects[[sample[i]]]@meta.data))] <- "DF.name"
  seurat_objects_DF[[sample[i]]] <- subset(seurat_objects[[sample[i]]], subset = DF.name == "Singlet")
}
names(seurat_objects_DF) <- sample_singlet

# check dimplot for doublet
DimPlot(seurat_objects[[1]] , reduction = "umap", group.by = "DF.name")

# save RDS singlet seurat object
for(i in seq_along(sample_singlet)){
  saveRDS(seurat_objects_DF[[sample_singlet[i]]], file = paste("~/Desktop/project/LMNA/RDS/",sample_singlet[i],".rds",sep=""))
}

# read RDS singlet seurat object
for(i in seq_along(sample_singlet)){
  seurat_objects_DF[[sample_singlet[i]]] <- readRDS(paste0("~/Desktop/project/LMNA/RDS/",sample_singlet[i],".rds"))
}


# integration -------------------------------------------------------------



# add metadata grepl search
for (name in names(seurat_objects_DF)) {
  if (grepl("L4", name)) {
    seurat_objects_DF[[name]]@meta.data[["sample"]] <- "Ctrl1"
  }
  if (grepl("L6", name)) {
    seurat_objects_DF[[name]]@meta.data[["sample"]] <- "Ctrl2"
  }
  if (grepl("S1", name)) {
    seurat_objects_DF[[name]]@meta.data[["sample"]] <- "KO1"
  }
  if (grepl("T1", name)) {
    seurat_objects_DF[[name]]@meta.data[["sample"]] <- "KO2"
  }
  if (grepl("L1", name)) {
    seurat_objects_DF[[name]]@meta.data[["sample"]] <- "AAV1"
  }
  if (grepl("Q2", name)) {
    seurat_objects_DF[[name]]@meta.data[["sample"]] <- "AAV2"
  }
}



# SCtransform-integration
seurat_objects_DF <- lapply(X = seurat_objects_DF, FUN = SCTransform)
features <- SelectIntegrationFeatures(object.list = seurat_objects_DF, nfeatures = 3000)
seurat_objects_DF <- PrepSCTIntegration(object.list = seurat_objects_DF, anchor.features = features)
anchors <- FindIntegrationAnchors(object.list = seurat_objects_DF, normalization.method = "SCT",
                                  anchor.features = features)

LMNA.combined <- IntegrateData(anchorset = anchors, normalization.method = "SCT")

saveRDS(LMNA.combined,"~/Desktop/project/LMNA/RDS/LMNA.combined.rds")

# Integrated sample-clustering----------------------------------------

LMNA.combined <- readRDS("~/Desktop/project/LMNA/RDS/LMNA.combined.rds")

LMNA.combined <- RunPCA(LMNA.combined, verbose = FALSE, dims = 1:30)
ElbowPlot(LMNA.combined, ndims = 30) 
LMNA.combined <- LMNA.combined %>%
  RunUMAP(reduction = "pca", dims = 1:10) %>%
  FindNeighbors(reduction = "pca", dims = 1:10) %>%
  FindClusters(resolution = 0.2)
LMNA.combined <- FindClusters(LMNA.combined, resolution = 0.2)

# inspect results
DimPlot(LMNA.combined, reduction = "umap", group.by = "sample")
DimPlot(LMNA.combined, reduction = "umap", group.by = "seurat_clusters")


# Overclustering and exclude doublets -------------------------------------

LMNA.combined <- FindClusters(LMNA.combined, resolution = 1)
DimPlot(LMNA.combined, reduction = "umap", group.by = "seurat_clusters")
# Canonical marker genes
canonical_genes <- c("Ttn", "Lmna", "Tnnt2", "Ryr2", "Dlc1", "Myh11", "Pecam1", 
                     "Cdh5", "Vwf", "Egfl7", "Dcn", "Negr1")
# Additional marker genes
additional_genes <- c("Ptprc", "Mrc1", "Cd163", "Fmn1", "Skap1","Cdh19", "Nrxn1", 
                      "Nrxn3", "Kit", "Slc24a3")
# Endocardial EC
endocardial_ec <- c("Smoc1", "Npr3")
# Venous EC
venous_ec <- c("Nr2f2")
# Arterial EC
arterial_ec <- c("Cxcl12", "Rbp7")
# Lymphatic EC
lymphatic_ec <- c("Prox1", "Mmrn1")

# Schwann
shwann <- c("Kcna1", "Plp1")

# Combine all genes into one vector
all_genes <- c(canonical_genes, additional_genes, endocardial_ec, venous_ec, 
               arterial_ec, lymphatic_ec, shwann)


# DotPlot for all genes
DotPlot(LMNA.combined, features = all_genes, assay = "SCT") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("DotPlot of Marker Genes")

# insoect quality of cluster
VlnPlot(LMNA.combined, features = c("nCount_RNA","percent.mt"), pt.size = 0)

# Exclude clusters 
clusters_to_exclude <- c("18","21","23", "22", "25","27", "29")

# Create final cell cohort  -------------------------------------------------

# Subset the Seurat object to exclude these clusters
LMNA.combined <- subset(LMNA.combined, idents = setdiff(levels(Idents(LMNA.combined)), clusters_to_exclude))
LMNA.combined <- RunPCA(LMNA.combined, verbose = FALSE, dims = 1:30)
ElbowPlot(LMNA.combined, ndims = 30) 
LMNA.combined <- LMNA.combined %>%
  RunUMAP(reduction = "pca", dims = 1:10) %>%
  FindNeighbors(reduction = "pca", dims = 1:10) %>%
  FindClusters(resolution = 0.2)
LMNA.combined <- FindClusters(LMNA.combined, resolution = 0.2)

DotPlot(LMNA.combined, features = all_genes, assay = "SCT") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("DotPlot of Marker Genes")

Idents(LMNA.combined) <- LMNA.combined@meta.data$sample
LMNA.combined@meta.data$sample <- factor(LMNA.combined@meta.data$sample, levels = c("Ctrl", "KO", "AAV"))
Idents(LMNA.combined) <- LMNA.combined$seurat_clusters

# Create a vector of cell type annotations
# include cluster16
celltype_annotations <- c(
 "Cardiomyocyte","Cardiomyocyte", "Endothelial Cell","Fibroblast","Endocardial Cell", "Mural Cell","Myeloid Cell","Cardiomyocyte", "Cardiomyocyte","Lymphatic Endothelial Cell","Lymphoid Cell","Mural Cell","Cardiomyocyte")

# Assign the annotations to the Seurat object
names(celltype_annotations) <- levels(LMNA.combined)
LMNA.combined <- RenameIdents(LMNA.combined, celltype_annotations)
LMNA.combined$celltype <- Idents(LMNA.combined)

LMNA.combined$celltype <- factor(LMNA.combined$celltype, levels = c("Cardiomyocyte","Fibroblast","Endothelial Cell","Endocardial Cell","Lymphatic Endothelial Cell","Mural Cell","Myeloid Cell","Lymphoid Cell"))
Idents(LMNA.combined) <- LMNA.combined$celltype

# Visualize DotPlot with annotations
markergene <- c("Ttn","Mybpc3","Dcn","Negr1","Cdh5","Pecam1","Egfl7","Npr3","Smoc1","Mmrn1","Prox1","Dlc1","Pdgfrb","Mrc1","Cd163","Ptprc","Skap1")
DotPlot(LMNA.combined, features = markergene) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("DotPlot of Marker Genes with Cell Type Annotations")

DimPlot(LMNA.combined, reduction = "umap", label = F)

# add type column
LMNA.combined@meta.data[["type"]] <- NA 
LMNA.combined@meta.data[["type"]][grepl("L4|L6", LMNA.combined@meta.data[["orig.ident"]])] <- "Ctrl"
LMNA.combined@meta.data[["type"]][grepl("S1|T1", LMNA.combined@meta.data[["orig.ident"]])] <- "KO"
LMNA.combined@meta.data[["type"]][grepl("L1|Q2", LMNA.combined@meta.data[["orig.ident"]])] <- "AAV"



saveRDS(LMNA.combined,"~/Desktop/project/LMNA/RDS/LMNA_annotated_250121.rds")


# Plot Cell farction ------------------------------------------------------
table <- table(Idents(LMNA.combined), Sample = LMNA.combined$type)
table <- sweep(table, 2, 100 / colSums(table), "*")  #sweep dataframe, 2-col, function, calculation
df <- as.data.frame(table)
cols <- brewer.pal(11, "Spectral")

# ggplot2 を使用してグラフを作成
gg <- ggplot(df, aes(x = Sample, y = Freq, fill = Var1)) +
  geom_bar(stat = "identity") +
  labs(x = "Sample", y = "Percent", fill = "Sample") +
  theme_light() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, margin = margin(t=0))) +  # X軸ラベルを斜めに
  scale_fill_manual(values = cols) +  # カラーパレットを指定
  theme(legend.position = "right", legend.key.width = unit(1, "cm"), legend.text = element_text(size = 7)) +
  ggtitle("Cell fraction")
gg





# CM analysis -------------------------------------------------------------
# CM-overclustering------------------------------------------------------------------
LMNA.combined <- readRDS("~/Desktop/project/LMNA/RDS/LMNA_annotated_250121.rds")
CM <- subset(LMNA.combined, idents = c("Cardiomyocyte"))
DefaultAssay(CM) <- "RNA"
CM <-  CM %>%
  NormalizeData() %>%
  FindVariableFeatures(nfeatures=2000) %>%
  ScaleData(vars.to.regress = c("percent.mt")) %>%
  RunPCA(npcs = 30, verbose = FALSE)
ElbowPlot(CM, ndims = 30)
CM <- CM %>%
  RunUMAP(reduction = "pca", dims = 1:10) %>% #, min.dist = 1, spread = 1
  FindNeighbors(reduction = "pca", dims = 1:10) %>%
  FindClusters(resolution = 0.1)


DimPlot(CM, reduction = "umap", group.by = "seurat_clusters")
DimPlot(CM, reduction = "umap", group.by = "sample", )
DimPlot(CM, reduction = "umap", group.by = "orig.ident")
FeaturePlot(CM, features = "Lmna")
FeaturePlot(CM, features = "Myh6")

# クラスタ名を変更
Idents(CM) <- CM$seurat_clusters
DotPlot(CM, features = all_genes, assay = "SCT") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("DotPlot of Marker Genes")


CM <- RenameIdents(CM,
                   '0' = 'CM0',
                   '1' = 'CM1', 
                   '2' = 'CM2', 
                   '3' = 'CM3', 
                   '4' = 'doublets', 
                   '5' = 'CM4')

# CM4 represents technical effects. Merge to CM0 is better.
CM <- RenameIdents(CM, "CM4" = "CM0")
current_levels <- levels(Idents(CM))

# 'doublets'を最後に移動
new_levels <- c(setdiff(current_levels, 'doublets'), 'doublets')

# Identsのレベルを更新
Idents(CM) <- factor(Idents(CM), levels = new_levels)

# レベルの確認（オプション）
print(levels(Idents(CM)))

CM$cluster <- Idents(CM)

# set colour
library(scales) 
cluster_levels <- levels(Idents(CM))
default_colors <- hue_pal()(length(cluster_levels))
names(default_colors) <- cluster_levels
default_colors["doublets"] <- "grey"
default_colors <- unique(default_colors)


DimPlot(CM, 
        reduction = "umap", 
        label = FALSE, 
        cols = default_colors)


saveRDS(CM,"~/Desktop/project/LMNA/RDS/LMNA_CM_250125.rds")
CM <- readRDS("~/Desktop/project/LMNA/RDS/LMNA_CM_250125.rds")

## create figure for publication -----------------------------------------
library(RColorBrewer)

ident_lv  <- levels(Idents(CM))
n_col <- length(ident_lv)
cols_all <- colorRampPalette(brewer.pal(4, "Set2"))(n_col)
ident_cols  <- setNames(cols_all[1:n_col], ident_lv)
p1 <- DimPlot(
  CM,
  reduction = "umap",
  group.by = "sample"
)

p2 <- DimPlot(
  CM,
  reduction = "umap",
  cols = ident_cols
)

p1 + p2

DimPlot(CM, reduction = "umap", group.by = "orig.ident")
DimPlot(CM, reduction = "umap")


#Subset the Seurat object to exclude these clusters
clusters_to_exclude <- c("doublets")
CM <- subset(CM, idents = setdiff(levels(Idents(CM)), clusters_to_exclude))


## cluster fraction ------------------------------------------------------


table <- table(Idents(CM), Sample = CM$sample)
table <- sweep(table, 2, 100 / colSums(table), "*")  #sweep dataframe, 2-col, function, calculation
df <- as.data.frame(table)

gg <- ggplot(df, aes(x = Sample, y = Freq, fill = Var1)) +
  geom_bar(stat = "identity") +
  labs(x = "Sample", y = "Percent", fill = "Cluster") +
  theme_light() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, margin = margin(t=0))) +  # X軸ラベルを斜めに
  scale_fill_manual(values = ident_cols) +  
  theme(legend.position = "right", legend.key.width = unit(1, "cm"), legend.text = element_text(size = 7)) +
  ggtitle("Cluster fraction")
gg

## Violin plot  ------------------------------------------------------------

VlnPlot(CM, c("Lmna","Ndufa10"), pt.size=0, cols = ident_cols)
VlnPlot(CM, c("Myh6","Atp2a2"), pt.size=0, cols = ident_cols)

VlnPlot(CM, c("Myh7","Nppa","Nppb"), pt.size=0, cols = ident_cols)
VlnPlot(CM, c("Lmna","Ndufa10"), pt.size=0, cols = ident_cols)

## Gene score --------------------------------------------------------------
library(msigdbr)

# マウスのGOデータを取得
msig_mouse <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "GO:BP")
msig_mouse 

ox_like <- msig_mouse %>%
  filter(str_detect(gs_name, regex("OXIDATIVE|ENERGY|ELECTRON|ATP|RESPIRATION", ignore_case = TRUE))) %>%
  distinct(gs_name)

ox_like
ox1 <- msig_mouse %>%
  filter(gs_name == "GOBP_OXIDATIVE_PHOSPHORYLATION") %>%
  pull(gene_symbol) %>%
  unique()
ox2 <- msig_mouse %>%
  filter(gs_name == "GOBP_GENERATION_OF_PRECURSOR_METABOLITES_AND_ENERGY") %>%
  pull(gene_symbol) %>%
  unique()
ox3 <- msig_mouse %>%
  filter(gs_name == "GOBP_CELLULAR_RESPIRATION") %>%
  pull(gene_symbol) %>%
  unique()


library(UCell)

oxphos_list <- list(ox1)
CM <- AddModuleScore_UCell(
  CM,
  features = list(OxPhos = oxphos_list)
)

energy_list <- list(ox2)

CM <- AddModuleScore_UCell(
  CM,
  features = list(Precursor_energy = energy_list)
)

respiration_list <- list(ox3)

CM <- AddModuleScore_UCell(
  CM,
  features = list(Cellular_Respiration = respiration_list)
)



volcano.cols <- c(
  "#000000",  # black
  "#440154",  # dark purple
  "#414487",  # indigo
  "#2A788E",  # blue-green
  "#22A884",  # green
  "#7AD151",  # lime
  "#FDE725"   # yellow
)

FeaturePlot(
  CM,
  features = "OxPhos_UCell",
  reduction = "umap",
  min.cutoff = 0,
  max.cutoff = 0.05
)



FeaturePlot(CM, features="OxPhos_UCell",reduction = "umap", max=0.2)
VlnPlot(CM, c("OxPhos_UCell"), pt.size=0, cols = ident_cols)
p1 <- VlnPlot(CM, c("Precursor_energy_UCell"), pt.size=0, cols = ident_cols)+ ylim(0, 0.15) + ggtitle("Precursor metabolites and energy")
p2 <- VlnPlot(CM, c("Cellular_Respiration_UCell"), pt.size=0, cols = ident_cols) + ylim(0, 0.15) + ggtitle("Cellular respiration")
p1 + p2


saveRDS(CM,"~/Desktop/project/LMNA/RDS/LMNA_CM_singlet_260105.rds")
CM <- readRDS("~/Desktop/project/LMNA/RDS/LMNA_CM_singlet_260105.rds")

# enrichment analysis for all population -----------------------------------------------------
CM.markers<-FindAllMarkers(CM,only.pos = TRUE,min.pct = 0.25,logfc.threshold = 0.5)
write.csv(CM.markers,"subcluster_markergene_260106.csv")
markers <- CM.markers%>%group_by(cluster)%>%dplyr::filter(avg_log2FC>0.5)
genelist <- split(markers$gene, markers$cluster)
genelist_ID <- list()
for(i in names(genelist)){
  genelist[[i]] <- bitr(genelist[[i]],
                        fromType = "SYMBOL",
                        toType = "ENTREZID",
                        OrgDb = "org.Mm.eg.db")
}
for(i in names(genelist)){
  genelist_ID[[i]] <- genelist[[i]]$ENTREZID
}
result <- compareCluster(geneClusters = genelist_ID,
                         fun = "enrichGO",
                         keyType = "ENTREZID",
                         ont="BP",
                         OrgDb = "org.Mm.eg.db",
                         readable = TRUE)
p <- dotplot(result,showCategory = 10, font.size=8)
p
df <- as.data.frame(result)

write.csv(df,"GO_enrichment_cellmarkergene_260106.csv")

energy_terms <- df %>% 
  filter(str_detect(Description,
                    "energy|respiration|electron transport|ATP|oxidative phosphorylation"))

energy_terms
terms <- c("generation of precursor metabolites and energy","cellular respiration","aerobic respiration","cardiac muscle contraction","heart contraction","cardiac muscle tissue development","ribonucleoprotein complex biogenesis","ribonucleoprotein complex assembly","cytoplasmic translation","extracellular matrix organization","epithelial cell migration","cell-matrix adhesion","cellular response to transforming growth factor beta stimulus")
dotplot(result,showCategory = terms, font.size=10)

terms <- c(
  "generation of precursor metabolites and energy",
  "cellular respiration",
  "aerobic respiration",
  "cardiac muscle contraction",
  "heart contraction",
  "cardiac muscle tissue development",
  "ribonucleoprotein complex biogenesis",
  "ribonucleoprotein complex assembly",
  "cytoplasmic translation",
  "extracellular matrix organization",
  "epithelial cell migration",
  "cellular response to transforming growth factor beta stimulus"
)

result@compareClusterResult$Description <- factor(result@compareClusterResult$Description,
                                    levels = terms)

library(tidyr)
library(pheatmap)

df <- as.data.frame(result)

mat <- df %>%
  filter(Description %in% terms) %>%
  mutate(logFDR = -log10(p.adjust)) %>%
  select(Description, Cluster, logFDR) %>%
  pivot_wider(names_from = Cluster, values_from = logFDR) %>%
  as.data.frame() 

rownames(mat) <- mat$Description
mat$Description <- NULL
mat[] <- lapply(mat, function(x) as.numeric(x))
mat <- mat[terms, , drop = FALSE]
mat[is.na(mat)] <- 0

library(ComplexHeatmap)
library(circlize)
library(viridis)

vmin <- 0
vmax <- 10
col_fun <- colorRamp2(
  c(vmin, vmax),        # ← 2点
  c("white","red")      # ← 2色
)

# check heatmap
Heatmap(
  as.matrix(mat),
  name = "-log10(p.adjust)",
  col = col_fun,
  row_names_side = "left",
  column_names_side = "top",
  cluster_rows = FALSE,
  cluster_columns = TRUE,
  row_names_gp = grid::gpar(fontsize = 10),
  column_names_gp = grid::gpar(fontsize = 10),
  border = TRUE
)

library(grid)
# for publication
png("heatmap.png", width = 2400, height = 1800, res = 300)

ht <- Heatmap(
  as.matrix(mat),
  name = "-log10(p.adjust)",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = TRUE,
  row_names_side = "left",
  column_names_side = "bottom",
  row_names_max_width = unit(20, "cm"),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.rect(
      x = x, y = y,
      width = width, height = height,
      gp = gpar(col = "grey30", lwd = 0.5, fill = NA)
    )
  }
)
draw(ht)
dev.off()




# CM2 vs CM0 -----------------------------------------------------------

DEG <- FindMarkers(CM, ident.1 = "CM2", ident.2="CM0", logfc.threshold = 0.5)
DEG_up <- DEG %>% filter(avg_log2FC >0)
DEG_down <- DEG %>% filter(avg_log2FC <0)

# Add Entrez ID
DEG_up_ID <- bitr(row.names(DEG_up), fromType = "SYMBOL",
                   toType = "ENTREZID",
                   OrgDb = "org.Mm.eg.db")
DEG_down_ID <- bitr(row.names(DEG_down), fromType = "SYMBOL",
                  toType = "ENTREZID",
                  OrgDb = "org.Mm.eg.db")


# Enrichment
resultGO_up<- enrichGO(DEG_up_ID$ENTREZID,keyType = "ENTREZID",
                        ont="BP",
                        OrgDb = "org.Mm.eg.db",
                        readable = TRUE)

resultGO_down <- enrichGO(DEG_down_ID$ENTREZID,keyType = "ENTREZID",
                        ont="BP",
                        OrgDb = "org.Mm.eg.db",
                        readable = TRUE)


resultGO_up0vs1_log2FC0.5 <- data_frame("Enrichment"=resultGO_up@result$Description, "GeneRatio"=resultGO_up@result$GeneRatio,"adj_pvalue"=resultGO_up@result$p.adjust)
resultGO_down0vs1_log2FC0.5 <- data_frame("Enrichment"=resultGO_down@result$Description, "GeneRatio"=resultGO_down@result$GeneRatio,"adj_pvalue"=resultGO_down@result$p.adjust)

write.csv(resultGO_up1vs0_log2FC0.5,"./enrichment_cluster1vs0_up.csv")
write.csv(resultGO_down1vs0_log2FC0.5,"./enrichment_cluster1vs0_down.csv")

# dotplot
p1 <- create_dotplot(resultGO_up, "CM2vsCM0-GO",num_category = 20)
p3 <- create_dotplot(resultGO_down, "CM0vsCM2-GO",num_category = 20)

create_dotplot(resultKEGG_up, "CM2vsCM0-GO",num_category = 20)
grid.arrange(p1, p3, ncol = 2)


# CM1 vs CM2 log2fc0.5-----------------------------------------------------------

DEG <- FindMarkers(CM, ident.1 = "CM1", ident.2="CM2", logfc.threshold = 1)
DEG_up <- DEG %>% filter(avg_log2FC >0)
DEG_down <- DEG %>% filter(avg_log2FC <0)

# Add Entrez ID
DEG_up_ID <- bitr(row.names(DEG_up), fromType = "SYMBOL",
                  toType = "ENTREZID",
                  OrgDb = "org.Mm.eg.db")
DEG_down_ID <- bitr(row.names(DEG_down), fromType = "SYMBOL",
                    toType = "ENTREZID",
                    OrgDb = "org.Mm.eg.db")


# Enrichment
resultGO_up<- enrichGO(DEG_up_ID$ENTREZID,keyType = "ENTREZID",
                       ont="BP",
                       OrgDb = "org.Mm.eg.db",
                       readable = TRUE)

resultGO_down <- enrichGO(DEG_down_ID$ENTREZID,keyType = "ENTREZID",
                          ont="BP",
                          OrgDb = "org.Mm.eg.db",
                          readable = TRUE)



resultGO_up2vs0_log2FC0.5 <- data_frame("Enrichment"=resultGO_up@result$Description, "GeneRatio"=resultGO_up@result$GeneRatio,"adj_pvalue"=resultGO_up@result$p.adjust)
resultGO_down2vs0_log2FC0.5 <- data_frame("Enrichment"=resultGO_down@result$Description, "GeneRatio"=resultGO_down@result$GeneRatio,"adj_pvalue"=resultGO_down@result$p.adjust)

write.csv(resultGO_up2vs0_log2FC0.5,"./enrichment_cluster2vs0_up.csv")
write.csv(resultGO_down2vs0_log2FC0.5,"./enrichment_cluster2vs0_down.csv")


# dotplot
p1 <- create_dotplot(resultGO_up, "CM1vsCM2-GO",num_category = 20)
p3 <- create_dotplot(resultGO_down, "CM2vsCM1-GO",num_category = 20)
grid.arrange(p1, p3, ncol = 2)


# CM0 vs CM1 log2fc0.5-----------------------------------------------------------

DEG <- FindMarkers(CM, ident.1 = "CM0", ident.2="CM1", logfc.threshold = 0.5)
DEG_up <- DEG %>% filter(avg_log2FC >0)
DEG_down <- DEG %>% filter(avg_log2FC <0)

# Add Entrez ID
DEG_up_ID <- bitr(row.names(DEG_up), fromType = "SYMBOL",
                  toType = "ENTREZID",
                  OrgDb = "org.Mm.eg.db")
DEG_down_ID <- bitr(row.names(DEG_down), fromType = "SYMBOL",
                    toType = "ENTREZID",
                    OrgDb = "org.Mm.eg.db")


# Enrichment
resultGO_up<- enrichGO(DEG_up_ID$ENTREZID,keyType = "ENTREZID",
                       ont="BP",
                       OrgDb = "org.Mm.eg.db",
                       readable = TRUE)

resultGO_down <- enrichGO(DEG_down_ID$ENTREZID,keyType = "ENTREZID",
                          ont="BP",
                          OrgDb = "org.Mm.eg.db",
                          readable = TRUE)


# dotplot
p1 <- create_dotplot(resultGO_up, "CM0vsCM1-GO",num_category = 20)
p3 <- create_dotplot(resultGO_down, "CM1vsCM0-GO",num_category = 20)
grid.arrange(p1, p3, ncol = 2)


# CM3 vs CM2 log2fc0.5-----------------------------------------------------------
Idents(CM) <- CM$cluster
DEG <- FindMarkers(CM, ident.1 = "CM3", ident.2="CM2", logfc.threshold = 0.5)
DEG_up <- DEG %>% filter(avg_log2FC >0)
DEG_down <- DEG %>% filter(avg_log2FC <0)

# Add Entrez ID
DEG_up_ID <- bitr(row.names(DEG_up), fromType = "SYMBOL",
                  toType = "ENTREZID",
                  OrgDb = "org.Mm.eg.db")
DEG_down_ID <- bitr(row.names(DEG_down), fromType = "SYMBOL",
                    toType = "ENTREZID",
                    OrgDb = "org.Mm.eg.db")


# Enrichment
resultGO_up<- enrichGO(DEG_up_ID$ENTREZID,keyType = "ENTREZID",
                       ont="BP",
                       OrgDb = "org.Mm.eg.db",
                       readable = TRUE)

resultGO_down <- enrichGO(DEG_down_ID$ENTREZID,keyType = "ENTREZID",
                          ont="BP",
                          OrgDb = "org.Mm.eg.db",
                          readable = TRUE)



# dotplot
p1 <- create_dotplot(resultGO_up, "Upregulated Gene in CM3",num_category = 10, fontsize = 10)
p3 <- create_dotplot(resultGO_down, "Upregulated Gene in CM2",num_category = 10, fontsize = 10)
grid.arrange(p1, p3, ncol = 2)


# CM3 vs CM0 log2fc0.5-----------------------------------------------------------
Idents(CM) <- CM$cluster
DEG <- FindMarkers(CM, ident.1 = "CM3", ident.2="CM0", logfc.threshold = 0.5)
DEG_up <- DEG %>% filter(avg_log2FC >0)
DEG_down <- DEG %>% filter(avg_log2FC <0)

# Add Entrez ID
DEG_up_ID <- bitr(row.names(DEG_up), fromType = "SYMBOL",
                  toType = "ENTREZID",
                  OrgDb = "org.Mm.eg.db")
DEG_down_ID <- bitr(row.names(DEG_down), fromType = "SYMBOL",
                    toType = "ENTREZID",
                    OrgDb = "org.Mm.eg.db")


# Enrichment
resultGO_up<- enrichGO(DEG_up_ID$ENTREZID,keyType = "ENTREZID",
                       ont="BP",
                       OrgDb = "org.Mm.eg.db",
                       readable = TRUE)

resultGO_down <- enrichGO(DEG_down_ID$ENTREZID,keyType = "ENTREZID",
                          ont="BP",
                          OrgDb = "org.Mm.eg.db",
                          readable = TRUE)


# dotplot
p1 <- create_dotplot(resultGO_up, "CM3vsCM0-GO",num_category = 20)
p3 <- create_dotplot(resultGO_down, "CM0vsCM3-GO",num_category = 20)
grid.arrange(p1, p3, ncol = 2)


# per sample comparison ---------------------------------------------------
# AAV vs KO-----------------------------------------------------------
Idents(CM) <- CM$sample
DEG <- FindMarkers(CM, ident.1 = "AAV", ident.2="KO", logfc.threshold = 0.5)
write.csv(DEG,"DEG_AAVvsKO_260106.csv")
DEG_up <- DEG %>% filter(avg_log2FC >0)
DEG_down <- DEG %>% filter(avg_log2FC <0)

# Add Entrez ID
DEG_up_ID <- bitr(row.names(DEG_up), fromType = "SYMBOL",
                  toType = "ENTREZID",
                  OrgDb = "org.Mm.eg.db")
DEG_down_ID <- bitr(row.names(DEG_down), fromType = "SYMBOL",
                    toType = "ENTREZID",
                    OrgDb = "org.Mm.eg.db")


# Enrichment
resultGO_up<- enrichGO(DEG_up_ID$ENTREZID,keyType = "ENTREZID",
                       ont="BP",
                       OrgDb = "org.Mm.eg.db",
                       readable = TRUE)

resultGO_down <- enrichGO(DEG_down_ID$ENTREZID,keyType = "ENTREZID",
                          ont="BP",
                          OrgDb = "org.Mm.eg.db",
                          readable = TRUE)


# dotplot
p1 <- create_dotplot(resultGO_up, "Upregulated Genes in AAV",num_category = 10, fontsize = 10)

# Ctrl vs KO-----------------------------------------------------------
Idents(CM) <- CM$sample
DEG <- FindMarkers(CM, ident.1 = "Ctrl", ident.2="KO", logfc.threshold = 0.5)
DEG_up <- DEG %>% filter(avg_log2FC >0)
DEG_down <- DEG %>% filter(avg_log2FC <0)

# Add Entrez ID
DEG_up_ID <- bitr(row.names(DEG_up), fromType = "SYMBOL",
                  toType = "ENTREZID",
                  OrgDb = "org.Mm.eg.db")
DEG_down_ID <- bitr(row.names(DEG_down), fromType = "SYMBOL",
                    toType = "ENTREZID",
                    OrgDb = "org.Mm.eg.db")


# Enrichment
resultGO_up_Ctrl<- enrichGO(DEG_up_ID$ENTREZID,keyType = "ENTREZID",
                       ont="BP",
                       OrgDb = "org.Mm.eg.db",
                       readable = TRUE)

resultGO_down_Ctrl <- enrichGO(DEG_down_ID$ENTREZID,keyType = "ENTREZID",
                          ont="BP",
                          OrgDb = "org.Mm.eg.db",
                          readable = TRUE)


p3 <- create_dotplot(resultGO_up_Ctrl, "Upregulated Genes in Ctrl",num_category = 10, fontsize = 10)

# make panel
grid.arrange(p1, p3, ncol = 2)



# Ctrl vs AAV-----------------------------------------------------------
Idents(CM) <- CM$sample
DEG <- FindMarkers(CM, ident.1 = "Ctrl", ident.2="AAV", logfc.threshold = 0.5)
DEG_up <- DEG %>% filter(avg_log2FC >0)
DEG_down <- DEG %>% filter(avg_log2FC <0)

# Add Entrez ID
DEG_up_ID <- bitr(row.names(DEG_up), fromType = "SYMBOL",
                  toType = "ENTREZID",
                  OrgDb = "org.Mm.eg.db")
DEG_down_ID <- bitr(row.names(DEG_down), fromType = "SYMBOL",
                    toType = "ENTREZID",
                    OrgDb = "org.Mm.eg.db")


# Enrichment
resultGO_up<- enrichGO(DEG_up_ID$ENTREZID,keyType = "ENTREZID",
                       ont="BP",
                       OrgDb = "org.Mm.eg.db",
                       readable = TRUE)

resultGO_down <- enrichGO(DEG_down_ID$ENTREZID,keyType = "ENTREZID",
                          ont="BP",
                          OrgDb = "org.Mm.eg.db",
                          readable = TRUE)


# dotplot
p1 <- create_dotplot(resultGO_up, "CtrlvsAAV-GO",num_category = 20)
p3 <- create_dotplot(resultGO_down, "AAVvsCtrl-GO",num_category = 20)

grid.arrange(p1, p3, ncol = 2)

