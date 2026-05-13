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


resultGO_up2vs0_log2FC0.5 <- data_frame("Enrichment"=resultGO_up@result$Description, "GeneRatio"=resultGO_up@result$GeneRatio,"adj_pvalue"=resultGO_up@result$p.adjust)
resultGO_down2vs0_log2FC0.5 <- data_frame("Enrichment"=resultGO_down@result$Description, "GeneRatio"=resultGO_down@result$GeneRatio,"adj_pvalue"=resultGO_down@result$p.adjust)


p1 <- create_dotplot(resultGO_up, "Upregulated Gene in CM3",num_category = 10, fontsize = 10)
p3 <- create_dotplot(resultGO_down, "Upregulated Gene in CM2",num_category = 10, fontsize = 10)
grid.arrange(p1, p3, ncol = 2)

# ============================================================
# CM3 vs CM2 focused figure — 4-axis curated GO
#   Axes: Ribosome biogenesis / RNA processing / Nuclear transport / ER stress
# ============================================================
library(Seurat)
library(dplyr)
library(stringr)
library(ggplot2)
library(enrichplot)
library(msigdbr)
library(gridExtra)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)

head(resultGO_up@result$Description, 60)


# 1) Curated 4-axis term filter ------------------------------
keyword_axes <- list(
  "Ribosome biogenesis" = c(
    "ribosome biogenesis", "rRNA processing", "ncRNA processing",
    "ribonucleoprotein complex biogenesis", "ribonucleoprotein complex assembly",
    "ribosomal large subunit", "ribosomal small subunit", "nucleolus"
  ),
  "RNA processing / splicing" = c(
    "mRNA processing", "RNA splicing", "mRNA splicing",
    "spliceosom", "regulation of mRNA metabolic", "nuclear-transcribed mRNA",
    "RNA 3'-end processing"
  ),
  "Nuclear transport" = c(
    "nucleocytoplasmic transport", "protein import into nucleus",
    "mRNA export from nucleus", "nuclear export", "nuclear import",
    "nuclear pore"
  ),
  "ER stress / UPR" = c(
    "endoplasmic reticulum stress", "unfolded protein",
    "IRE1", "PERK", "ATF6", "ERAD", "response to topologically incorrect protein"
  )
)

pick_terms <- function(go_res, axes, n_per_axis = 5){
  df <- as.data.frame(go_res)
  out <- lapply(names(axes), function(ax){
    pat <- paste(axes[[ax]], collapse = "|")
    df %>%
      dplyr::filter(str_detect(Description, regex(pat, ignore_case = TRUE))) %>%
      arrange(p.adjust) %>%
      slice_head(n = n_per_axis) %>%
      mutate(Axis = ax)
  })
  bind_rows(out)
}

focus_df <- pick_terms(resultGO_up, keyword_axes, n_per_axis = 5)
focus_df$Axis <- factor(focus_df$Axis, levels = names(keyword_axes))


# 2) Panel A: curated GO dotplot -----------------------------
focus_df <- focus_df %>%
  mutate(
    GeneRatioNum = sapply(GeneRatio, function(x){
      v <- as.numeric(strsplit(x, "/")[[1]]); v[1] / v[2]
    }),
    Description = str_wrap(Description, 40)
  ) %>%
  arrange(Axis, p.adjust) %>%
  mutate(Description = factor(Description, levels = rev(unique(Description))))
focus_df

pA <- ggplot(focus_df, aes(x = GeneRatioNum, y = Description,
                           size = Count, color = p.adjust)) +
  geom_point() +
  facet_grid(Axis ~ ., scales = "free_y", space = "free_y") +
  scale_color_continuous(low = "#e06663", high = "#327eba",
                         name = "p.adjust",
                         guide = guide_colorbar(reverse = TRUE)) +
  theme_bw(base_size = 10) +
  theme(strip.text.y = element_text(angle = 0, face = "bold"),
        panel.grid.minor = element_blank()) +
  labs(x = "GeneRatio", y = NULL,
       title = "CM3 vs CM2 — Up in CM3 (curated 4 axes)")
print(pA)
ggsave("CM3vsCM2_curatedGO_4axis.pdf", pA, width = 7, height = 8)


# ============================================================
# Lmna rank barplot
# ============================================================
library(Seurat); library(dplyr); library(tidyr); library(ggplot2)
library(stringr); library(ComplexHeatmap); library(circlize)
library(RColorBrewer); library(msigdbr)
CM <- readRDS("./RDS/LMNA_curated_31Mar26.rds")

DefaultAssay(CM) <- "RNA"

## --- 0) Cluster markers (まとめて1回だけ) ----------------
CM.markers <- FindAllMarkers(CM, only.pos = TRUE,
                             min.pct = 0.25, logfc.threshold = 0.5)

# CM3 marker rank check
CM3_mk <- CM.markers %>% filter(cluster == "CM3") %>%
  arrange(p_val_adj, desc(avg_log2FC)) %>%
  mutate(rank = row_number())
CM3_mk %>% filter(gene == "Lmna")   # Lmna の順位




## --- Functional category heatmap (row_split) ---------

cat_genes <- list(
  "Nuclear envelope/lamina" = c("Lmna","Lmnb1","Lmnb2","Sun1","Sun2",
                                "Tmem43","Syne1","Syne2","Tmpo","Emd",
                                "Lbr","Nup98","Ranbp2"),
  "Sarcomere / Ca handling" = c("Myh6","Myh7","Tnnt2","Mybpc3","Actc1",
                                "Atp2a2","Ryr2","Tnni3","Tpm1","Pln"),
  "Ribosome biogenesis"     = c("Fbl","Nop56","Nop58","Rrs1","Bop1","Wdr12",
                                "Nhp2","Dkc1","Rpl3","Rps6"),
  "RNA processing/splicing" = c("Srsf1","Srsf3","Srsf7","Hnrnpa1","Hnrnpu",
                                "Sf3b1","Ddx5","U2af1","Snrpb","Prpf8"),
  "Stress / DDR"            = c("Cdkn1a","Trp53","Atf4","Hspa5","Ddit3",
                                "Atf3","Hsp90b1","Xbp1")
)
cat_genes <- lapply(cat_genes, intersect, rownames(CM))

avg_expr <- AverageExpression(CM, assays = "RNA",
                              features = unique(unlist(cat_genes)),
                              slot = "data")$RNA
avg_z <- t(scale(t(as.matrix(avg_expr))))

cat_anno <- unlist(lapply(names(cat_genes),
                          function(n) setNames(rep(n, length(cat_genes[[n]])),
                                               cat_genes[[n]])))
cat_anno <- cat_anno[rownames(avg_z)]

# Lmna 
row_lab_col <- ifelse(rownames(avg_z) == "Lmna", "#e06663", "black")
row_lab_face <- ifelse(rownames(avg_z) == "Lmna", "bold", "plain")

ra <- rowAnnotation(
  Category = cat_anno,
  col = list(Category = setNames(brewer.pal(length(cat_genes), "Set2"),
                                 names(cat_genes)))
)

pdf("CM3_functional_category_heatmap.pdf", width = 5.5, height = 9)
Heatmap(avg_z,
        name = "z-score",
        col  = colorRamp2(c(-1.5, 0, 1.5),
                          c("#327eba","white","#e06663")),
        right_annotation = ra,
        row_split = factor(cat_anno, levels = names(cat_genes)),
        cluster_rows = TRUE, cluster_columns = FALSE,
        row_names_gp = gpar(fontsize = 8,
                            col = row_lab_col, fontface = row_lab_face),
        column_names_gp = gpar(fontsize = 9),
        border = TRUE)
dev.off()


# ============================================================
# CM3 marker rank plot 
# ============================================================

library(Seurat); library(dplyr); library(ggplot2); library(ggrepel)
library(EnsDb.Mmusculus.v79); library(ensembldb)


DefaultAssay(CM) <- "RNA"

# ---- protein_coding gene list (mouse, Ensembl v79) ----
pc_genes <- ensembldb::genes(EnsDb.Mmusculus.v79, return.type = "DataFrame") %>%
  as.data.frame() %>%
  dplyr::filter(gene_biotype == "protein_coding") %>%
  dplyr::pull(gene_name) %>% unique()
length(pc_genes)


# ---- CM3 markers ----
CM3_mk <- FindMarkers(CM, ident.1 = "CM3",
                      only.pos = TRUE, logfc.threshold = 0.5,
                      min.pct = 0.25) %>%
  tibble::rownames_to_column("gene") %>%
  dplyr::filter(gene %in% pc_genes) %>%       # ← protein_coding のみ
  arrange(desc(avg_log2FC)) %>%
  mutate(rank    = row_number(),
         negLogP = -log10(pmax(p_val_adj, 1e-300)))

highlight <- unique(c("Lmna", head(CM3_mk$gene, 8)))
CM3_mk <- CM3_mk %>% mutate(is_hl   = gene %in% highlight,
                            is_lmna = gene == "Lmna")
CM3_mk %>% dplyr::filter(gene == "Lmna")   # rank確認

# ---- rank plot ----
p <- ggplot(CM3_mk, aes(x = rank, y = avg_log2FC, color = negLogP)) +
  geom_point(size = 0.8, alpha = 0.7) +
  scale_color_gradient(low = "#327eba", high = "#e06663",
                       name = expression(-log[10]~p[adj])) +
  geom_point(data = subset(CM3_mk, is_hl & !is_lmna),
             shape = 21, size = 2, stroke = 0.7,
             color = "black", fill = NA, inherit.aes = FALSE,
             aes(x = rank, y = avg_log2FC)) +
  geom_point(data = subset(CM3_mk, is_lmna),
             shape = 21, size = 3, stroke = 0.8,
             color = "black", fill = "#e06663", inherit.aes = FALSE,
             aes(x = rank, y = avg_log2FC)) +
  geom_text_repel(data = subset(CM3_mk, is_hl),
                  aes(x = rank, y = avg_log2FC, label = gene),
                  inherit.aes = FALSE,
                  color = ifelse(subset(CM3_mk, is_hl)$is_lmna,
                                 "#e06663", "black"),
                  fontface = ifelse(subset(CM3_mk, is_hl)$is_lmna,
                                    "bold.italic", "italic"),
                  size = 3.3, max.overlaps = Inf,
                  box.padding = 0.4, segment.size = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  theme_classic(base_size = 11) +
  labs(x = "Gene rank (by avg_log2FC, CM3 vs others)",
       y = expression(avg~log[2]~FC),
       title = "CM3 marker rank — Lmna is one of multiple defining genes",
       caption = "Protein-coding genes only (EnsDb.Mmusculus.v79)")
print(p)
ggsave("CM3_marker_rankplot.pdf", p, width = 6, height = 5)

# ============================================================
# Highlight genes from 4 pathway
# ============================================================
library(msigdbr); library(stringr); library(dplyr); library(ggrepel)

# 4 axis gene sets (msigdbr GO BP)
msig <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "GO:BP")
get_geneset <- function(keywords){
  pat <- paste(toupper(gsub(" ", "_", keywords)), collapse = "|")
  msig %>% dplyr::filter(str_detect(gs_name, regex(pat, ignore_case = TRUE))) %>%
    pull(gene_symbol) %>% unique()
}
axis_genes <- list(
  RibosomeBiogenesis = get_geneset(c("RIBOSOME_BIOGENESIS","RRNA_PROCESSING",
                                     "RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS")),
  RNAprocessing      = get_geneset(c("MRNA_PROCESSING","RNA_SPLICING","SPLICEOSOM")),
  NuclearTransport   = get_geneset(c("NUCLEOCYTOPLASMIC_TRANSPORT",
                                     "PROTEIN_IMPORT_INTO_NUCLEUS",
                                     "MRNA_EXPORT_FROM_NUCLEUS","NUCLEAR_PORE")),
  ERstress           = get_geneset(c("RESPONSE_TO_ENDOPLASMIC_RETICULUM_STRESS",
                                     "RESPONSE_TO_UNFOLDED_PROTEIN",
                                     "IRE1","PERK","ATF6","ERAD"))
)

# 各軸 top 2 を CM3_mk 上位から
n_per_axis <- 4
axis_pick <- lapply(names(axis_genes), function(ax){
  CM3_mk %>%
    dplyr::filter(gene %in% axis_genes[[ax]]) %>%
    arrange(desc(avg_log2FC)) %>%
    slice_head(n = n_per_axis) %>%
    mutate(axis = ax)
}) %>% bind_rows()
print(axis_pick %>% dplyr::select(gene, axis, rank, avg_log2FC, p_val_adj))

# Highlight + axis 色
axis_color <- c(
  RibosomeBiogenesis = "#1b9e77",
  RNAprocessing      = "#d95f02",
  NuclearTransport   = "#7570b3",
  ERstress           = "#e7298a",
  Lmna               = "red"
)

CM3_mk <- CM3_mk %>%
  mutate(
    is_lmna = gene == "Lmna",
    hl_axis = case_when(
      gene == "Lmna" ~ "Lmna",
      gene %in% axis_pick$gene[axis_pick$axis == "RibosomeBiogenesis"] ~ "RibosomeBiogenesis",
      gene %in% axis_pick$gene[axis_pick$axis == "RNAprocessing"]      ~ "RNAprocessing",
      gene %in% axis_pick$gene[axis_pick$axis == "NuclearTransport"]   ~ "NuclearTransport",
      gene %in% axis_pick$gene[axis_pick$axis == "ERstress"]           ~ "ERstress",
      TRUE ~ NA_character_
    ),
    is_hl = !is.na(hl_axis)
  )

# ---- rank plot ----
p <- ggplot(CM3_mk, aes(x = rank, y = avg_log2FC)) +
  geom_point(aes(color = negLogP), size = 0.8, alpha = 0.6) +
  scale_color_gradient(low = "#327eba", high = "#e06663",
                       name = expression(-log[10]~p[adj])) +
  ggnewscale::new_scale_color() +
  geom_point(data = subset(CM3_mk, is_hl),
             aes(fill = hl_axis), shape = 21, size = 2.8, stroke = 0.6,
             color = "black") +
  scale_fill_manual(
    values = axis_color,
    name   = "Pathway",
    breaks = c("RibosomeBiogenesis", "RNAprocessing",
               "NuclearTransport", "ERstress")     # Lmna を legend から除外
  ) +
  geom_text_repel(data = subset(CM3_mk, is_hl),
                  aes(label = gene, color = hl_axis,
                      fontface = ifelse(is_lmna, "bold.italic", "italic")),
                  size = 3.4, max.overlaps = Inf,
                  box.padding = 0.4, segment.size = 0.3,
                  show.legend = FALSE) +
  scale_color_manual(values = axis_color, guide = "none") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  theme_classic(base_size = 11) +
  labs(x = "Gene rank",
       y = expression(avg~log[2]~FC),
       title = "CM3 markers — Lmna among genes from 4 nuclear/proteostasis pathways",
       caption = "Protein-coding genes only (EnsDb.Mmusculus.v79)")
print(p)
ggsave("CM3_marker_rankplot_4pathway.pdf", p, width = 7, height = 5)

