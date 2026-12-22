library(Seurat)
library(ggplot2)
library(DoubletFinder)
library(patchwork)
library(SingleR)
library(celldex)
library(SummarizedExperiment)
library(Matrix)
library(BiocParallel)
library(dplyr)
library(monocle3)
library(CellChat)
library(ggrepel)

# (1)load the data
data_folder <- getwd()

files <- sort(list.files(
  data_folder,
  pattern = "cell\\.counts\\.matrices\\.rds$",
  full.names = TRUE
))
print(basename(files))

names <- c(
  "COVID556",
  "COVID557",
  "COVID558",
  "HIP043"
)

slist <- list()

for (i in seq_along(files)) {

  data <- readRDS(files[i])

  exon_counts <- data[["exon"]]

  slist[[names[i]]] <- CreateSeuratObject(
    counts = exon_counts,
    project = names[i]
  )
}

cat("\n")

print(paste('This has 3 different matrix for each sample:', toString(names(data ))))
#This has 3 different matrix for each sample:exon, intron and spanning

cat("\n")


print(paste('Exon: Reads asigned to exonic regions in genes
            Intron: Reads assigned to intronic regions in genes'))
cat("\n")       


print(paste('Selected exon for its mature mRNA which provides clean info for down stram analysis.  '))

cat("\n")

print(names(slist))

print(lapply(slist, dim))

print(lapply(slist, function(x) {
  head(x@meta.data)
}))
# (2)add metadata

given_data <- data.frame(
  Sample = c("COVID556", "COVID557", "COVID558", "HIP043"),
  Donor = c("C2", "C3", "C4", "H4"),
  Sex = c("M", "M", "M", "M"),
  Condition = c("COVID", "COVID", "COVID", "Healthy")
)

rownames(given_data) <- given_data$Sample

for (i in names(slist)) {
  slist[[i]]$Donor <- given_data[i, "Donor", drop = TRUE]
  slist[[i]]$Sex <- given_data[i, "Sex", drop = TRUE]
  slist[[i]]$Condition <- given_data[i, "Condition", drop = TRUE]
}

print(table(slist$HIP043$Condition))
print(head(slist$COVID558@meta.data))


cat("\n")

# (3)report raw data information

report <- data.frame(
  Sample = character(),
  Cells = integer(),
  Exon_UMIs = numeric(),
  Intron_UMIs = numeric(),
  Spanning_UMIs = numeric(),
  Exon_Genes = integer(),
  Intron_Genes = integer(),
  Spanning_Genes = integer()
)

for (i in seq_along(files)) {

  data <- readRDS(files[i])

  exon_counts <- data[["exon"]]
  intron_counts <- data[["intron"]]
  spanning_counts <- data[["spanning"]]

  report[i, ] <- list(
    names[i],
    ncol(exon_counts),
    sum(exon_counts),
    sum(intron_counts),
    sum(spanning_counts),
    nrow(exon_counts),
    nrow(intron_counts),
    nrow(spanning_counts)
  )
}

print(report)

cat("\n")       


print(paste('nCount_RNA: Sum of all UMI counts across genes for each cell (matrix column) and for nFeature_RNA: Number of genes with a non-zero count in each cell (matrix column). '))

cat("\n")


par(mfrow = c(2, 2))

for (i in names(slist)) {

  umicounts <- slist[[i]]$nCount_RNA

  hist(
    log10(umicounts),
    breaks = 50,
    main = paste("UMIs per cell:", i),
    xlab = "log10(UMIs per cell)",
    ylab = "Number of cells",
    col = "lightblue",
    border = "white"
  )
}

par(mfrow = c(1, 1))
# (4)save your objects

saveRDS(slist, file = "TASK OF WEEK1.rds")

#week2
slist <- readRDS("TASK OF WEEK1.rds")

print(names(slist))
# (5.1)QC & filtering
for (i in names(slist)) {

  slist[[i]][["percent.mt"]] <-
    PercentageFeatureSet(
      slist[[i]],
      pattern = "^MT-"
    )
}


for (i in names(slist)) {

  cat("\nSample:", i, "\n")

  print(summary(slist[[i]]$percent.mt))
}

print(paste("Mitochondrial percentage helps to identify low quality cells because it can be seen in damaged or stressed cells, that's why it is used as a QC metric."))



par(mfrow = c(4, 3))

for (i in names(slist)) {


  hist(
    log10(slist[[i]]$nFeature_RNA),
    breaks = 50,
    main = paste("Genes per cell:", i),
    xlab = "log10(Number of genes)",
    ylab = "Number of cells",
    col = "lightblue"
  )

  hist(
    log10(slist[[i]]$nCount_RNA),
    breaks = 50,
    main = paste("UMIs per cell:", i),
    xlab = "log10(Number of UMIs)",
    ylab = "Number of cells",
    col = "lightgreen"
  )

  hist(
    slist[[i]]$percent.mt,
    breaks = 50,
    main = paste("Mitochondrial percentage:", i),
    xlab = "Mitochondrial percentage (%)",
    ylab = "Number of cells",
    col = "lightpink"
  )
}

par(mfrow = c(1, 1))



cells_before <- sapply(slist, ncol)

slist[["COVID556"]] <- subset(
  slist[["COVID556"]],
  subset = nFeature_RNA > 200 & nFeature_RNA < 2500 &
           nCount_RNA > 300 & nCount_RNA < 8000 &
           percent.mt < 15
)

slist[["COVID557"]] <- subset(
  slist[["COVID557"]],
  subset = nFeature_RNA > 300 & nFeature_RNA < 3000 &
           nCount_RNA > 400 & nCount_RNA < 10000 &
           percent.mt < 15
)

slist[["COVID558"]] <- subset(
  slist[["COVID558"]],
  subset = nFeature_RNA > 200 & nFeature_RNA < 2500 &
           nCount_RNA > 300 & nCount_RNA < 8000 &
           percent.mt < 15
)

slist[["HIP043"]] <- subset(
  slist[["HIP043"]],
  subset = nFeature_RNA > 300 & nFeature_RNA < 2500 &
           nCount_RNA > 400 & nCount_RNA < 8000 &
           percent.mt < 15
)


print(paste("Low nFeature/nCount (>200–300 / >300–400): Cuts at the log10 ≈ 2.5 valley/left tail; removes empty droplets and debris.High nFeature/nCount (<2500–3000 / <8000–10000): Cuts off the right tail (log10 > 3.4 / 3.9); removes doublets. High percent.mt (<15%): Cuts off the tail past the 2–10% peak; removes dead/ruptured cells."))


cells_after <- sapply(slist, ncol)

qc_summary <- data.frame(
  Sample = names(slist),
  Condition = sapply(slist, function(x) unique(x$Condition)),
  CBefore = cells_before,
  CAfter = cells_after,
  CRemoved = cells_before - cells_after,
  Percent_Retained = round((cells_after / cells_before) * 100, 2)
)

print(qc_summary)

# (5.2)normalization and feature selection

for (i in names(slist)) {
  slist[[i]] <- NormalizeData(
    slist[[i]],
    normalization.method = "LogNormalize",
    scale.factor = 10000
  )
}

for (i in names(slist)) {
  slist[[i]] <- FindVariableFeatures(
    slist[[i]],
    selection.method = "vst",
    nfeatures = 2000
  )
}

print(paste(" this scales each gene's count by the cell's total UMIs, multiplies by 10,000, and takes the log1p and fixes differences in sequencing depth between cells & tames extreme count values so comparisons aren't skewed."))

top10_HIP043 <- head(VariableFeatures(slist[["HIP043"]]), 10)
print(top10_HIP043)

plot_var <- VariableFeaturePlot(slist[["HIP043"]])
plot_var_labeled <- LabelPoints(
  plot = plot_var,
  points = top10_HIP043,
  repel = TRUE
)
print(plot_var_labeled)

print(paste("mostly cell markers & immune genes, &  keep only variable genes next to cut noise from flat genes & speed up PCA"))

# (5.3)doblet removal

for (i in names(slist)) {
  slist[[i]] <- ScaleData(slist[[i]], verbose = FALSE)
  slist[[i]] <- RunPCA(slist[[i]], npcs = 20, verbose = FALSE)
  slist[[i]] <- FindNeighbors(slist[[i]], dims = 1:15, verbose = FALSE)
  slist[[i]] <- FindClusters(slist[[i]], resolution = 0.5, verbose = FALSE)
}
kept_5.1 <- lapply(slist, colnames)
optimal_pK <- numeric(length(slist))
names(optimal_pK) <- names(slist)

par(mfrow = c(2, 2))
for (i in names(slist)) {
  sweep.res <- paramSweep(slist[[i]], PCs = 1:15, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  
  bcmvn$pK_num <- as.numeric(as.character(bcmvn$pK))
  optimal_pK[i] <- bcmvn$pK_num[which.max(bcmvn$BCmetric)]
  
  plot(bcmvn$pK_num, bcmvn$BCmetric, type = "b", main = i, xlab = "pK", ylab = "BCmetric")
}
par(mfrow = c(1, 1))

print(optimal_pK)

print(paste("took highest bcmetric peak as here singlets and artificial doublets separate best."))
expected_rates <- c(
  COVID556 = 0.03,
  COVID557 = 0.03,
  COVID558 = 0.03,
  HIP043   = 0.03
)

doublets_removed <- numeric(length(slist))
names(doublets_removed) <- names(slist)

for (i in names(slist)) {
  homotypic.prop <- modelHomotypic(slist[[i]]$seurat_clusters)
  nExp <- round(expected_rates[i] * ncol(slist[[i]]) * (1 - homotypic.prop))
  
  slist[[i]] <- doubletFinder(
    slist[[i]],
    PCs = 1:15,
    pN = 0.25,
    pK = optimal_pK[i],
    nExp = nExp,
    sct = FALSE
  )
  
  df_col <- grep("^DF\\.classifications", colnames(slist[[i]]@meta.data), value = TRUE)
  doublets_removed[i] <- sum(slist[[i]]@meta.data[[df_col]] == "Doublet")
  slist[[i]] <- subset(slist[[i]], cells = colnames(slist[[i]])[slist[[i]]@meta.data[[df_col]] == "Singlet"])
}

qc_summary$Doublets_Removed <- doublets_removed
qc_summary$Cells_Remaining <- sapply(slist, ncol)
print(qc_summary)

print(paste("2 low ount cells stuck together can still have normal total counts and pass Task 5.1, while DoubletFinder catches their mixed cell-type profile in PCA space.  cells only double up within the same sample and have different cell counts, doublet rates, and pK , merging first makes fake cross sample doublets and messes up neighbour. "))

# (5.4)merging

merged_obj <- merge(slist[[1]], y = slist[2:4], add.cell.ids = names(slist))
merged_obj <- FindVariableFeatures(merged_obj, nfeatures = 2000, verbose = FALSE)
merged_obj <- ScaleData(merged_obj, verbose = FALSE)
merged_obj <- RunPCA(merged_obj, npcs = 20, verbose = FALSE)
merged_obj <- RunUMAP(merged_obj, dims = 1:20, verbose = FALSE)


features <- SelectIntegrationFeatures(object.list = slist, nfeatures = 2000)
anchors <- FindIntegrationAnchors(object.list = slist, anchor.features = features, dims = 1:20, verbose = FALSE)
integrated_obj <- IntegrateData(anchorset = anchors, dims = 1:20, verbose = FALSE)

DefaultAssay(integrated_obj) <- "integrated"
integrated_obj <- ScaleData(integrated_obj, verbose = FALSE)
integrated_obj <- RunPCA(integrated_obj, npcs = 20, verbose = FALSE)
integrated_obj <- RunUMAP(integrated_obj, dims = 1:20, verbose = FALSE)

p1 <- DimPlot(merged_obj, reduction = "umap", group.by = "orig.ident") + ggtitle("A: Merged - Sample")
p2 <- DimPlot(merged_obj, reduction = "umap", group.by = "Condition") + ggtitle("A: Merged - Condition")
p3 <- DimPlot(integrated_obj, reduction = "umap", group.by = "orig.ident") + ggtitle("B: Integrated - Sample")
p4 <- DimPlot(integrated_obj, reduction = "umap", group.by = "Condition") + ggtitle("B: Integrated - Condition")

print((p1 | p2) / (p3 | p4))

#bonus
raw_dir <- getwd()
all_rds <- list.files(raw_dir, pattern = "cell\\.counts\\.matrices\\.rds$", full.names = TRUE)

sample_map <- c(
  COVID556 = "556",
  COVID557 = "557",
  COVID558 = "558",
  HIP043   = "HIP043"
)

bonus_df <- do.call(rbind, lapply(names(sample_map), function(s) {
  f <- grep(sample_map[s], all_rds, value = TRUE)[1]
  d <- readRDS(f)
  intron_frac <- Matrix::colSums(d$intron) / (Matrix::colSums(d$exon) + Matrix::colSums(d$intron) + Matrix::colSums(d$spanning))
  status <- ifelse(colnames(d$exon) %in% kept_5.1[[s]], "Kept", "Removed")
  data.frame(Sample = s, Intron_Frac = intron_frac, Status = status)
}))

boxplot(Intron_Frac ~ Status + Sample, data = bonus_df, col = c("lightblue", "salmon"), las = 2, ylab = "Intronic UMI Fraction", main = "Intronic UMI Fraction: Kept vs Removed (Task 5.1)")
print(tapply(bonus_df$Intron_Frac, list(bonus_df$Sample, bonus_df$Status), median))

print(paste("Removed cells have a higher intronic fraction than kept cells. Intronic reads  nuclear pre-mRNA vs. cytoplasmic exonic mRNA, so shifts reveal cell damage and help filter bad cells alongside percent.mt"))

# (6.1) dimensionality reduction

DefaultAssay(merged_obj) <- "RNA"
merged_obj <- RunPCA(merged_obj, npcs = 50, verbose = FALSE)

DefaultAssay(integrated_obj) <- "integrated"
integrated_obj <- RunPCA(integrated_obj, npcs = 50, verbose = FALSE)

e1 <- ElbowPlot(merged_obj, ndims = 50) +
  geom_vline(xintercept = 15, linetype = "dashed", color = "red") +
  ggtitle("Dataset A (Merged): Elbow Plot")

e2 <- ElbowPlot(integrated_obj, ndims = 50) +
  geom_vline(xintercept = 15, linetype = "dashed", color = "red") +
  ggtitle("Dataset B (Integrated): Elbow Plot")

print(e1 | e2)

pct_merged <- merged_obj[["pca"]]@stdev^2 / sum(merged_obj[["pca"]]@stdev^2) * 100
pct_integ  <- integrated_obj[["pca"]]@stdev^2 / sum(integrated_obj[["pca"]]@stdev^2) * 100
cat("Cumulative variance (top 15 PCs of 50) - Merged:", round(sum(pct_merged[1:15]), 2), "%\n")
cat("Cumulative variance (top 15 PCs of 50) - Integrated:", round(sum(pct_integ[1:15]), 2), "%\n")


selected_pcs <- 1:15

#(6.2)clustering
merged_obj <- RunUMAP(merged_obj, reduction = "pca", dims = selected_pcs, verbose = FALSE)
integrated_obj <- RunUMAP(integrated_obj, reduction = "pca", dims = selected_pcs, verbose = FALSE)

u1 <- DimPlot(merged_obj, reduction = "umap", group.by = "orig.ident") +
  ggtitle("Dataset A (Merged) - Sample (15 PCs)")
u2 <- DimPlot(merged_obj, reduction = "umap", group.by = "Condition") +
  ggtitle("Dataset A (Merged) - Condition (15 PCs)")

u3 <- DimPlot(integrated_obj, reduction = "umap", group.by = "orig.ident") +
  ggtitle("Dataset B (Integrated) - Sample (15 PCs)")
u4 <- DimPlot(integrated_obj, reduction = "umap", group.by = "Condition") +
  ggtitle("Dataset B (Integrated) - Condition (15 PCs)")

print((u1 | u2) / (u3 | u4))


merged_obj <- FindNeighbors(merged_obj, reduction = "pca", dims = selected_pcs, verbose = FALSE)
merged_obj <- FindClusters(merged_obj, resolution = 0.35, verbose = FALSE)

integrated_obj <- FindNeighbors(integrated_obj, reduction = "pca", dims = selected_pcs, verbose = FALSE)
integrated_obj <- FindClusters(integrated_obj, resolution = 0.4, verbose = FALSE)

cat("Number of Louvain clusters - Dataset A (Merged):", length(unique(merged_obj$seurat_clusters)), "\n")
cat("Number of Louvain clusters - Dataset B (Integrated):", length(unique(integrated_obj$seurat_clusters)), "\n")

c1 <- DimPlot(merged_obj, reduction = "umap", label = TRUE) + ggtitle("A: Merged Louvain Clusters")
c2 <- DimPlot(integrated_obj, reduction = "umap", label = TRUE) + ggtitle("B: Integrated Louvain Clusters")
print(c1 | c2)

snn_graph <- igraph::graph_from_adjacency_matrix(
  integrated_obj@graphs$integrated_snn,
  mode = "undirected",
  weighted = TRUE
)
leiden_res <- igraph::cluster_leiden(
  snn_graph,
  objective_function = "modularity",
  resolution_parameter = 0.4
)
integrated_obj$leiden_clusters <- factor(leiden_res$membership)

louvain_vs_leiden <- table(
  Louvain = integrated_obj$seurat_clusters,
  Leiden = integrated_obj$leiden_clusters
)
print(louvain_vs_leiden)

cat("\nCells per cluster and sample - Dataset A (Merged):\n")
tab_A <- table(Cluster = merged_obj$seurat_clusters, Sample = merged_obj$orig.ident)
print(tab_A)

cat("\nCells per cluster and sample - Dataset B (Integrated):\n")
tab_B <- table(Cluster = integrated_obj$seurat_clusters, Sample = integrated_obj$orig.ident)
print(tab_B)

print(VlnPlot(merged_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size = 0))
print(VlnPlot(integrated_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size = 0))

cat("\nQC summary for Cluster 1 vs other clusters in Dataset B:\n")
print(tapply(integrated_obj$nFeature_RNA, integrated_obj$seurat_clusters == "1", summary))
print(tapply(integrated_obj$nCount_RNA, integrated_obj$seurat_clusters == "1", summary))
print(tapply(integrated_obj$percent.mt, integrated_obj$seurat_clusters == "1", summary))

DefaultAssay(integrated_obj) <- "RNA"
markers_c1 <- FindMarkers(integrated_obj, ident.1 = "1", only.pos = TRUE, min.pct = 0.25)
print(head(markers_c1[order(-markers_c1$avg_log2FC), ], 15))

DefaultAssay(integrated_obj) <- "integrated"
saveRDS(merged_obj, file = "week2_merged_A.rds")
saveRDS(integrated_obj, file = "week2_integrated_B.rds")

#week3

out_A <- "week3_merged_A_annotated.rds"
out_B <- "week3_integrated_B_annotated.rds"

bpp <- MulticoreParam(workers = 2, progressbar = TRUE)

get_sparse_mat <- function(obj) {
  DefaultAssay(obj) <- "RNA"
  m <- GetAssayData(obj, assay = "RNA", slot = "data")
  if (nrow(m) == 0 || ncol(m) == 0) {
    obj <- NormalizeData(obj, assay = "RNA", verbose = FALSE)
    m <- GetAssayData(obj, assay = "RNA", slot = "data")
  }
  m <- as(m, "dgCMatrix")
  rownames(m) <- as.character(rownames(m))
  colnames(m) <- as.character(colnames(m))
  m
}

ref               <- celldex::HumanPrimaryCellAtlasData()
ref_mat           <- as.matrix(assay(ref, "logcounts"))
rownames(ref_mat) <- as.character(rownames(ref))
ref_labels        <- as.character(colData(ref)$label.main)

mat_A  <- get_sparse_mat(merged_obj)
pred_A <- SingleR(test = mat_A, ref = ref_mat, labels = ref_labels, BPPARAM = bpp)
merged_obj$SingleR_label <- pred_A$labels
saveRDS(merged_obj, out_A)
rm(mat_A, pred_A); gc()

mat_B  <- get_sparse_mat(integrated_obj)
pred_B <- SingleR(test = mat_B, ref = ref_mat, labels = ref_labels, BPPARAM = bpp)
integrated_obj$SingleR_label <- pred_B$labels
saveRDS(integrated_obj, out_B)
rm(mat_B, pred_B); gc()

p_a <- DimPlot(
  merged_obj,
  reduction = "umap",
  group.by = "SingleR_label",
  label = TRUE,
  repel = FALSE,
  label.size = 3
) + NoLegend() + ggtitle("set A (Merged) - SingleR")

p_b <- DimPlot(
  integrated_obj,
  reduction = "umap",
  group.by = "SingleR_label",
  label = TRUE,
  repel = FALSE,
  label.size = 3
) + ggtitle("set  B (Integrated) - SingleR")

print(p_a | p_b)

#(7.2)
if (!exists("merged_obj") && file.exists("week3_merged_A_annotated.rds")) {
  merged_obj <- readRDS("week3_merged_A_annotated.rds")
}
if (!exists("integrated_obj") && file.exists("week3_integrated_B_annotated.rds")) {
  integrated_obj <- readRDS("week3_integrated_B_annotated.rds")
}

sample_col <- "orig.ident"
clust_col_A <- intersect(c("RNA_snn_res.0.35", "seurat_clusters"), colnames(merged_obj@meta.data))[1]
clust_col_B <- intersect(c("integrated_snn_res.0.4", "seurat_clusters"), colnames(integrated_obj@meta.data))[1]


p1_A_cell <- DimPlot(merged_obj, reduction = "umap", group.by = "SingleR_label", label = TRUE, repel = FALSE, label.size = 2.5) +
  NoLegend() + ggtitle("A (Merged): SingleR")
p1_A_samp <- DimPlot(merged_obj, reduction = "umap", group.by = sample_col) +
  ggtitle("A (Merged): By Sample")

p1_B_cell <- DimPlot(integrated_obj, reduction = "umap", group.by = "SingleR_label", label = TRUE, repel = FALSE, label.size = 2.5) +
  NoLegend() + ggtitle("B (Integrated): SingleR")
p1_B_samp <- DimPlot(integrated_obj, reduction = "umap", group.by = sample_col) +
  ggtitle("B (Integrated): By Sample")

print((p1_A_cell | p1_A_samp) / (p1_B_cell | p1_B_samp))

print(table(
  CellType = merged_obj$SingleR_label,
  Sample   = merged_obj[[sample_col, drop = TRUE]],
  useNA    = "ifany"
))

tab_clust_samp_A <- table(
  Cluster = merged_obj[[clust_col_A, drop = TRUE]],
  Sample  = merged_obj[[sample_col, drop = TRUE]]
)
print(tab_clust_samp_A)

pct_clust_samp_A <- round(prop.table(tab_clust_samp_A, margin = 1) * 100, 1)
print(pct_clust_samp_A)

print(table(
  Cluster  = merged_obj[[clust_col_A, drop = TRUE]],
  CellType = merged_obj$SingleR_label,
  useNA    = "ifany"
))

Idents(integrated_obj) <- clust_col_B
chosen_obj <- integrated_obj
DefaultAssay(chosen_obj) <- "RNA"

#(7.3)

Idents(chosen_obj) <- "integrated_snn_res.0.4"
DefaultAssay(chosen_obj) <- "RNA"
all_markers <- FindAllMarkers(
  chosen_obj,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

top5_markers <- all_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) %>%
  ungroup()

print(as.data.frame(top5_markers[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")]))

top5_summary <- top5_markers %>%
  group_by(cluster) %>%
  summarise(Top_5_Markers = paste(gene, collapse = ", "))
print(as.data.frame(top5_summary))

table2_genes <- c(
  "IL7R", "CCR7", "CD3D", "CD3E",               
  "CD8A", "CD8B", "GZMK",                       
  "NKG7", "GNLY", "KLRD1", "NCAM1",             
  "MS4A1", "CD79A", "CD79B", "IGHM",           
  "MZB1", "JCHAIN", "IGHG1", "XBP1",            
  "CD14", "LYZ", "S100A8", "S100A9",            
  "FCGR3A", "MS4A7", "LST1",                    
  "FCER1A", "CST3", "CLEC10A",                
  "LILRA4", "IL3RA", "IRF7",                    
  "PPBP", "PF4", "GNG11",                       
  "HBA1", "HBA2", "HBB",                        
  "MKI67", "TOP2A"                              
)
table2_genes_present <- intersect(table2_genes, rownames(chosen_obj))

p_dot <- DotPlot(chosen_obj, features = table2_genes_present, assay = "RNA") +
  RotatedAxis() +
  ggtitle("Canonical Marker Gene Expression Across Louvain Clusters set B")
print(p_dot)

print(table(Cluster = Idents(chosen_obj), SingleR = chosen_obj$SingleR_label, useNA = "ifany"))

cluster_to_detailed <- c(
  "0"  = "0 (CD4 T)",
  "1"  = "1 (PB/Mixed)",
  "2"  = "2 (CD8 T)",
  "3"  = "3 (NK)",
  "4"  = "4 (Mono)",
  "5"  = "5 (B)",
  "6"  = "6 (CD4 T)",
  "7"  = "7 (PB)",
  "8"  = "8 (Prolif)",
  "9"  = "9 (Plt)",
  "10" = "10 (HSPC)",
  "11" = "11 (RBC)",
  "12" = "12 (Neu)",
  "13" = "13 (pDC)"
)
chosen_obj$manual_cluster_label <- unname(cluster_to_detailed[as.character(chosen_obj$integrated_snn_res.0.4)])

cluster_to_merged_celltype <- c(
  "0"  = "CD4 T",
  "1"  = "PB/Mixed",
  "2"  = "CD8 T",
  "3"  = "NK",
  "4"  = "Mono",
  "5"  = "B",
  "6"  = "CD4 T",
  "7"  = "PB",
  "8"  = "Prolif",
  "9"  = "Plt",
  "10" = "HSPC",
  "11" = "RBC",
  "12" = "Neu",
  "13" = "pDC"
)
chosen_obj$manual_celltype <- unname(cluster_to_merged_celltype[as.character(chosen_obj$integrated_snn_res.0.4)])

print(sort(table(chosen_obj$manual_celltype), decreasing = TRUE))

p_man_clust <- DimPlot(
  chosen_obj,
  reduction = "umap",
  group.by = "manual_cluster_label",
  label = TRUE,
  repel = TRUE,
  label.size = 3.2
) + ggtitle("Manual Annotation (Cluster + Cell Type)")

p_man_merged <- DimPlot(
  chosen_obj,
  reduction = "umap",
  group.by = "manual_celltype",
  label = TRUE,
  repel = TRUE,
  label.size = 3.5
) + ggtitle("Manual Annotation (Merged Cell Types)")

p_auto_comp <- DimPlot(
  chosen_obj,
  reduction = "umap",
  group.by = "SingleR_label",
  label = TRUE,
  repel = TRUE,
  label.size = 3
) + NoLegend() + ggtitle("Automatic Annotation (SingleR - HPCA)")

print((p_man_clust | p_man_merged) / p_auto_comp)

print(table(Manual = chosen_obj$manual_celltype, SingleR = chosen_obj$SingleR_label, useNA = "ifany"))

sep_genes <- c("IL7R", "MS4A1", "LYZ")
Idents(chosen_obj) <- "manual_celltype"

p_vln_3 <- VlnPlot(
  chosen_obj,
  features = sep_genes,
  assay = "RNA",
  pt.size = 0,
  ncol = 3
)

p_feat_3 <- FeaturePlot(
  chosen_obj,
  features = sep_genes,
  reduction = "umap",
  ncol = 3
)

print(p_vln_3 / p_feat_3)

#7.4


if (!exists("chosen_obj") && file.exists("week3_B_manual_annotated.rds")) {
  chosen_obj <- readRDS("week3_B_manual_annotated.rds")
}

prop_df <- chosen_obj@meta.data %>%
  group_by(orig.ident, manual_celltype) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(orig.ident) %>%
  mutate(
    Total = sum(Count),
    Proportion = Count / Total,
    Percent = round(Proportion * 100, 2)
  ) %>%
  ungroup()

print(as.data.frame(prop_df))

prop_wide <- prop_df %>%
  select(manual_celltype, orig.ident, Percent) %>%
  tidyr::pivot_wider(names_from = orig.ident, values_from = Percent, values_fill = 0)
print(as.data.frame(prop_wide))

p_prop_stacked <- ggplot(prop_df, aes(x = orig.ident, y = Proportion, fill = manual_celltype)) +
  geom_bar(stat = "identity", position = "fill", color = "white", linewidth = 0.2) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    title = "Cell-Type Proportions per Sample set B - Manual Annotation",
    x = "Sample",
    y = "Cell-Type Proportion (%)",
    fill = "Cell Type"
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

p_prop_grouped <- ggplot(prop_df, aes(x = manual_celltype, y = Percent, fill = orig.ident)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8)) +
  labs(
    title = "Cell-Type Percentages Across Samples",
    x = "Manual Cell Type",
    y = "Percentage of Sample (%)",
    fill = "Sample"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p_prop_stacked / p_prop_grouped)

#8

if (!exists("chosen_obj") && file.exists("week3_B_manual_annotated.rds")) {
  chosen_obj <- readRDS("week3_B_manual_annotated.rds")
}

DefaultAssay(chosen_obj) <- "RNA"
Idents(chosen_obj) <- "manual_celltype"

cond_vals <- unique(as.character(chosen_obj$Condition))
covid_val <- grep("COVID", cond_vals, value = TRUE, ignore.case = TRUE)[1]
healthy_val <- setdiff(cond_vals, covid_val)[1]

de_mono <- FindMarkers(
  chosen_obj,
  assay = "RNA",
  ident.1 = covid_val,
  ident.2 = healthy_val,
  group.by = "Condition",
  subset.ident = "Mono",
  min.pct = 0.1,
  logfc.threshold = 0
)
de_mono$gene <- rownames(de_mono)

sig_mono <- de_mono %>% filter(p_val_adj < 0.05 & abs(avg_log2FC) > 0.25)

top10_up_mono <- sig_mono %>%
  filter(avg_log2FC > 0) %>%
  slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE)

top10_down_mono <- sig_mono %>%
  filter(avg_log2FC < 0) %>%
  slice_min(order_by = avg_log2FC, n = 10, with_ties = FALSE)

cat("\n--- Top 10 Upregulated Genes in CD14 Monocytes (COVID-19 vs Healthy) ---\n")
print(top10_up_mono[, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")])

cat("\n--- Top 10 Downregulated Genes in CD14 Monocytes (COVID-19 vs Healthy) ---\n")
print(top10_down_mono[, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")])

de_mono <- de_mono %>%
  mutate(
    Direction = case_when(
      p_val_adj < 0.05 & avg_log2FC > 0.25  ~ "Upregulated",
      p_val_adj < 0.05 & avg_log2FC < -0.25 ~ "Downregulated",
      TRUE                                  ~ "Not Significant"
    ),
    neg_log10_padj = -log10(pmax(p_val_adj, 1e-300)),
    label = ifelse(gene %in% c(top10_up_mono$gene, top10_down_mono$gene), gene, "")
  )

p_volcano_mono <- ggplot(de_mono, aes(x = avg_log2FC, y = neg_log10_padj, color = Direction)) +
  geom_point(alpha = 0.65, size = 1.4) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_text_repel(aes(label = label), size = 3, max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = c("Upregulated" = "#D55E00", "Downregulated" = "#0072B2", "Not Significant" = "grey70")) +
  labs(
    title = "CD14 Monocytes: COVID-19 vs. Healthy",
    x = "Average log2 Fold Change (COVID-19 / Healthy)",
    y = "-log10 Adjusted P-value"
  ) +
  theme_minimal(base_size = 12)
print(p_volcano_mono)

de_list <- list("Mono" = de_mono)

for (ct in c("CD4 T", "CD8 T", "NK", "B")) {
  res <- FindMarkers(
    chosen_obj,
    assay = "RNA",
    ident.1 = covid_val,
    ident.2 = healthy_val,
    group.by = "Condition",
    subset.ident = ct,
    min.pct = 0.1,
    logfc.threshold = 0.25
  )
  res$gene <- rownames(res)
  de_list[[ct]] <- res
}

de_counts <- lapply(names(de_list), function(ct) {
  df <- de_list[[ct]] %>% filter(p_val_adj < 0.05 & abs(avg_log2FC) > 0.25)
  data.frame(
    CellType = ct,
    Upregulated = sum(df$avg_log2FC > 0.25),
    Downregulated = sum(df$avg_log2FC < -0.25),
    Total_DEGs = nrow(df)
  )
}) %>% bind_rows()

print(de_counts)

up_genes_by_ct <- lapply(names(de_list), function(ct) {
  de_list[[ct]] %>%
    filter(p_val_adj < 0.05 & avg_log2FC > 0.25) %>%
    pull(gene)
})
names(up_genes_by_ct) <- names(de_list)

shared_up_table <- sort(table(unlist(up_genes_by_ct)), decreasing = TRUE)

print(shared_up_table[shared_up_table > 1])

print(shared_up_table[shared_up_table >= 4])

mono_obj <- subset(chosen_obj, idents = "Mono")
Idents(mono_obj) <- "orig.ident"

cxcl8_gene <- intersect(c("CXCL8", "IL8"), rownames(mono_obj))

genes_part3 <- c(
  # ISGs
  "ISG15", "IFI6", "IFI27", "IFITM3", "MX1", "IFI44L",
  # HLA class II
  "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "CD74",
  # Pro-inflammatory cytokines
  "TNF", "IL6", "IL1B", "CCL3", "CCL4", "CXCL2", cxcl8_gene
)

genes_part3_present <- intersect(genes_part3, rownames(mono_obj))
print(genes_part3_present)

p_dot_mono_samples <- DotPlot(
  mono_obj,
  features = genes_part3_present,
  assay = "RNA"
) +
  RotatedAxis() +
  ggtitle("ISGs, HLA Class II & Pro-inflammatory Cytokines in CD14 Monocytes by Sample")
print(p_dot_mono_samples)

#9



up_genes_mono <- de_mono %>%
  filter(p_val_adj < 0.05 & avg_log2FC > 0.25) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n = 100) %>%
  pull(gene)

down_genes_mono <- de_mono %>%
  filter(p_val_adj < 0.05 & avg_log2FC < -0.25) %>%
  arrange(avg_log2FC) %>%
  slice_head(n = 100) %>%
  pull(gene)

enr_up_res <- enrichR::enrichr(up_genes_mono, databases = "GO_Biological_Process_2021")
enr_down_res <- enrichR::enrichr(down_genes_mono, databases = "GO_Biological_Process_2021")

go_up <- enr_up_res[["GO_Biological_Process_2021"]] %>% arrange(P.value)
go_down <- enr_down_res[["GO_Biological_Process_2021"]] %>% arrange(P.value)

cat("\n--- Top 5 Upregulated GO Biological Processes (2021) in CD14 Monocytes ---\n")
print(head(go_up[, c("Term", "Overlap", "P.value", "Adjusted.P.value", "Genes")], 5))

cat("\n--- Top 5 Downregulated GO Biological Processes (2021) in CD14 Monocytes ---\n")
print(head(go_down[, c("Term", "Overlap", "P.value", "Adjusted.P.value", "Genes")], 5))

p_go_up <- ggplot(head(go_up, 10), aes(x = reorder(Term, -log10(P.value)), y = -log10(P.value))) +
  geom_bar(stat = "identity", fill = "#D55E00") +
  coord_flip() +
  labs(
    title = "Upregulated in CD14 Monocytes (GO BP 2021)",
    x = NULL,
    y = "-log10(P-value)"
  ) +
  theme_minimal(base_size = 10)

p_go_down <- ggplot(head(go_down, 10), aes(x = reorder(Term, -log10(P.value)), y = -log10(P.value))) +
  geom_bar(stat = "identity", fill = "#0072B2") +
  coord_flip() +
  labs(
    title = "Downregulated in CD14 Monocytes (GO BP 2021)",
    x = NULL,
    y = "-log10(P-value)"
  ) +
  theme_minimal(base_size = 10)

p_enrich_mono <- p_go_up / p_go_down
print(p_enrich_mono)

#week4

obj <- chosen_obj
DefaultAssay(obj) <- "RNA"

# 10.1
to_cds <- function(seu, use_part = FALSE) {
  cnt <- GetAssayData(seu, layer = "counts")
  cds <- new_cell_data_set(cnt, seu@meta.data, data.frame(gene_short_name = rownames(cnt), row.names = rownames(cnt)))
  reducedDims(cds)$UMAP <- Embeddings(seu, "umap")
  cds <- cluster_cells(cds, reduction_method = "UMAP", cluster_method = "louvain")
  learn_graph(cds, use_partition = use_part)
}

cds_all <- to_cds(obj, use_part = TRUE)
print(length(levels(partitions(cds_all))))
print(table(partitions(cds_all), obj$manual_celltype))

print(
  plot_cells(cds_all, color_cells_by = "partition", label_leaves = FALSE, label_branch_points = FALSE) |
    plot_cells(cds_all, color_cells_by = "manual_celltype", label_leaves = FALSE, label_branch_points = FALSE)
)

# 10.2
bcells <- subset(obj, subset = manual_celltype %in% c("B", "PB"))
bcells <- RunUMAP(FindClusters(FindNeighbors(RunPCA(ScaleData(FindVariableFeatures(bcells)), npcs = 30, verbose = FALSE), dims = 1:15), resolution = 0.3), dims = 1:15)

markers_b <- FindAllMarkers(bcells, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
markers_b %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 5) %>% print(n = 30)
print(table(Idents(bcells), bcells$SingleR_label))

Idents(bcells) <- recode(Idents(bcells),
  "0" = "Naive B", "1" = "Plasmablasts", "2" = "Memory B",
  "3" = "Proliferating PB", "4" = "NK/CD8 T", "5" = "T cells"
)
bcells$subcluster <- Idents(bcells)
print(DimPlot(bcells, label = TRUE, repel = TRUE))

cds_b <- to_cds(bcells)
v_all <- cds_b@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex[colnames(cds_b), ]
cds_b <- order_cells(cds_b, root_pr_nodes = paste0("Y_", names(which.max(table(v_all[colnames(bcells)[bcells$subcluster == "Naive B"]])))))

print(
  plot_cells(cds_b, color_cells_by = "subcluster", label_leaves = FALSE, label_branch_points = FALSE) |
    plot_cells(cds_b, color_cells_by = "pseudotime", label_leaves = FALSE, label_branch_points = FALSE)
)

b_clean <- subset(bcells, idents = c("Naive B", "Memory B", "Proliferating PB", "Plasmablasts"))
b_clean <- RunUMAP(RunPCA(ScaleData(FindVariableFeatures(b_clean)), npcs = 30, verbose = FALSE), dims = 1:15)

cds_clean <- to_cds(b_clean)
v_clean <- cds_clean@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex[colnames(cds_clean), ]
cds_clean <- order_cells(cds_clean, root_pr_nodes = paste0("Y_", names(which.max(table(v_clean[colnames(b_clean)[b_clean$subcluster == "Naive B"]])))))

print(
  plot_cells(cds_clean, color_cells_by = "subcluster", label_leaves = FALSE, label_branch_points = FALSE) |
    plot_cells(cds_clean, color_cells_by = "pseudotime", label_leaves = FALSE, label_branch_points = FALSE)
)

print(
  plot_genes_in_pseudotime(cds_clean[c("TCL1A", "MS4A1", "MKI67", "PRDM1", "XBP1", "MZB1"), ],
                           color_cells_by = "subcluster", ncol = 2)
)

# 10.3
mono <- subset(obj, subset = manual_celltype %in% c("Mono", "CD14", "CD16"))
mono <- FindVariableFeatures(mono)
mono <- ScaleData(mono)
mono <- RunPCA(mono, npcs = 30, verbose = FALSE)
mono <- FindNeighbors(mono, dims = 1:15)
mono <- FindClusters(mono, resolution = 0.3)
mono <- RunUMAP(mono, dims = 1:15)

markers_mono <- FindAllMarkers(mono, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
markers_mono %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 5) %>% print(n = 40)
print(table(Idents(mono), mono$SingleR_label))

Idents(mono) <- recode(Idents(mono),
  "0" = "CD14 Mono",
  "1" = "ISG+ CD14 Mono",
  "2" = "T/NK (Contaminant)",
  "3" = "Plasmablasts (Contaminant)",
  "4" = "Intermediate Mono",
  "5" = "CD16 Mono",
  "6" = "Platelets (Contaminant)",
  "7" = "B cells (Contaminant)"
)
mono$subcluster <- Idents(mono)
print(DimPlot(mono, label = TRUE, repel = TRUE))

mono_clean <- subset(mono, idents = c("CD14 Mono", "ISG+ CD14 Mono", "Intermediate Mono", "CD16 Mono"))
mono_clean <- FindVariableFeatures(mono_clean)
mono_clean <- ScaleData(mono_clean)
mono_clean <- RunPCA(mono_clean, npcs = 30, verbose = FALSE)
mono_clean <- RunUMAP(mono_clean, dims = 1:15)

print(table(Subcluster = mono_clean$subcluster, Sample = mono_clean$orig.ident))

cds_mono <- to_cds(mono_clean, use_part = FALSE)

cd14_cells <- colnames(mono_clean)[mono_clean$subcluster == "CD14 Mono"]
v_mono <- cds_mono@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex[colnames(cds_mono), ]
root_cd14 <- paste0("Y_", names(which.max(table(v_mono[cd14_cells]))))
cds_mono_cd14 <- order_cells(cds_mono, root_pr_nodes = root_cd14)

p_mono_1 <- plot_cells(cds_mono_cd14, color_cells_by = "subcluster", label_cell_groups = FALSE, label_leaves = FALSE, label_branch_points = FALSE) |
  plot_cells(cds_mono_cd14, color_cells_by = "pseudotime", label_leaves = FALSE, label_branch_points = FALSE) |
  plot_cells(cds_mono_cd14, color_cells_by = "orig.ident", label_cell_groups = FALSE, label_leaves = FALSE, label_branch_points = FALSE)
print(p_mono_1)

genes_mono <- c("S100A8", "VCAN", "HLA-DRA", "FCGR3A", "CDKN1C", "IFI27")
print(plot_genes_in_pseudotime(cds_mono_cd14[genes_mono, ], color_cells_by = "subcluster", ncol = 2))

cd16_cells <- colnames(mono_clean)[mono_clean$subcluster == "CD16 Mono"]
root_cd16 <- paste0("Y_", names(which.max(table(v_mono[cd16_cells]))))
cds_mono_cd16 <- order_cells(cds_mono, root_pr_nodes = root_cd16)

p_mono_2 <- plot_cells(cds_mono_cd16, color_cells_by = "subcluster", label_cell_groups = FALSE, label_leaves = FALSE, label_branch_points = FALSE) |
  plot_cells(cds_mono_cd16, color_cells_by = "pseudotime", label_leaves = FALSE, label_branch_points = FALSE)
print(p_mono_2)

# 11
DefaultAssay(chosen_obj) <- "RNA"

obj_no_rbc <- subset(chosen_obj, subset = manual_celltype != "RBC")
obj_no_rbc$manual_celltype <- droplevels(factor(obj_no_rbc$manual_celltype))
Idents(obj_no_rbc) <- "manual_celltype"

run_cellchat_pipeline <- function(seurat_sub) {
  seurat_sub$manual_celltype <- droplevels(factor(seurat_sub$manual_celltype))
  Idents(seurat_sub) <- "manual_celltype"
  
  data.input <- GetAssayData(seurat_sub, assay = "RNA", slot = "data")
  meta <- seurat_sub@meta.data
  meta$labels <- droplevels(factor(meta$manual_celltype))
  
  cc <- createCellChat(object = data.input, meta = meta, group.by = "labels")
  cc@DB <- CellChatDB.human
  
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  return(cc)
}

seurat_healthy <- subset(obj_no_rbc, subset = Condition == "Healthy")
seurat_covid   <- subset(obj_no_rbc, subset = Condition == "COVID")

print(table(Healthy = seurat_healthy$manual_celltype))
print(table(COVID   = seurat_covid$manual_celltype))

cc_healthy <- run_cellchat_pipeline(seurat_healthy)
cc_covid   <- run_cellchat_pipeline(seurat_covid)

group.new <- levels(cc_covid@idents)
cc_healthy <- liftCellChat(cc_healthy, group.new)

object.list <- list(Healthy = cc_healthy, COVID = cc_covid)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

gg1 <- compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2))
gg2 <- compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2), measure = "weight")
print(gg1 + gg2)

par(mfrow = c(1, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "weight")
par(mfrow = c(1, 1))

cat("\n--- Interaction Counts (Healthy vs COVID) ---\n")
print(cellchat@net$Healthy$count)
print(cellchat@net$COVID$count)
cat("\nTotal outgoing (sender) interactions - Healthy vs COVID:\n")
print(cbind(Healthy = rowSums(cellchat@net$Healthy$count), COVID = rowSums(cellchat@net$COVID$count)))
cat("\nTotal incoming (receiver) interactions - Healthy vs COVID:\n")
print(cbind(Healthy = colSums(cellchat@net$Healthy$count), COVID = colSums(cellchat@net$COVID$count)))

gg_rank1 <- rankNet(cellchat, mode = "comparison", stacked = TRUE, do.stat = TRUE)
gg_rank2 <- rankNet(cellchat, mode = "comparison", stacked = FALSE, do.stat = TRUE)
print(gg_rank1 + gg_rank2)

pathways_healthy <- cc_healthy@netP$pathways
pathways_covid   <- cc_covid@netP$pathways
cat("\nPathways ONLY in COVID:\n")
print(setdiff(pathways_covid, pathways_healthy))
cat("\nPathways ONLY in Healthy:\n")
print(setdiff(pathways_healthy, pathways_covid))

if ("MHC-II" %in% pathways_healthy) {
  print(netAnalysis_contribution(cc_healthy, signaling = "MHC-II") + ggtitle("MHC-II L-R Pairs (Healthy)"))
  netVisual_aggregate(cc_healthy, signaling = "MHC-II", layout = "circle")
  title("MHC-II Signaling (Healthy)")
}
if ("MHC-II" %in% pathways_covid) {
  print(netAnalysis_contribution(cc_covid, signaling = "MHC-II") + ggtitle("MHC-II L-R Pairs (COVID)"))
  netVisual_aggregate(cc_covid, signaling = "MHC-II", layout = "circle")
  title("MHC-II Signaling (COVID)")
}
print(subsetCommunication(cellchat, signaling = "MHC-II"))

