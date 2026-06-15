library(decontX)
library(Seurat)
library(ggplot2)
library(DoubletFinder)
library(paletteer)
library(harmony)

set.seed(666)
mycol <- c('#ce0000',"#F3C300FF" ,"#0067A5FF", "#008856FF","#E25822FF", "#E68FACFF", "#8DB600FF", "#A1CAF1FF","#875692FF", "#882D17FF","#848482FF","#C2B280FF","#F38400FF", "#23452F","#8695b6","#B53E2B"  ,"#F99379FF", "#604E97FF" ,"#B3446CFF", "#654522FF" , "#2B3D26FF","black",'pink','#1fb7bb','#e8027b','#3366cc','#109618','#bd820b')
setwd("~/PAAD/singlecell/GSE212966")

# Load external DoubletFinder environment data as requested
load('/home/data/t190626/support/DoubletFinder.Rdata')

samples <- c(paste0("PDAC", 1:6), paste0("ADJ", 1:6))

# Execute reading, quality control, and doublet removal across all samples sequentially
seu_list <- lapply(samples, function(sample_id) {
  
  # Step 1: Read 10X data and initialize Seurat object with metadata
  count <- Read10X(paste0("./", sample_id, "/"))
  seu <- CreateSeuratObject(counts = count, project = sample_id, min.cells = 10, min.features = 500)
  seu$Type <- ifelse(grepl("PDAC", sample_id), 'PDAC', 'ADJ')
  seu$Sample <- ifelse(grepl("PDAC", sample_id), sub("PDAC", "Case", sample_id), sub("ADJ", "Adj", sample_id))
  
  # Step 2: Calculate mitochondrial percentage and filter low-quality cells
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  print(VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt")))
  seu <- subset(seu, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & nCount_RNA < 30000 & percent.mt < 20)
  
  # Step 3: Perform standard dimensionality reduction and remove doublets
  seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 1e4) 
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
  seu <- ScaleData(seu)
  seu <- RunPCA(seu, features = VariableFeatures(object = seu))
  print(ElbowPlot(seu))
  seu <- RunUMAP(seu, dims = 1:20)
  
  sweep.res.list <- paramSweep(seu, PCs = 1:20, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  pK_bcmvn <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
  
  homotypic.prop <- modelHomotypic(seu@meta.data$seurat_clusters)
  nExp_poi <- round(0.05 * nrow(seu@meta.data))
  nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
  
  seu <- doubletFinder(seu, PCs = 1:20, pN = 0.25, pK = pK_bcmvn, nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
  colnames(seu@meta.data)[ncol(seu@meta.data)-1] <- 'PANN'
  colnames(seu@meta.data)[ncol(seu@meta.data)] <- 'DoubletFinder'
  
  seu_singlet <- seu[, seu@meta.data$DoubletFinder %in% c('Singlet')]
  seu_clean <- CreateSeuratObject(counts = seu_singlet@assays$RNA@counts, meta.data = seu_singlet@meta.data)
  
  return(seu_clean)
})
names(seu_list) <- samples

# Step 4: Merge all processed single-sample objects into one comprehensive dataset
sce.all <- merge(seu_list[[1]], y = seu_list[-1])
sce.all <- CreateSeuratObject(counts = sce.all@assays$RNA@counts, meta.data = sce.all@meta.data)

# Step 5: Perform CCA integration using SCTransform
sce.all <- CreateSeuratObject(counts = sce.all@assays$RNA@counts, meta.data = sce.all@meta.data)
sce.all <- NormalizeData(sce.all, normalization.method = "LogNormalize", scale.factor = 10000)
sce.all <- FindVariableFeatures(sce.all, selection.method = "vst", nfeatures = 2000)
sce.all <- ScaleData(sce.all, features = VariableFeatures(sce.all))
sce.all <- RunPCA(sce.all, features = VariableFeatures(object = sce.all))

sample_list <- SplitObject(sce.all, split.by = 'orig.ident')
sample_list <- lapply(sample_list, function(x) SCTransform(x, verbose = FALSE))

integration_features <- SelectIntegrationFeatures(object.list = sample_list, nfeatures = 2000)
sample_list <- PrepSCTIntegration(object.list = sample_list, anchor.features = integration_features)

anchors <- FindIntegrationAnchors(object.list = sample_list, 
                                  normalization.method = "SCT", 
                                  anchor.features = integration_features, 
                                  reduction = 'cca')
integrated_data <- IntegrateData(anchorset = anchors, normalization.method = "SCT")

DefaultAssay(integrated_data) <- "integrated"
integrated_data <- RunPCA(integrated_data, verbose = FALSE)
integrated_data <- RunUMAP(integrated_data, dims = 1:15, verbose = FALSE, seed.use = 666)
integrated_data <- RunTSNE(integrated_data, dims = 1:15, verbose = FALSE, seed.use = 666) # Added to prevent error in Step 6

DimPlot(integrated_data, reduction = "umap", pt.size = 0.01, label = FALSE, cols = mycol, group.by = "orig.ident", raster = FALSE)
sce.all <- integrated_data


# Step 6: Identify marker genes and annotate cell types
library(dplyr)
DefaultAssay(sce.all) <- 'SCT'
sce.all <- PrepSCTFindMarkers(sce.all)
Idents(sce.all) <- sce.all$seurat_clusters
markers <- FindAllMarkers(object = sce.all, only.pos = TRUE, min.pct = 0.25, min.diff.pct = 0.25)
top_20_markers <- markers %>% group_by(cluster) %>% top_n(20, wt = avg_log2FC)
write.csv(top_20_markers, 'top_20_markers.csv')

# Efficient cell type annotation using a named vector
cluster2celltype <- c(
  "0" = "T_Cells",           #  (IL7R, CD3D, CD3E, CD2, TRBC2)
  "1" = "NK_Cells",          #  (NKG7, GZMK, GZMA, GZMB, GZMH)
  "2" = "Fibroblasts",       #  (COL1A1, COL1A2, COL3A1, DCN, LUM)
  "3" = "Ductal_Cells",      #  (KRT19, KRT8, OLFM4, FXYD2, FXYD3)
  "4" = "Macrophage",        #  (APOE, APOC1, HLA-DRA, C1QB, C1QA)
  "5" = "B_Cells",           #  (CD79A, MS4A1, IGHM, CD74)
  "6" = "Endothelial_Cells", #  (PECAM1, VWF, FLT1, PLVAP, EPAS1)
  "7" = "Acinar_Cells",      #  (PRSS1, PNLIP, CLPS, CELA3A, AMY2A)
  "8" = "Pericytes",         #  (TAGLN, ACTA2, RGS5, MYH11, MYL9)
  "9" = "T_Cells",           #  (IL32, BATF, TNFRSF4, TIGIT, IL2RA)
  "10" = "Neutrophils",      #  (S100A8, S100A9, CXCL8, IL1B, IFITM2)
  "11" = "Mast_Cells"        #  (TPSB2, TPSAB1, CPA3, MS4A2, KIT)
)

sce.all$celltype <- unname(cluster2celltype[as.character(sce.all$seurat_clusters)])
print(table(sce.all$celltype))

print(DimPlot(sce.all, reduction = "umap", pt.size = 0.01, label = TRUE, cols = mycol, group.by = "celltype", raster = FALSE))
print(DimPlot(sce.all, reduction = "tsne", pt.size = 0.01, label = TRUE, cols = mycol, group.by = "celltype", raster = FALSE))

genes_to_check <- c(
  "FKBP11", "MZB1", "SSR4", "IGHA1", "BANK1", "LY9", "TNFRSF13C", "MS4A1", "CD79A", 
  "CD69", "MS4A2", "TPSB2", "CLU", "S100A8", "S100A9", "CCL2", "CXCL1", "AIF1", 
  "CD74", "HLA-DRA", "CXCL3", "C1QA", "CXCL2", "APOE", "CD68", "FCER1G", "PLVAP", 
  "PECAM1", "COL3A1", "ACTA2", "LUM", "COL1A1", "DCN", "COL1A2", "PRSS1", "INS", 
  "SST", "CELA2A", "LYZ", "CPA1", "CELA3B", "CELA3A", "ELF3", "FXYD2", "LCN2", 
  "CEACAM6", "FXYD3", "EPCAM", "MUC1", "CEACAM5", "KRT19", "AGR2", "TFF2", 
  "TSPAN8", "MMP7", "TOP2A", "ASPM", "MKI67", "CENPF", "FOS", "JUN", "IL7R", 
  "IL2RA", "TRAC", "GZMA", "GZMB", "CD3D", "CD3E", "CCL5", "SLC30A1", "GZMH", 
  "NKG7", "KLRD1"
)
print(
  DotPlot(sce.all, features = genes_to_check) +
    scale_colour_gradient(low = "#f3c300", high = "#ce0000") +
    theme(
      panel.border = element_rect(fill = NA, color = "black", size = 2, linetype = "solid"),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1)
    )
)
Dimplot.color(sce.all, 
              group.by = "celltype",
              cols = mycol, 
              reduction = "umap",
              sort.by = "count",
              decreasing = TRUE,
              pt.size = 0.05,
              label = TRUE,
              raster = FALSE)
ggsave('celltype.pdf',width = 5.7,height = 4)

# Step 7: Analysis of UTP25 and PDK4 correlation in malignant cells
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(qs)

# Extract Ductal cells and re-integrate across samples
Ductal_Cells <- subset(sce.all, subset = celltype %in% c("Ductal_Cells"))
Ductal_Cells <- SplitObject(Ductal_Cells, split.by = 'orig.ident')

# Normalize and scale each sample independently for integration
Ductal_Cells <- lapply(Ductal_Cells, function(x) {
  x <- SCTransform(x, verbose = FALSE)
  return(x)
})

# Integrate using CCA to remove batch effects
tumor_features <- SelectIntegrationFeatures(object.list = Ductal_Cells, nfeatures = 2000)
Ductal_Cells <- PrepSCTIntegration(object.list = Ductal_Cells, anchor.features = tumor_features)
anchors <- FindIntegrationAnchors(object.list = Ductal_Cells, normalization.method = "SCT", 
                                  anchor.features = tumor_features, reduction = 'cca')
Ductal_Cells <- IntegrateData(anchorset = anchors, normalization.method = "SCT")

# 7.1 Perform dimensionality reduction and clustering on integrated data
DefaultAssay(Ductal_Cells) <- 'integrated'
Ductal_Cells <- RunPCA(Ductal_Cells, verbose = FALSE)
Ductal_Cells <- RunUMAP(Ductal_Cells, dims = 1:15, reduction = "pca", seed.use = 666, min.dist = 0.8, n.neighbors = 50)
Ductal_Cells <- FindNeighbors(Ductal_Cells, dims = 1:15, reduction = "pca")
Ductal_Cells <- FindClusters(Ductal_Cells, resolution = 0.2)

# Visualization of clustering and malignant status
DimPlot(Ductal_Cells, reduction = "umap", pt.size = 0.01, label = TRUE, group.by = "seurat_clusters", raster = FALSE)
Ductal_Cells$celltype <- ifelse(Ductal_Cells$seurat_clusters %in% c(1, 3), "Malignant", "Ductal Cells")

Dimplot.color(Ductal_Cells, group.by = "celltype", cols = c('#4177ab','#e89049'), reduction = "umap", 
              sort.by = "count", decreasing = TRUE, pt.size = 0.3, label = TRUE, raster = FALSE)
ggsave('GSE212966-Ductal_Cells-Integrated.pdf', width = 5.2, height = 4)

# 7.2 Subset malignant cells for gene correlation analysis
tumor_cell <- subset(Ductal_Cells, subset = celltype == 'Malignant')
DefaultAssay(tumor_cell) <- 'SCT'

# 7.3 Differential expression analysis between UTP25 high/low groups
data_mat <- GetAssayData(tumor_cell, assay = "SCT", slot = "data")[c("PDK4", "UTP25"), ]
exp_data <- as.data.frame(t(as.matrix(data_mat[, colSums(data_mat > 0) == 2])))
utp25_median <- median(exp_data$UTP25)
exp_data$UTP25_Group <- factor(ifelse(exp_data$UTP25 >= utp25_median, "UTP25_High", "UTP25_Low"), levels = c("UTP25_Low", "UTP25_High"))

ggplot(exp_data, aes(x = UTP25_Group, y = PDK4, fill = UTP25_Group)) +
  geom_boxplot(width = 0.65, alpha = 0.8, outlier.shape = NA, linewidth = 0.8) +
  geom_jitter(aes(color = UTP25_Group), width = 0.15, size = 1.5, alpha = 0.6) +
  scale_fill_manual(values = c("UTP25_Low" = "#6eb5e4", "UTP25_High" = "#e75242")) +
  stat_compare_means(method = "wilcox.test", comparisons = list(c("UTP25_Low", "UTP25_High"))) +
  labs(x = "", y = "PDK4 Expression") +
  theme_classic()
ggsave('UTP25_PDK4_Group_Comparison.pdf', width = 2.3, height = 3)

# 7.4 Magic 
library(reticulate)
library(Rmagic)
library(Seurat)
library(ggplot2)
library(dplyr)
use_python("/home/data/t190626/anaconda3/envs/mmpbsa/bin/python", required = TRUE)
py_config()
tumor_cell <- magic(tumor_cell, t = 3, knn = 2, n_pca = 8)
plot_gene_correlation <- function(obj, gene1, gene2, file_name) {
  exp_mat <- GetAssayData(obj, assay = "MAGIC_SCT", slot = "data")[c(gene1, gene2), ]
  df <- as.data.frame(t(as.matrix(exp_mat)))
  colnames(df) <- c("G1", "G2")
  
  cor_res <- cor.test(df$G1, df$G2, method = "spearman")
  stat_txt <- sprintf("Spearman ρ = %.3f\np %s", 
                      cor_res$estimate, 
                      ifelse(cor_res$p.value < 0.001, "< 0.001", paste("=", round(cor_res$p.value, 3))))
  
  p <- ggplot(df, aes(x = G1, y = G2)) +
    geom_point(color = "#a19ca2", alpha = 0.4, size = 0.6) +
    geom_smooth(method = "lm", color = "#F18F01", fill = "#f7cb80", alpha = 0.4, linewidth = 0.8) +
    annotate("text", x = min(df$G1), y = max(df$G2) * 0.98, label = stat_txt, 
             hjust = 0, vjust = 1, size = 5, fontface = "bold") +
    labs(x = paste(gene1, "Expression"), y = paste(gene2, "Expression")) +
    theme_classic() +
    theme(axis.title = element_text(face = "bold"))
  
  ggsave(file_name, plot = p, width = 2.5, height = 3)
}
plot_gene_correlation(tumor_cell, "UTP25", "UTP3", 'UTP25_UTP3_in_GSE212966_tumor_cell.pdf')
plot_gene_correlation(tumor_cell, "UTP25", "PDK4", 'UTP25_PDK4_in_GSE212966_tumor_cell.pdf')

