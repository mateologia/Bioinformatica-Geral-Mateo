# ==============================================================================
# Pipeline de Análise de scRNA-Seq: COVID-19 vs. Pseudomonas aeruginosa (BALF)
# Base de Dados: NCBI GEO - GSE155249
# ==============================================================================

# 1. Instalação e Carregamento de Pacotes
# install.packages(c("Seurat", "tidyverse", "ggplot2", "dplyr", "patchwork", "hdf5r", "writexl"))

library(Seurat)
library(tidyverse)
library(dplyr)
library(ggplot2)
library(patchwork)
library(writexl)

# 2. Aquisição e Leitura Automatizada das Matrizes (.h5)
arquivos <- list.files(path = "dados/", pattern = "\\.h5$", full.names = FALSE)
lista_inicial <- list()
nomes_amostras <- c()

for (arq in arquivos) {
  nome <- gsub("\\.h5$", "", arq)
  nomes_amostras <- c(nomes_amostras, nome)
  
  cts <- Read10X_h5(filename = paste0("dados/", arq), use.names = TRUE, unique.features = TRUE)
  if (is.list(cts)) { cts <- cts$`Gene Expression` }
  
  lista_inicial[[nome]] <- CreateSeuratObject(counts = cts, project = nome, min.cells = 3, min.features = 200)
}

# 3. Unificação de Matrizes (Merge) e Extração de Metadados
merged_seurat <- merge(x = lista_inicial[[1]], 
                       y = lista_inicial[2:length(lista_inicial)], 
                       add.cell.ids = nomes_amostras, 
                       project = "BALF_Pneumonia")

merged_seurat$sample <- rownames(merged_seurat@meta.data)
merged_seurat@meta.data <- separate(merged_seurat@meta.data, 
                                    col = "sample", 
                                    into = c("Patient", "Type", "Barcode"), 
                                    sep = "_")

# 4. Controlo de Qualidade (QC) e Filtragem
merged_seurat$mitoPercent <- PercentageFeatureSet(merged_seurat, pattern = "^MT-")

p_vln_bruto <- VlnPlot(merged_seurat, features = c("nFeature_RNA", "nCount_RNA"), group.by = "Type", ncol = 2)
ggsave("Grafico de Violino BRUTO sem QC.png", plot = p_vln_bruto, width = 10, height = 6, dpi = 300)

merged_seurat_filtered <- subset(merged_seurat, 
                                 subset = nCount_RNA > 800 & 
                                          nFeature_RNA > 500 & 
                                          nFeature_RNA < 5000 & 
                                          mitoPercent < 10)

p_vln_qc <- VlnPlot(merged_seurat_filtered, features = c("nFeature_RNA", "nCount_RNA"), group.by = "Type", ncol = 2)
ggsave("Grafico de Violono de Controle de qualidade.png", plot = p_vln_qc, width = 10, height = 6, dpi = 300)

# 5. Normalização e Escalonamento
merged_seurat_filtered <- NormalizeData(merged_seurat_filtered)
merged_seurat_filtered <- FindVariableFeatures(merged_seurat_filtered, selection.method = "vst", nfeatures = 2000)
merged_seurat_filtered <- ScaleData(merged_seurat_filtered)

# 6. Redução de Dimensionalidade e Clusterização
merged_seurat_filtered <- RunPCA(merged_seurat_filtered)
merged_seurat_filtered <- FindNeighbors(merged_seurat_filtered, dims = 1:20)
merged_seurat_filtered <- FindClusters(merged_seurat_filtered, resolution = 0.5)
merged_seurat_filtered <- RunUMAP(merged_seurat_filtered, dims = 1:20)

# Gráficos Base (PCA e UMAP)
p_pca <- DimPlot(merged_seurat_filtered, reduction = "pca", group.by = "Type") + 
  ggtitle("PCA - Análise de Componentes Principais")
ggsave("PCA.png", plot = p_pca, width = 8, height = 5, dpi = 300)

p_umap_clusters <- DimPlot(merged_seurat_filtered, reduction = "umap", label = TRUE) + ggtitle("Clusters Celulares (BALF)")
p_umap_condicao <- DimPlot(merged_seurat_filtered, reduction = "umap", group.by = "Type") + ggtitle("Condição Clínica")
ggsave("UMAP_Clusters_Condicao.png", plot = p_umap_clusters + p_umap_condicao, width = 14, height = 6, dpi = 300)

# 7. Quantificação de Marcadores por Cluster e Exportação
DefaultAssay(merged_seurat_filtered) <- "RNA"
merged_seurat_filtered <- JoinLayers(merged_seurat_filtered)

marcadores_clusters <- FindAllMarkers(merged_seurat_filtered, 
                                      only.pos = TRUE, 
                                      min.pct = 0.25, 
                                      logfc.threshold = 0.25)

write.csv(marcadores_clusters, file = "top_markers_clusters.csv", row.names = FALSE)

top2_markers_excel <- marcadores_clusters %>% 
  group_by(cluster) %>% 
  slice_max(n = 2, order_by = avg_log2FC)

write_xlsx(top2_markers_excel, path = "top_markers_clusters_formatado.xlsx")

# 8. Visualização de Subpopulações e Marcadores-Chave
p_feat_cd68 <- FeaturePlot(merged_seurat_filtered, features = "GRCh38------CD68", reduction = "umap")
ggsave("featureplot sobrepondo clusters com a expressão de genes.png", plot = p_feat_cd68, width = 8, height = 5, dpi = 300)

marcadores_chave <- c("GRCh38------CD68", "GRCh38------KLRD1", "GRCh38------CD8A", "GRCh38------CCL19")
p_dot <- DotPlot(merged_seurat_filtered, features = marcadores_chave, group.by = "Type") +
  RotatedAxis() +
  ggtitle("Expressão de Marcadores por Condição (Dot Plot)")
ggsave("DOTPLOT.png", plot = p_dot, width = 8, height = 5, dpi = 300)

# Limpeza da nomenclatura e geração dos Heatmaps divididos
rownames(merged_seurat_filtered) <- gsub("GRCh38------", "", rownames(merged_seurat_filtered))
marcadores_clusters$gene <- gsub("GRCh38------", "", marcadores_clusters$gene)

top2_markers <- marcadores_clusters %>% 
  group_by(cluster) %>% 
  top_n(n = 2, wt = avg_log2FC)

top2_markers$cluster <- factor(top2_markers$cluster, levels = 0:21)
top2_markers <- top2_markers %>% arrange(cluster)
features_top2 <- unique(top2_markers
