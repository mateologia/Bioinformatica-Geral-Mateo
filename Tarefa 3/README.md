# Projeto de Análise de scRNA-Seq: COVID-19 vs. Pseudomonas aeruginosa (BALF)

Repositório destinado ao pipeline completo de transcriptômica de célula única (Tarefa 3 da disciplina de Bioinformática). O objetivo é caracterizar a heterogeneidade celular e avaliar a resposta imunitária no microambiente alveolar humano perante infeção viral severa (SARS-CoV-2) e pneumonia bacteriana (*Pseudomonas aeruginosa*).

## 1. Metadados do Projeto
- **Base de Dados:** NCBI GEO - GSE155249
- **Tipo de Dados:** Single-Cell RNA-Seq (Expression profiling by high throughput sequencing - 10x Genomics).
- **Organismo:** *Homo sapiens* (humano / genoma de referência híbrido GRCh38 + SARS-CoV-2).
- **Desenho Experimental:** 3 condições clínicas analisadas a partir de amostras de fluido de lavagem broncoalveolar (BALF), totalizando 7 matrizes de expressão pré-processadas (`.h5`): Controle Saudável (`PacA_Controle`), Pneumonia por *Pseudomonas aeruginosa* (`PacB_Pseudomonas`) e COVID-19 (`Pac1_COVID`, `Pac3A_COVID`, `Pac3B_COVID`, `Pac4_COVID`, `Pac5_COVID`).
- **Amostras:** Matrizes de contagem brutas no formato HDF5 (`.h5`) descarregadas via NCBI GEO e processadas localmente em ambiente R/RStudio.

## 2. Preparação do Ambiente e Aquisição de Dados
Instalação dos pacotes necessários no RStudio e leitura automatizada das matrizes `.h5` na diretoria `dados/`:

```r
install.packages(c("Seurat", "tidyverse", "ggplot2", "dplyr", "patchwork", "hdf5r", "writexl"))

library(Seurat)
library(tidyverse)
library(dplyr)
library(ggplot2)
library(writexl)

# Listar e importar os ficheiros .h5 da pasta 'dados'
arquivos <- list.files(path = "dados/", pattern = "\\.h5$", full.names = FALSE)
lista_inicial <- list()
nomes_amostras <- c()

for(arq in arquivos){
  nome <- gsub("\\.h5$", "", arq)
  nomes_amostras <- c(nomes_amostras, nome)
  
  cts <- Read10X_h5(filename = paste0("dados/", arq), use.names = TRUE, unique.features = TRUE)
  if(is.list(cts)){ cts <- cts$`Gene Expression` }
  
  lista_inicial[[nome]] <- CreateSeuratObject(counts = cts, project = nome, min.cells = 3, min.features = 200)
}
```

## 3. Unificação de Matrizes (Merge) e Metadados
Fusão dos objetos individuais num objeto Seurat único (`merged_seurat`) e extração dos metadados clínicos a partir dos identificadores celulares:

```r
merged_seurat <- merge(x = lista_inicial[[1]], 
                       y = lista_inicial[2:length(lista_inicial)], 
                       add.cell.ids = nomes_amostras, 
                       project = "BALF_Pneumonia")

merged_seurat$sample <- rownames(merged_seurat@meta.data)
merged_seurat@meta.data <- separate(merged_seurat@meta.data, 
                                    col = "sample", 
                                    into = c("Patient", "Type", "Barcode"), 
                                    sep = "_")
```

## 4. Controlo de Qualidade (QC) e Filtragem
Cálculo da percentagem de transcritos mitocondriais (`^MT-`) e remoção de gotículas vazias, células apoptóticas e *doublets* (retendo 35.729 células de alta qualidade e 20.002 genes):

```r
merged_seurat$mitoPercent <- PercentageFeatureSet(merged_seurat, pattern = "^MT-")

merged_seurat_filtered <- subset(merged_seurat, 
                                 subset = nCount_RNA > 800 & 
                                          nFeature_RNA > 500 & 
                                          nFeature_RNA < 5000 & 
                                          mitoPercent < 10)
```

## 5. Normalização e Escalonamento
Normalização logarítmica das contagens, identificação das 2.000 variáveis altamente expressas (`vst`) e escalonamento linear dos dados:

```r
merged_seurat_filtered <- NormalizeData(merged_seurat_filtered)
merged_seurat_filtered <- FindVariableFeatures(merged_seurat_filtered, selection.method = "vst", nfeatures = 2000)
merged_seurat_filtered <- ScaleData(merged_seurat_filtered)
```

## 6. Redução de Dimensionalidade e Clusterização
Execução da Análise de Componentes Principais (PCA), construção do grafo de vizinhança (KNN), agrupamento celular não supervisionado (22 clusters: `0` a `21`) e projeção não linear UMAP:

```r
merged_seurat_filtered <- RunPCA(merged_seurat_filtered)
merged_seurat_filtered <- FindNeighbors(merged_seurat_filtered, dims = 1:20)
merged_seurat_filtered <- FindClusters(merged_seurat_filtered, resolution = 0.5)
merged_seurat_filtered <- RunUMAP(merged_seurat_filtered, dims = 1:20)
```

## 7. Quantificação de Marcadores por Cluster e Exportação
Unificação das camadas de expressão do Seurat v5 (`JoinLayers`), deteção global de biomarcadores positivos para cada população celular (`FindAllMarkers`) e exportação da tabela formatada com o Top 2 marcadores por cluster (`top_markers_clusters_formatado.xlsx`):

```r
DefaultAssay(merged_seurat_filtered) <- "RNA"
merged_seurat_filtered <- JoinLayers(merged_seurat_filtered)

marcadores_clusters <- FindAllMarkers(merged_seurat_filtered, 
                                      only.pos = TRUE, 
                                      min.pct = 0.25, 
                                      logfc.threshold = 0.25)

# Exportar tabela completa em CSV
write.csv(marcadores_clusters, file = "top_markers_clusters.csv", row.names = FALSE)

# Filtrar os 2 principais marcadores por cluster (44 genes no total, clusters 0 a 21) e exportar para Excel
top2_markers_excel <- marcadores_clusters %>% 
  group_by(cluster) %>% 
  slice_max(n = 2, order_by = avg_log2FC)

write_xlsx(top2_markers_excel, path = "top_markers_clusters_formatado.xlsx")
```

## 8. Análise de Expressão Diferencial e Visualização de Subpopulações
A modelação estatística de marcadores, o mapeamento topológico e a geração de gráficos finais foram realizados no R utilizando os pacotes `Seurat`, `ggplot2` e `dplyr`.

**Visualizações Geradas:**
- **Violin Plots (Bruto vs. Pós-QC):** Avaliação da distribuição de genes (`nFeature_RNA`) e contagens (`nCount_RNA`), confirmando a remoção de *doublets* (>6.000 genes na COVID-19) e ruído basal.
- **PCA Plot:** Verificação da variância linear entre Controle, COVID-19 e *Pseudomonas*, evidenciando um eixo inflamatório exclusivo nas infeções agudas.
- **UMAP & FeaturePlot (*CD68*):** Projeção topológica dos 22 clusters celulares e sobreposição da expressão de *CD68*, delimitando o compartimento maioritário de macrófagos alveolares face aos linfócitos infiltrantes.
- **Dot Plot por Condição:** Comparação quantitativa de marcadores-chave (*CD68*, *KLRD1*, *CD8A*, *CCL19*), demonstrando a hegemonia mieloide no Controle (~80%) e o pico citotóxico antiviral (T CD8+ e NK) na COVID-19.
- **Heatmaps Divididos (Clusters 0–10 e 11–21):** Agrupamento do Top 2 marcadores por cluster. Como a plotagem única dos 22 clusters gerava forte compressão horizontal das colunas menores e sobreposição ilegível de textos e números, o heatmap foi dividido em dois painéis sequenciais alinhados na mesma ordem gênica (`0 a 10` e `11 a 21`), destacando desde subpopulações de macrófagos (*PLTP*, *SPP1*, *FABP4*) até ao cluster `11` enriquecido em transcritos virais (*SARS-CoV-2i-S*, *SARS-CoV-2i-ORF8*).

Preparação do escudo no terminal para evitar o upload de ficheiros pesados (`.h5` e `.rds`):
```bash
# Criação do escudo para evitar upload de ficheiros pesados
cat << 'EOF' > .gitignore
dados/
*.h5
*.rds
*.RData
*.Rhistory
.Rproj.user/
EOF
```

A geração dos gráficos finais (Violin Plots, PCA, UMAP, FeaturePlot, DotPlot e Heatmaps divididos) foi realizada utilizando os seguintes blocos no script principal em R:

### 1. Gráficos de Violino: Controlo de Qualidade (Bruto vs. Filtrado)
```r
p_vln_bruto <- VlnPlot(merged_seurat, features = c("nFeature_RNA", "nCount_RNA"), group.by = "Type", ncol = 2)
ggsave("Grafico de Violino BRUTO sem QC.png", plot = p_vln_bruto, width = 10, height = 6, dpi = 300)

p_vln_qc <- VlnPlot(merged_seurat_filtered, features = c("nFeature_RNA", "nCount_RNA"), group.by = "Type", ncol = 2)
ggsave("Grafico de Violono de Controle de qualidade.png", plot = p_vln_qc, width = 10, height = 6, dpi = 300)
```

### 2. Gráficos Base: PCA e UMAP por Condição e Cluster
```r
p_pca <- DimPlot(merged_seurat_filtered, reduction = "pca", group.by = "Type") + 
  ggtitle("PCA - Análise de Componentes Principais")
ggsave("PCA.png", plot = p_pca, width = 8, height = 5, dpi = 300)

p_umap_clusters <- DimPlot(merged_seurat_filtered, reduction = "umap", label = TRUE) + ggtitle("Clusters Celulares (BALF)")
p_umap_condicao <- DimPlot(merged_seurat_filtered, reduction = "umap", group.by = "Type") + ggtitle("Condição Clínica")
ggsave("UMAP_Clusters_Condicao.png", plot = p_umap_clusters + p_umap_condicao, width = 14, height = 6, dpi = 300)
```

### 3. Sobreposição de Expressão no UMAP (FeaturePlot)
```r
p_feat_cd68 <- FeaturePlot(merged_seurat_filtered, features = "GRCh38------CD68", reduction = "umap")
ggsave("featureplot sobrepondo clusters com a expressão de genes.png", plot = p_feat_cd68, width = 8, height = 5, dpi = 300)
```

### 4. Perfil de Marcadores Imunitários por Condição (DotPlot)
```r
marcadores_chave <- c("GRCh38------CD68", "GRCh38------KLRD1", "GRCh38------CD8A", "GRCh38------CCL19")
p_dot <- DotPlot(merged_seurat_filtered, features = marcadores_chave, group.by = "Type") +
  RotatedAxis() +
  ggtitle("Expressão de Marcadores por Condição (Dot Plot)")
ggsave("DOTPLOT.png", plot = p_dot, width = 8, height = 5, dpi = 300)
```

### 5. Limpeza da Nomenclatura e Ordenação Sequencial dos Top Marcadores (0 a 21)
```r
# Remoção do prefixo "GRCh38------" dos nomes dos genes para limpar a visualização dos Heatmaps
rownames(merged_seurat_filtered) <- gsub("GRCh38------", "", rownames(merged_seurat_filtered))
marcadores_clusters$gene <- gsub("GRCh38------", "", marcadores_clusters$gene)

top2_markers <- marcadores_clusters %>% 
  group_by(cluster) %>% 
  top_n(n = 2, wt = avg_log2FC)

top2_markers$cluster <- factor(top2_markers$cluster, levels = 0:21)
top2_markers <- top2_markers %>% arrange(cluster)
features_top2 <- unique(top2_markers$gene)

merged_seurat_filtered <- ScaleData(merged_seurat_filtered, features = features_top2)
```

### 6. Top Marcadores por Cluster: Heatmaps Alinhados (0 a 10 e 11 a 21)
```r
# Subdivisão limpa removendo níveis vazios para evitar sobreposição de rótulos nas bordas
sub_0_10 <- subset(merged_seurat_filtered, idents = 0:10)
Idents(sub_0_10) <- droplevels(Idents(sub_0_10))

sub_11_21 <- subset(merged_seurat_filtered, idents = 11:21)
Idents(sub_11_21) <- droplevels(Idents(sub_11_21))

# Parte 1: Clusters 0 a 10
png("Heatmap_Clusters_0_a_10_Final.png", width = 1400, height = 800, res = 120)
print(
  DoHeatmap(sub_0_10, features = features_top2, angle = 0, hjust = 0.5) + 
    NoLegend() +
    ggtitle("Top Marcadores - Clusters 0 a 10") +
    theme(text = element_text(size = 10), axis.text.y = element_text(size = 8, face = "italic"))
)
dev.off()

# Parte 2: Clusters 11 a 21 (Continuação exata na mesma sequência de genes)
png("Heatmap_Clusters_11_a_21_Final.png", width = 1400, height = 800, res = 120)
print(
  DoHeatmap(sub_11_21, features = features_top2, angle = 0, hjust = 0.5) + 
    NoLegend() +
    ggtitle("Top Marcadores - Clusters 11 a 21") +
    theme(text = element_text(size = 10), axis.text.y = element_text(size = 8, face = "italic"))
)
dev.off()
```
