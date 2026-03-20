library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(SingleR)
library(celldex)
library(RColorBrewer)

raw_data <- Read10X(data.dir = "raw_data")
dim(raw_data)

#Creating seurat object
seurat_obj <- CreateSeuratObject(counts = raw_data,
                                  project = "Arabidopsis",
                                  min.cells = 3,
                                  min.features = 200)

#Add meta data
seurat_obj$genotype <- "WT"
seurat_obj$sample <- "root_rep1"
seurat_obj

#Quality control
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^ATMG")
seurat_obj[["percent.mt"]] <- 0

#filter based on quality control metrics
seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > 100 & 
                       nFeature_RNA < 10700 & 
                       percent.mt < 5)

#QC Violin plot
VlnPlot(seurat_obj,
        features = c("nFeature_RNA", "nCount_RNA"),
                     pt.size = 0.1,
                     ncol = 3)
                    
#Normalize data 
seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize",
                            scale.factor = 10000)

#Identify variable features
seurat_obj <- FindVariableFeatures(seurat_obj,
                                   selection.method = "vst", nfeatures = 2000)
#visualize the variable features
var_plot <- VariableFeaturePlot(seurat_obj)
LabelPoints(plot = var_plot, points = head(VariableFeatures(seurat_obj), 20),
            repel = TRUE)
            
#Scale and run PCA
seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- RunPCA(seurat_obj, npcs = 50)
ElbowPlot(seurat_obj, ndims = 50)
pcs <- 15

#Cluster and visualize
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:pcs)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
seurat_obj <- RunUMAP(seurat_obj, dims = 1:pcs)

DimPlot(seurat_obj, reduction = "umap", label = TRUE, 
        repel = TRUE) + ggtitle("UMAP: clustered cells")

#save object
saveRDS(seurat_obj, "output/seurat_obj_Ara1.rds")

##Cell type annotation
BiocManager::install("SingleR")
library(SingleR)

annotations <- SingleR(test = GetAssayData(seurat_obj, layer = "data"),
                        ref = ref,
                        labels = ref$label.main)

seurat_obj$celltype <- annotations$labels

DimPlot(seurat_obj, group.by = "celltype", label = TRUE, repel = TRUE) + 
  ggtitle("UMAP:Annotated Cell Types")

##
head(rownames(seurat_obj))
marker_genes <- c("RHD6","RSL4","GL2","SCR","APL")
marker_genes[marker_genes %in% rownames(seurat_obj)]
FeaturePlot(seurat_obj, features = c("GL2","SCR","APL"))
DotPlot(seurat_obj, features = c("GL2","SCR","APL")) + RotatedAxis()

FeaturePlot(seurat_obj, features = c("GL2","SCR","APL"), label = TRUE)
DotPlot(seurat_obj, features = c("GL2","SCR","APL")) + RotatedAxis()

seurat_obj$cell_type <- "unknown"
seurat_obj$cell_type[Idents(seurat_obj) == 0] <- "Endodermis"
seurat_obj$cell_type[Idents(seurat_obj) == 1] <- "Epidermis"  
seurat_obj$cell_type[Idents(seurat_obj) == 2] <- "Phloem"



table(seurat_obj$cell_type)
FeaturePlot(seurat_obj, features = c("GL2","SCR","APL"), label = TRUE, split.by = "cell_type")

table(Idents(seurat_obj), seurat_obj$cell_type)

FetchData(seurat_obj, vars = c("GL2","SCR","APL")) |> head()
"GL2" %in% rownames(seurat_obj)
"SCR" %in% rownames(seurat_obj)
"APL" %in% rownames(seurat_obj)
FetchData(seurat_obj, vars = c("GL2","SCR","APL"), layer = "counts") |> head()
markers <- FindAllMarkers(seurat_obj,
                          only.pos = TRUE,
                          min.pct = 0.25,
                          logfc.threshold = 0.25)

markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 5)
