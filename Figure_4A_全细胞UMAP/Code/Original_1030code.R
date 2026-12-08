library(Seurat)
library(harmony)
library(SeuratObject)
library(dplyr)
library(ggplot2)
library(patchwork)
library(patchwork)
setwd("/data/public_database/Home_data/scRNAseq/1A4_anti/originaldata")
file_names <- list.files()
file_path<-paste("./",file_names,sep = "")
file_names<-gsub("_","-",file_names)
names(file_path)=file_names
file_path_name<-file_path
counts <- Read10X(data.dir = file_path_name)
scRNAsub = CreateSeuratObject(counts,
                              min.features = 200,
                              min.cells = 3)
unique(scRNAsub$orig.ident)
ncol(scRNAsub)
nrow(scRNAsub)
scRNAsub[["RNA3"]] <- as(object = scRNAsub[["RNA"]], Class = "Assay")
scRNAsub[["RNA"]]<-scRNAsub[["RNA3"]]
scRNAsub[["RNA3"]]<-NULL

s_genes_mouse <- c("Mcm5","Pcna","Tyms","Fen1","Mcm2","Mcm4","Rrm1","Ung","Gins2",
                   "Mcm6","Cdca7","Dtl","Prim1","Uhrf1","Mlf1ip","Hells","Rfc2",
                   "Rpa2","Nasps","Rad51ap1","Gmnn","Wdr76","Slbp","Ccne2","Ubr7",
                   "Pold3","Msh2","Atad2","Rad51","Rrm2","Cdc45","Cdc6","Exo1",
                   "Tipin","Dscc1","Blm","Casp8ap2","Uhrf1bp1","H2afx","Cdc7","Ddx11")

g2m_genes_mouse <- c("Hmgb2","Cdc20","Gtse1","Top2a","Nusap1","Birc5","Tpx2",
                     "Cdc25c","Kif11","Anp32e","Tubb4b","Cks2","Nuf2","Ckap2l",
                     "Ckap2","Kif20b","Hjurp","Cdca3","Kif2c","Cks1b","Cdca8",
                     "Kif23","Ttk","Bub1","Cenpe","Kif18b","Cenpf","Kif4","Smc4",
                     "Ndc80","Ckap5","Cdca2","Cenpa")
scRNAsub[["percent.mt"]] <- PercentageFeatureSet(object = scRNAsub, pattern = "^mt-")
VlnPlot(object = scRNAsub, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3,raster=FALSE)
scRNAsub<- subset(x = scRNAsub, subset = nFeature_RNA > 200 & nFeature_RNA < 8000 & percent.mt <15)
scRNAsub <- NormalizeData(scRNAsub)
scRNAsub <- CellCycleScoring(scRNAsub,
                             s.features = s_genes_mouse,
                             g2m.features = g2m_genes_mouse,
                             set.ident = TRUE)
scRNAsub <- FindVariableFeatures(scRNAsub)
scRNAsub <- ScaleData(scRNAsub)
scRNAsub <- RunPCA(scRNAsub)
scRNAsub_harmony<-RunHarmony(scRNAsub,group.by.vars = "orig.ident",lambda=2)

scRNAsub_harmony <- scRNAsub_harmony %>% 
  RunUMAP(reduction = "harmony", dims = 1:25) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:25) %>% 
  FindClusters(resolution = 1)  
gc()
markers<-c(
  "Mki67","Top2a","Birc5",#Tumor cells
  "Col1a2", "Col3a1", "Dcn",#Fibroblasts
  "Ereg", "Krt18","Btc",#Epithelial
  "Cdh5", "Pecam1", "Esm1",#Endothelial
  "Ctss", "C1qa","C1qb",#Macrophage
  "Cd68","Adgre4","Treml4",#Monocyte
  "Cd3d", "Cd3e", "Cd3g",#T
  "Nkg7", "Gzma", "Gzmb",#NK
  "Csf3r","S100a9","S100a8",#Neutrophil
  "Clec9a", "Xcr1", "Cd24a",#DC
  "Cd79a", "Cd79b", "Ms4a1",#B cell
  "Cpa3", "Mcpt4", "Tpsb2",#Mast cells
  "Dclk1","Col1a1","Col5a1"#Tuft cells
)
Idents(scRNAsub_harmony)<-scRNAsub_harmony$seurat_clusters

DimPlot(
  object = scRNAsub_harmony, 
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  label.size = 4,
  repel = TRUE
) + 
  ggtitle("未注释的细胞分簇（UMAP）") +
  theme(plot.title = element_text(hjust = 0.5))
p <- DimPlot(
  object = scRNAsub_harmony, 
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  label.size = 4,
  repel = TRUE
) + 
  ggtitle("未注释的细胞分簇（UMAP）") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(
  filename = "/data/public_database/Home_data/scRNAseq/1A4_anti/originaldata/umap_unannotated_clusters.png",
  plot = p,
  width = 10,
  height = 8,
  dpi = 300
)

p_bubble <- DotPlot(
  object = scRNAsub_harmony,
  features = markers,
  group.by = "seurat_clusters",
  cols = c("lightgrey", "red"),
  dot.scale = 8
) +
  RotatedAxis() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x = element_text(size = 6, angle = 0, hjust = 0.5),
    axis.text.y = element_text(size = 6),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  ) +
  ggtitle("marker dotplot") +
  labs(
    x = "Marker",
    y = "Seurat Clusters"
  )

ggsave(
  filename = "/data/public_database/Home_data/scRNAseq/1A4_anti/originaldata/marker_bubbleplot_all.pdf",
  plot = p_bubble,
  width = 14,
  height = 10,
  dpi = 300
)

Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(0,2,4,6,11))) <- "Tumor cell"
Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(1,7,14,8,10))) <- "Fibroblast"
Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(3,12,9))) <- "Epithelial"
Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(27))) <- "Endothelial"
Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(5,16,18,23))) <- "Macrophage"
Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(15,19,21))) <- "T cell"
Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(17))) <- "NK"
Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(20))) <- "Neutrophil"
Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(24))) <- "DC"
Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(25))) <- "B cell"
Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(26))) <- "Mast cell"
Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(22))) <- "Tuft cell"
Idents(scRNAsub_harmony, cells = WhichCells(scRNAsub_harmony, idents = c(13))) <- "Monocyte"
scRNAsub_harmony$ALLTYPE<-as.character(scRNAsub_harmony@active.ident)
scRNAsub_harmony$ALLTYPE<-factor(scRNAsub_harmony$ALLTYPE,levels = c("Tumor cell","Fibroblast","Epithelial","Endothelial",
                                                                     "Macrophage","T cell","NK", "Neutrophil",
                                                                     "DC","B cell","Mast cell","Tuft cell","Monocyte"))

p_annotated_umap <- DimPlot(
  object = scRNAsub_harmony,
  reduction = "umap",
  group.by = "ALLTYPE",
  label = TRUE,
  label.size = 3.5,
  repel = TRUE,
  cols = NULL
) +
  ggtitle("注释后的细胞分簇UMAP图") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10)
  )

ggsave(
  filename = "/data/public_database/Home_data/scRNAseq/1A4_anti/annotated_umap.png",
  plot = p_annotated_umap,
  width = 12,
  height = 10,
  dpi = 300
)

ggsave(
  filename = "/data/public_database/Home_data/scRNAseq/1A4_anti/originaldata/annotated_umap.pdf",
  plot = p_annotated_umap,
  width = 12,
  height = 10
)

print(p_annotated_umap)

saveRDS(
  object = scRNAsub_harmony,
  file = "/data/public_database/Home_data/scRNAseq/1A4_anti/originaldata/annotated_scRNAsub_harmony.rds"
)

