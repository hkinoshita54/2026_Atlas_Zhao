# all cells
# 2026-12-23

# Settings ----
## Make directories 
analysis_step <- "020_all_cells_pre"
wd <- getwd()
plot_path <- file.path(wd, "plot", analysis_step)
fp_path <- file.path(plot_path, "feature_plot")
res_path <- file.path(wd, "result", analysis_step)
fs::dir_create(c(plot_path, res_path, fp_path))

## load packages
library(tidyverse)
library(Seurat)
source("scripts/Rscripts/helpers/theme_panel.R")

# load data ----
seu <- readRDS("out_data/RDSfiles/seu_001.RDS")

## subset to pre-tx samples
seu <- subset(seu, subset = time %in% c("Pre"))

# Clustering ----
## Clustering w/ harmony per patient
seu[["RNA"]] <- split(seu[["RNA"]], f = seu$patient)
seu <- NormalizeData(seu) %>% FindVariableFeatures(nfeatures = 2000)
hvg <- VariableFeatures(seu)

cc.genes <- Seurat::cc.genes
seu <- CellCycleScoring(seu, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes, set.ident = FALSE)
seu <- ScaleData(seu, features = hvg, vars.to.regress = c("S.Score", "G2M.Score"))

npcs <- 50
seu <- RunPCA(seu, npcs = npcs)
set.seed(123)
seu <- IntegrateLayers(
  object = seu, method = HarmonyIntegration,
  orig.reduction = "pca", 
  new.reduction = "harmony")
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:npcs, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.2, verbose = FALSE)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:npcs, verbose = FALSE)

DimPlot(seu, cols = "polychrome", raster = TRUE, raster.dpi = c(600, 600), pt.size = 2) &
  theme_panel() & NoAxes() & labs(title = "seurat_clusters") &
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 3))
ggsave("cluster.pdf", path = plot_path, width = 45, height = 30, units = "mm")

DimPlot(seu, group.by = "patient", raster = TRUE, raster.dpi = c(600, 600), pt.size = 2) &
  theme_panel() & NoAxes() & NoLegend() & labs(title = "Patient") 
ggsave("pt.pdf", path = plot_path, width = 25, height = 30, units = "mm")

# check markers ----
seu <- JoinLayers(seu)
markers <- FindAllMarkers(seu, only.pos = TRUE)
markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 20) %>%
  ungroup() -> top20
write_csv(top20, file = file.path(res_path, "top20_markers.csv"))

features <- c(
  "MKI67", "TOP2A", "MUC5AC", "TFF1", "MUC6", "PGA4", "ATP4B", "CHGA", "TRPM5", "TFF3", "CEACAM5","CEACAM6", "MSLN",
  "JCHAIN", "CD79A", "CD3D", "CD3E", "DCN", "PDGFRA", "COL1A1", "TYROBP","S100A9", "C1QC", "PECAM1", "VWF", "PLVAP", "SOX10", "S100B"
)
purrr::walk(features, \(x) {
  save_fp(x, seu = seu, path = fp_path, pt.size = 2)
})

# Add celltype1 annotation ----
seu$celltype1 <- NA_character_
seu$celltype1[seu$seurat_clusters %in% c(2,14,15,16)] <- "Epi"
seu$celltype1[seu$seurat_clusters %in% c(0,4,7,13)] <- "T_NK"
seu$celltype1[seu$seurat_clusters %in% c(8)] <- "Bcell"
seu$celltype1[seu$seurat_clusters %in% c(5,6)] <- "Plasma"
seu$celltype1[seu$seurat_clusters %in% c(1,3)] <- "Mye"
seu$celltype1[seu$seurat_clusters %in% c(11)] <- "Mast"
seu$celltype1[seu$seurat_clusters %in% c(9)] <- "Fibro"
seu$celltype1[seu$seurat_clusters %in% c(10)] <- "EC"
seu$celltype1[seu$seurat_clusters %in% c(12)] <- "Myo"
seu$celltype1 <- factor(
  seu$celltype1,
  levels = c("Epi", "T_NK", "Bcell", "Plasma", "Mye",
             "Mast", "Fibro", "EC", "Myo", "Glia")
)

DimPlot(seu, group.by = "celltype1", cols = "polychrome", raster = TRUE, raster.dpi = c(600, 600), pt.size = 2) &
  theme_panel() & NoAxes()
ggsave("celltype1.pdf", path = plot_path, width = 35, height = 30, units = "mm")

# Dot plot ----
Idents(seu) <- "celltype1"
markers_ct1 <- FindAllMarkers(seu, only.pos = TRUE)
markers_ct1 %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 20) %>%
  ungroup() -> top20
write_csv(top20, file = file.path(res_path, "top20_markers_celltype1.csv"))

features <- c(
  "EPCAM", "KRT8",
  "CD3D", "NKG7",
  "MS4A1", "CD79A",
  "MZB1", "JCHAIN",
  "TYROBP", "FCER1G",
  "TPSB2", "TPSAB1",
  "DCN", "COL1A1",
  "PECAM1", "ENG",
  "ACTA2", "TAGLN"
)
DotPlot(seu, group.by = "celltype1", features = features, dot.scale = 2.3) + 
  theme_panel() + RotatedAxis() + labs(x = NULL, y = NULL) +
  guides(
    size = guide_legend(
      title = "% Expr",
      title.position = "top"
    ),
    colour = guide_colorbar(
      title = "Avg Expr",
      title.position = "top",
      barheight = grid::unit(10, "mm"),
      barwidth  = grid::unit(3, "mm")
    )
  )+
  theme(
    axis.text.x = element_text(margin = margin(t = 0, unit = "mm")),
    plot.margin = margin(t = 2, r = 2, b = 3.5, l = 2, unit = "mm"),
    legend.title = element_text(size = 6),
    legend.text  = element_text(size = 5.5),
    legend.key.size = grid::unit(2.5, "mm"),
    legend.spacing.y = grid::unit(0.5, "mm")
  ) 
ggsave("dotplot.pdf", path = plot_path, width = 65, height = 40, units = "mm")

# save RDS ----
str(seu[[]])
seu@meta.data <- seu@meta.data %>% select(
  orig.ident = sample,
  dataset,
  nCount_RNA,
  nFeature_RNA,
  sample,
  patient,
  tissue_type,
  ACRG,
  TCGA,
  percent.mt,
  S.Score,
  G2M.Score,
  Phase,
  celltype1,
  seurat_clusters
)
seu@meta.data <- mutate_if(seu@meta.data, is.character, as.factor)
str(seu[[]])
seu[["RNA"]]$scale.data <- NULL
seu[["RNA"]]$data <- NULL
seu$RNA_snn_res.0.2 <- NULL
saveRDS(seu, file = "out_data/RDSfiles/seu_020_all_pre.RDS")
