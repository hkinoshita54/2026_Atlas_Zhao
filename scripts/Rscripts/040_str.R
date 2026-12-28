# stromal cells
# 2026-12-23

# Settings ----
## Make directories 
analysis_step <- "040_str"
wd <- getwd()
plot_path <- file.path(wd, "plot", analysis_step)
fp_path <- file.path(plot_path, "feature_plot")
res_path <- file.path(wd, "result", analysis_step)
fs::dir_create(c(plot_path, res_path, fp_path))

## load packages
library(tidyverse)
library(Seurat)
source("scripts/Rscripts/helpers/theme_panel.R")

# Clustering ----
seu <- readRDS("out_data/RDSfiles/seu_010_all_pre.RDS")
seu <- subset(seu, subset = celltype1 %in% c("Fibro", "EC", "Myo"))
seu
table(seu$patient)

## Clustering w/ harmony per patient
seu[["RNA"]] <- split(seu[["RNA"]], f = seu$patient)
seu <- NormalizeData(seu) %>% FindVariableFeatures(nfeatures = 2000)
hvg <- VariableFeatures(seu)

seu <- ScaleData(seu, features = hvg, vars.to.regress = c("S.Score", "G2M.Score"))

npcs <- 50
seu <- RunPCA(seu, npcs = npcs)
set.seed(123)
seu <- IntegrateLayers(
  object = seu, method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony")
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:npcs, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:npcs, verbose = FALSE)

DimPlot(seu, cols = "polychrome", raster = TRUE, raster.dpi = c(600, 600), pt.size = 4) &
  theme_panel() & NoAxes() & labs(title = "seurat_clusters") &
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 2))
ggsave("cluster.pdf", path = plot_path, width = 40, height = 30, units = "mm")

DimPlot(seu, group.by = "patient", cols = "glasbey", raster = TRUE, raster.dpi = c(600, 600), pt.size = 4) &
  theme_panel() & NoAxes() & labs(title = "Patient") &
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 3))
ggsave("pt.pdf", path = plot_path, width = 50, height = 30, units = "mm")

# Check markers ----
seu <- JoinLayers(seu)
markers <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)
markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 20) %>%
  ungroup() -> top20
write_csv(top20, file = file.path(res_path, "top20_markers.csv"))

## feature plots
features <- c(
  "MKI67", "TOP2A", "MUC5AC", "TFF1", "MUC6", "PGA4", "ATP4B", "CHGA", "TRPM5", "TFF3", "CEACAM5","CEACAM6", "MSLN",
  "JCHAIN", "CD79A", "CD3D", "CD3E", "DCN", "PDGFRA", "COL1A1", "TYROBP","S100A9", "C1QC", "PECAM1", "VWF", "PLVAP", "SOX10", "S100B"
)
purrr::walk(features, \(x) {
  save_fp(x, seu = seu, path = fp_path, pt.size = 3)
})

## violin plots
VlnPlot(seu, features = c("nFeature_RNA"), pt.size = 0) & 
  theme_classic(base_size = 6) & NoLegend() &
  labs(x = NULL, y = NULL) &
  theme(axis.title.y = element_text(angle = 90), axis.text.x = element_text(angle = 90))
ggsave("vln_nFeature.pdf", path = plot_path, width = 150, height = 35, units = "mm")

# remove contamination
seu1 <- seu
seu <- subset(seu, subset = seurat_clusters %in% c(4,12), invert = TRUE) # remove obvious contamination

# save RDS ----
str(seu[[]])
seu[["RNA"]]$scale.data <- NULL
seu[["RNA"]]$data <- NULL
seu$RNA_snn_res.0.5 <- NULL
saveRDS(seu, file = "out_data/RDSfiles/seu_040_str.RDS")
