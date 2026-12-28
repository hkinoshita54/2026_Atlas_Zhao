# inspect data downloaded from OMIX, HRA (NGDC, gsa-human), and suppl. table of the paper
# 2026-12-22

# Settings ----
## Make directories
analysis_step <- "010_inspect_sc_data"
wd <- getwd()
plot_path <- file.path(wd, "plot", analysis_step)
res_path <- file.path(wd, "result", analysis_step)
fs::dir_create(c(plot_path, res_path))

## load packages
library(tidyverse)
library(Seurat)
library(openxlsx2)
source("scripts/Rscripts/helpers/harmonize_symbols.R")

# read in data ----
# from OMIX
cts <- Read10X("data/OMIX013242/")
seu <- CreateSeuratObject(counts = cts)
head(colnames(seu))
tail(colnames(seu))
sc_tags <- sub("^[ATGC]{16}-1_", "", colnames(seu)) %>% unique()
length(sc_tags)

# from paper
TableS1B <- wb_to_df(wb_load(file.path(wd, "data/Table_S1.xlsx")), sheet = "Table S1B")

# from NGDC (https://ngdc.cncb.ac.cn/gsa-human/browse/HRA008994)
# HRA_tbl <- wb_to_df(wb_load(file.path(wd, "data/HRA008994.xlsx")), sheet = 1)
# 
# HRA_tbl <- HRA_tbl %>% 
#   dplyr::select(
#     Patient_ID = `Individual Identifier`,
#     sample_id = `Sample Name`,
#     Gender
#   ) 
# 
# HRA_tbl$Patient_ID %>% unique() %>% length()
# HRA_tbl$sample_id %>% unique() %>% length()
## > lacking in important information

# additional information derived from "Individuals & samples"
# excel file was created manually by copy and paste
# number of cells are read from FigS3B
HRA_tbl <- wb_to_df(wb_load(file.path(wd, "data/HRA008994_2.xlsx")), sheet = 1)
HRA_tbl <- HRA_tbl %>% 
  dplyr::select(
    Patient_ID = `Individual Identifier`,
    sample_id =  `Sample Name`,
    Gender,
    sample_type = `Sample Description`,
    n_cells_figs3,
    pt_id_figs3
  )
HRA_tbl <- HRA_tbl %>% 
  mutate(
    time = sub("^(Pre|On).*", "\\1", sample_type),
    tissue = sub(".*(Tumor tissue|PBMC)$", "\\1", sample_type)
  ) %>% 
  left_join(TableS1B[,1:2]) %>% 
  filter(tissue != "PBMC")

# map sample info from HRA to OMIX scRNA-seq data based on cell numbers in FigS3 ----
samples_pre <- HRA_tbl %>% 
  filter(time == "Pre") %>% 
  dplyr::select(Patient_ID, sample_id, Gender, time, pt_id_figs3, n_cells_figs3) %>% 
  arrange(n_cells_figs3)

samples_on <- HRA_tbl %>% 
  filter(time == "On") %>% 
  dplyr::select(Patient_ID, sample_id, Gender, time, pt_id_figs3, n_cells_figs3) %>% 
  arrange(n_cells_figs3)

meta <- seu[[]]
meta$sc_tags <- sub("^[ATGC]{16}-1_", "", rownames(meta))
df <- as.data.frame(table(meta$sc_tags)) %>%
  rename(sc_tags = Var1, n_cells = Freq)
df_pre <- df %>%
  filter(str_detect(sc_tags, "_1$")) %>%
  arrange(n_cells)
df_on <- df %>%
  filter(str_detect(sc_tags, "_3$")) %>%
  arrange(n_cells)

map_pre <- bind_cols(samples_pre, df_pre)
map_on <- bind_cols(samples_on, df_on)

sample_map <- bind_rows(map_pre, map_on) %>% 
  dplyr::select(Patient_ID, sample_id, Gender, time, pt_id_figs3, sc_tags)
write_csv(sample_map, file.path(res_path, "sample_map.csv"))

# add metadata from TableS1B
TableS1B <- TableS1B %>% rename(
  ACRG = ACRG_Subtype_PreTreatment, 
  TCGA = TCGA_Subtype_PreTreatment,
  Eco_pre = EcoType_PreTreatment,
  Eco_post = EcoType_PostTreatment
  )

meta <- meta %>% 
  rownames_to_column(var = "barcode") %>% 
  left_join(sample_map, by = "sc_tags") %>% 
  left_join(TableS1B, by = "sc_tags") %>% 
  column_to_rownames(var = "barcode")

stopifnot(
  !anyNA(meta$sample_id),
  !anyNA(meta$Patient_ID),
  !anyNA(meta$time)
)

seu@meta.data <- meta
seu$dataset <- "OMIX013242"
seu$tissue_type <- "T"
seu@meta.data <- seu@meta.data %>% rename(patient = Patient_ID)
seu@meta.data <- seu@meta.data %>% rename(sample = sample_id)
seu@meta.data <- mutate_if(seu@meta.data, is.character, as.factor)

levels(seu$ACRG)[levels(seu$ACRG) == "NA"] <- NA_character_
levels(seu$ACRG)[levels(seu$ACRG) == "EMT"] <- "MSS/EMT"
levels(seu$ACRG)[levels(seu$ACRG) == "MSS/TP53pos"] <- "MSS/TP53+"
levels(seu$ACRG)[levels(seu$ACRG) == "MSS/TP53neg"] <- "MSS/TP53-"

str(seu[[]])

# harmonize symbols ----
seu <- harmonize_symbols(seu)
write_csv(seu@misc$symbol_mapping, file.path(res_path, "HGNC_mapping.csv"))
write_csv(seu@misc$symbol_issues, file.path(res_path, "HGNC_issues.csv"))

## briefly QC
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
VlnPlot(seu, features = c("nFeature_RNA","nCount_RNA","percent.mt"), ncol = 3, pt.size = 0)
ggsave("QC_vln_unfil.png", path = plot_path, width = 5, height = 3, units = "in", dpi = 150)
## > the data looks already QC'd
## number of cells match with the paper description

saveRDS(seu, "out_data/RDSfiles/seu_010.RDS")
