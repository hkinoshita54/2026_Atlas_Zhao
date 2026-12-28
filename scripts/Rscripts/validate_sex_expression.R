# Validation of reported sex (Gender) in 2026_Atlas_Zhao
# Input: existing Seurat v5 object 'seu' with RNA counts
# Run in RStudio from the project root.

library(Seurat)
library(Matrix)
library(dplyr)
library(ggplot2)

res_dir <- "result/sex_validation"
plot_dir <- "plot/sex_validation"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Define sex-associated marker genes ----------------------------------------

y_genes <- c("RPS4Y1", "DDX3Y", "KDM5D", "EIF1AY", "UTY", "USP9Y")
sex_genes <- c("XIST", y_genes)

counts <- LayerData(seu, assay = "RNA", layer = "counts")
meta <- seu[[]][colnames(counts), , drop = FALSE]
stopifnot(identical(rownames(meta), colnames(counts)))

missing_genes <- setdiff(sex_genes, rownames(counts))
if (length(missing_genes) > 0L) {
  warning("Missing sex markers: ", paste(missing_genes, collapse = ", "))
}
y_genes <- intersect(y_genes, rownames(counts))
sex_genes <- intersect(sex_genes, rownames(counts))
if (!"XIST" %in% sex_genes || length(y_genes) < 2L) {
  stop("XIST and at least two Y-linked markers are required. Check gene IDs.")
}

# 2. Check metadata consistency ------------------------------------------------

meta <- meta |>
  mutate(across(c(sample_id, patient, time, Gender), as.character))

stopifnot(!anyNA(meta[c("sample_id", "patient", "time", "Gender")]))
stopifnot(all(meta$Gender %in% c("female", "male")))

sample_info <- meta |>
  distinct(sample_id, patient, time, Gender) |>
  arrange(Gender, patient, match(time, c("Pre", "On")), sample_id)

# A sample must have one patient, time point and recorded sex.
if (anyDuplicated(sample_info$sample_id)) {
  print(sample_info |> filter(duplicated(sample_id) |
                                duplicated(sample_id, fromLast = TRUE)))
  stop("Inconsistent metadata within sample_id.")
}

# Each patient should also have a consistent recorded sex.
patient_check <- sample_info |>
  group_by(patient) |>
  summarise(n_samples = n(),
            n_recorded_sexes = n_distinct(Gender),
            recorded_sex = paste(sort(unique(Gender)), collapse = ";"),
            .groups = "drop")

write.csv(patient_check,
          file.path(res_dir, "patient_metadata_check.csv"), row.names = FALSE)

if (any(patient_check$n_recorded_sexes > 1L)) {
  warning("Some patients have inconsistent Gender values between samples.")
  print(patient_check |> filter(n_recorded_sexes > 1L))
}

# 3. Calculate pseudobulk expression and detection rates -----------------------

# Only extract the small marker-gene matrix; retain sparsity.
marker_counts <- counts[sex_genes, , drop = FALSE]
cell_umi <- Matrix::colSums(counts)
sample_indices <- split(seq_len(ncol(counts)), meta$sample_id)

sample_results <- lapply(names(sample_indices), function(s) {
  idx <- sample_indices[[s]]
  x <- marker_counts[, idx, drop = FALSE]
  n_cells <- length(idx)
  total_umi <- sum(cell_umi[idx])

  stopifnot(total_umi > 0)

  gene_counts <- Matrix::rowSums(x)
  cpm <- 1e6 * gene_counts / total_umi
  pct_detected <- 100 * Matrix::rowSums(x > 0) / n_cells

  # Sum Y-linked transcripts, and separately measure the fraction of
  # cells with at least one detected Y-linked marker.
  y_counts <- x[y_genes, , drop = FALSE]
  y_cpm <- 1e6 * sum(y_counts) / total_umi
  y_any_pct <- 100 * mean(Matrix::colSums(y_counts) > 0)

  list(
    gene = tibble(
      sample_id = s,
      gene = sex_genes,
      n_cells = n_cells,
      total_umi = total_umi,
      raw_count = as.numeric(gene_counts[sex_genes]),
      CPM = as.numeric(cpm[sex_genes]),
      log2_CPM1 = log2(CPM + 1),
      pct_detected = as.numeric(pct_detected[sex_genes])
    ),
    sample = tibble(
      sample_id = s,
      n_cells = n_cells,
      total_umi = total_umi,
      XIST_CPM = unname(cpm["XIST"]),
      XIST_pct = unname(pct_detected["XIST"]),
      Y_CPM = y_cpm,
      Y_any_pct = y_any_pct,
      n_Y_markers_detected = sum(gene_counts[y_genes] > 0)
    )
  )
})

sex_gene_df <- bind_rows(lapply(sample_results, function(z) z$gene)) |>
  left_join(sample_info, by = "sample_id") |>
  arrange(Gender, patient, match(time, c("Pre", "On")), sample_id,
          match(gene, sex_genes))

sex_summary <- bind_rows(lapply(sample_results, function(z) z$sample)) |>
  left_join(sample_info, by = "sample_id") |>
  arrange(Gender, patient, match(time, c("Pre", "On")), sample_id) |>
  select(sample_id, patient, time, Gender, everything())

write.csv(sex_gene_df, file.path(res_dir, "sex_marker_expression.csv"),
          row.names = FALSE)
write.csv(sex_summary, file.path(res_dir, "sex_sample_summary.csv"),
          row.names = FALSE)

print(sex_summary, n = Inf)

# 4. Dot plot of marker genes by sample ----------------------------------------

# Adjacent rows show samples from the same patient (Pre, then On).
sample_labels <- with(sample_info,
                      paste(patient, time, sample_id, sep = " | "))

sex_gene_df <- sex_gene_df |>
  mutate(gene = factor(gene, levels = sex_genes),
         sample_label = factor(paste(patient, time, sample_id, sep = " | "),
                               levels = rev(sample_labels)))

p_dot <- ggplot(sex_gene_df, aes(x = gene, y = sample_label)) +
  geom_point(aes(size = pct_detected, color = log2_CPM1)) +
  facet_grid(Gender ~ ., scales = "free_y", space = "free_y") +
  scale_size_area(max_size = 6, name = "Cells detected (%)",
                  limits = c(0, 100)) +
  scale_color_viridis_c(name = "log2(CPM + 1)") +
  labs(x = NULL, y = NULL, title = "Sex marker expression by sample") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.minor = element_blank())

p_dot

ggsave(file.path(plot_dir, "sex_marker_dotplot.pdf"), p_dot,
       width = 8, height = max(5, nrow(sample_info) * 0.24 + 2))

# 5. Compare XIST with total Y-marker expression -------------------------------

p_scatter <- ggplot(sex_summary,
                    aes(x = log2(XIST_CPM + 1),
                        y = log2(Y_CPM + 1), color = Gender)) +
  geom_point(aes(shape = time), size = 3) +
  scale_color_manual(values = c(female = "#D55E00", male = "#0072B2")) +
  labs(x = "XIST: log2(CPM + 1)",
       y = "Sum of Y markers: log2(CPM + 1)",
       color = "Recorded sex", shape = "Time") +
  theme_bw(base_size = 12)

p_scatter

ggsave(file.path(plot_dir, "XIST_vs_Y_expression.pdf"), p_scatter,
       width = 6.5, height = 5.5)

# Interpret the dot plot and scatter plot jointly.
# No automatic sex reassignment or sample exclusion is performed.
# Investigate discordant samples using cell-type-specific expression and,
# where possible, genotype-based sample identity verification.
