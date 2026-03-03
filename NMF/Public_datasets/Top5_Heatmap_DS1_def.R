# ============================================================
# Top 5 Genes per Program - Staircase Heatmap
# DATASET 1 (DATASET_1) | K = 22
# ============================================================

library(pheatmap)

# ---- CONFIGURACIÓN ----
K_SELECTED   <- 22   # K óptimo  → archivo que se carga de cNMF
K_RETAINED   <- 15   # Programas que se retienen para el heatmap (K_1 ... K_15)
dataset_name <- "DATASET_1"
cnmf_path    <- file.path("cNMF", "D1_output", "DATASET_1")
base_path    <- "D1_output"
output_final <- file.path(base_path, paste0("Final_K", K_SELECTED, "_Analysis_2_def"))
dir.create(output_final, showWarnings = FALSE, recursive = TRUE)

# ---- CURATED MAP (etiquetas manuales por programa) ----
# Solo los K_RETAINED programas que se retienen
curated_map <- c(
  K_1  = "cDC1",
  K_2  = "cDC2",
  K_3  = "cDC1",
  K_4  = "mregDC",
  K_5  = "k5",
  K_6  = "mregDC",
  K_7  = "Activation",
  K_8  = "k8",
  K_9  = "k9",
  K_10 = "k10",
  K_11 = "mregDC",
  K_12 = "k12",
  K_13 = "k13",
  K_14 = "INF_response",
  K_15 = "k15"
)

# ============================================================
# A partir de aquí el código es idéntico para todos los datasets
# ============================================================

# ---- 1. CARGAR GENE Z-SCORES ----
gene_zscore_file <- file.path(
  cnmf_path,
  paste0(dataset_name, ".gene_spectra_score.k_", K_SELECTED, ".dt_0_15.txt")
)

if (!file.exists(gene_zscore_file)) stop("No se encuentra el archivo: ", gene_zscore_file)

gene_zscores <- read.table(gene_zscore_file, header = TRUE, row.names = 1, sep = "\t")

# Detectar transposición
if (nrow(gene_zscores) < ncol(gene_zscores)) {
  gene_zscores <- t(gene_zscores)
}

gene_zscores <- as.matrix(gene_zscores)
colnames(gene_zscores) <- paste0("K_", seq_len(ncol(gene_zscores)))

cat("✓ Gene Z-scores cargados:", nrow(gene_zscores), "genes ×",
    ncol(gene_zscores), "programas\n")

# ---- 2. CALCULAR TOP GENES POR PROGRAMA ----
# Se usan solo los programas retenidos (K_1 ... K_RETAINED)
program_levels <- paste0("K_", 1:K_RETAINED)

top_genes_per_program <- lapply(program_levels, function(prog) {
  prog_scores <- gene_zscores[, prog]
  top_genes   <- names(sort(prog_scores, decreasing = TRUE))[1:20]
  data.frame(
    Program = prog,
    Gene    = top_genes,
    Zscore  = prog_scores[top_genes],
    Rank    = 1:20,
    stringsAsFactors = FALSE
  )
})

top_genes_df <- do.call(rbind, top_genes_per_program)

# Ordenar correctamente (factor para evitar orden alfanumérico K_1, K_10, K_11...)
top_genes_df$Program <- factor(top_genes_df$Program, levels = program_levels)
top_genes_df <- top_genes_df[order(top_genes_df$Program, -top_genes_df$Zscore), ]

cat("✓ Top genes calculados\n")

# ---- 3. CONSTRUIR program_curated_df ----
# Intentar cargar desde CSV si existe, si no usar curated_map hardcodeado
csv_path <- file.path(output_final, "Program_Curated_Labels.csv")

if (file.exists(csv_path)) {
  program_curated_df <- read.csv(csv_path, stringsAsFactors = FALSE)
  cat("✓ Program_Curated_Labels.csv cargado desde disco\n")
} else {
  program_curated_df <- data.frame(
    Program       = program_levels,
    Curated_Label = curated_map[program_levels],
    stringsAsFactors = FALSE
  )
  cat("✓ program_curated_df construido desde curated_map hardcodeado\n")
}

# ---- 4. CURATED LABELS ----
curated_labels <- setNames(program_curated_df$Curated_Label, program_curated_df$Program)
curated_labels <- curated_labels[program_levels]

# ---- 5. MATRIZ TOP5 ----
top5_genes_list <- split(top_genes_df, top_genes_df$Program)
top5_genes_list <- lapply(top5_genes_list, function(x) head(as.character(x$Gene), 5))
top5_genes_ordered <- unlist(top5_genes_list)

gene_matrix_top5 <- gene_zscores[top5_genes_ordered, program_levels]

# Versión con nombres curados
gene_matrix_top5_curated <- gene_matrix_top5
colnames(gene_matrix_top5_curated) <- curated_labels

cat("✓ Matriz Top5 construida:", nrow(gene_matrix_top5), "genes ×",
    ncol(gene_matrix_top5), "programas\n")

# ---- 6. HEATMAPS ----

# --- 6a. Top5 con nombres K_1, K_2... (PDF) ---
pdf(file.path(output_final, "Top5_Genes_Heatmap_Staircase.pdf"),
    width = 8, height = 12)
pheatmap(
  gene_matrix_top5,
  color        = colorRampPalette(c("blue", "white", "red"))(100),
  scale        = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  fontsize_row = 7,
  fontsize_col = 10,
  main         = sprintf("Top 5 Genes per Program (K=%d)", K_SELECTED),
  border_color = NA
)
dev.off()

# --- 6b. Top5 con nombres K_1, K_2... (PNG) ---
png(file.path(output_final, "Top5_Genes_Heatmap_Staircase.png"),
    width = 8, height = 12, units = "in", res = 300)
pheatmap(
  gene_matrix_top5,
  color        = colorRampPalette(c("blue", "white", "red"))(100),
  scale        = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  fontsize_row = 7,
  fontsize_col = 10,
  main         = sprintf("Top 5 Genes per Program (K=%d)", K_SELECTED),
  border_color = NA
)
dev.off()

# --- 6c. Top5 con nombres curados (PDF) ---
pdf(file.path(output_final, "Top5_Genes_Heatmap_Staircase_Curated.pdf"),
    width = 8, height = 12)
pheatmap(
  gene_matrix_top5_curated,
  color        = colorRampPalette(c("blue", "white", "red"))(100),
  scale        = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  fontsize_row = 7,
  fontsize_col = 10,
  main         = sprintf("Top 5 Genes per Curated Program (K=%d)", K_SELECTED),
  border_color = NA
)
dev.off()

# --- 6d. Top5 con nombres curados (PNG) ---
png(file.path(output_final, "Top5_Genes_Heatmap_Staircase_Curated.png"),
    width = 8, height = 12, units = "in", res = 300)
pheatmap(
  gene_matrix_top5_curated,
  color        = colorRampPalette(c("blue", "white", "red"))(100),
  scale        = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  fontsize_row = 7,
  fontsize_col = 10,
  main         = sprintf("Top 5 Genes per Curated Program (K=%d)", K_SELECTED),
  border_color = NA
)
dev.off()

cat("\n✓ LISTO - DS1 (K_SELECTED=", K_SELECTED, "| K_RETAINED=", K_RETAINED, ")\n")
cat("  Archivos guardados en:", output_final, "\n")
cat("  - Top5_Genes_Heatmap_Staircase.pdf / .png\n")
cat("  - Top5_Genes_Heatmap_Staircase_Curated.pdf / .png\n")
