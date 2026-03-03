# ==============================================================================
# FIGURE 3: HEATMAP OF TOP DEGs - COLUMNAS ORDENADAS POR miRNA
# ------------------------------------------------------------------------------
# INSTRUCCIONES:
#   1. Coloca este script en la RAÍZ de tu proyecto (donde está el .Rproj)
#   2. Asegúrate de que existen las carpetas:
#        objects/01.4.removeBathEffect/
#        objects/01.1.Preprocessing.without42.clean/
#   3. Ejecuta con: source("Figure3_Heatmap_Fixed.R")
#      o abre en RStudio y pulsa "Source"
#
# ARCHIVOS QUE NECESITA (RDS):
#   - objects/01.4.removeBathEffect/01.4.removeBathEffect.results_list.limma.NOT_PAIRED_removeBatchEffect.rds
#   - objects/01.1.Preprocessing.without42.clean/01.1.Preprocessing.without42.clean.colorsConditions.rds
#   - objects/01.1.Preprocessing.without42.clean/lcpmTMM_biomart.rds
#   - objects/01.1.Preprocessing.without42.clean/cpmTMM_biomart.rds
#   - objects/01.1.Preprocessing.without42.clean/01.1.Preprocessing.without42.clean.samplesMetadata.rds
#
# OUTPUT: Figure3_Heatmap_Top_DEGs_FIXED.png  (en la raíz del proyecto)
# ==============================================================================

library(here)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(dplyr)

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------
prefix.prev        <- "01.4.removeBathEffect"
objectsPath.prev   <- here::here("objects", "01.4.removeBathEffect")

prefix.prev1       <- "01.Preprocessing.without42.clean"
objectsPath.prev1  <- here::here("objects", "01.1.Preprocessing.without42.clean")

# ------------------------------------------------------------------------------
# 1. Carga de datos
# ------------------------------------------------------------------------------
message("Cargando datos...")

results_list <- readRDS(
  file.path(objectsPath.prev,
            paste0(prefix.prev,
                   ".results_list.limma.NOT_PAIRED_removeBatchEffect.rds"))
)

colorsConditions <- readRDS(
  file.path(objectsPath.prev1,
            paste0(prefix.prev1, ".colorsConditions.rds"))
)

cpmTMM_biomart <- readRDS(
  file.path(objectsPath.prev1, "cpmTMM_biomart.rds")
)

samplesMetadata <- readRDS(
  file.path(objectsPath.prev1,
            paste0(prefix.prev1, ".samplesMetadata.rds"))
)

# ------------------------------------------------------------------------------
# 2. Extraer top DEGs (|logFC| >= 1, adj.P.Val <= 0.05)
# ------------------------------------------------------------------------------
message("Extrayendo DEGs...")

all_degs <- unique(unlist(lapply(results_list, function(res) {
  tt <- res$topTable
  rownames(tt)[abs(tt$logFC) >= 1 & tt$adj.P.Val <= 0.05]
})))

# Intersectar con genes presentes en la matriz
all_degs <- intersect(all_degs, rownames(cpmTMM_biomart))
message("Número de DEGs: ", length(all_degs))

# ------------------------------------------------------------------------------
# 3. Matriz de expresión z-score
# ------------------------------------------------------------------------------
matrix.expr <- cpmTMM_biomart[all_degs, ]
matrix.expr  <- t(scale(t(matrix.expr)))
matrix.expr[is.na(matrix.expr)] <- 0   # por si alguna fila tiene varianza 0

# ------------------------------------------------------------------------------
# 4. Construir tabla de anotación de columnas
# ------------------------------------------------------------------------------
col_anno_df <- samplesMetadata %>%
  select(Cell_type, Condition) %>%
  rename(CellType = Cell_type)

# -- Extraer miRNA del campo Condition (ej. "cDC1_miR-100" -> "miR-100")
col_anno_df$miRNA <- gsub(".*(miR-[0-9a-zA-Z]+b?).*", "\\1", col_anno_df$Condition)
col_anno_df$miRNA[!grepl("miR-", col_anno_df$Condition)] <- "Empty"

# ------------------------------------------------------------------------------
# 5. ORDENAR columnas: primero por CellType, luego por miRNA
# ------------------------------------------------------------------------------

# Orden de miRNAs dentro de cada grupo celular
mirna_levels <- c("miR-100", "miR-184", "miR-187", "miR-486", "miR-503b", "Empty")

col_anno_df$CellType <- factor(col_anno_df$CellType, levels = c("cDC1", "cDC2"))
col_anno_df$miRNA    <- factor(col_anno_df$miRNA,    levels = mirna_levels)

# Índices de ordenación
sample_order <- order(col_anno_df$CellType, col_anno_df$miRNA)

# Reordenar matriz y anotación
matrix_ordered   <- matrix.expr[, sample_order]
col_anno_ordered <- col_anno_df[sample_order, , drop = FALSE]

# ------------------------------------------------------------------------------
# 6. Colores de anotación
# ------------------------------------------------------------------------------

# CellType colors (se toman del objeto colorsConditions)
celltype_colors <- colorsConditions$CellType   # named vector

# Condition colors (para la barra de Condition, que incluye cDC1_Empty, etc.)
condition_colors <- colorsConditions$Condition  # named vector

# miRNA colors: uno por miRNA (extraemos del objeto Condition si están disponibles,
# si no, asignamos una paleta por defecto)
mirna_present <- levels(col_anno_ordered$miRNA)

# Paleta de reserva por si colorsConditions$microRNA no tiene todos los valores
pal <- c("#1F78B4","#B2DF8A","#33A02C","#FB9A99","#E31A1C","#A6CEE3")
mirna_colors <- setNames(pal[seq_along(mirna_present)], mirna_present)

# Si existe colorsConditions$microRNA, sobreescribir donde coincida
if (!is.null(colorsConditions$microRNA)) {
  matched <- intersect(mirna_present, names(colorsConditions$microRNA))
  mirna_colors[matched] <- colorsConditions$microRNA[matched]
}

# ------------------------------------------------------------------------------
# 7. HeatmapAnnotation (barras superiores)
# ------------------------------------------------------------------------------

# Usamos SOLO las condiciones que realmente aparecen en los datos
conditions_present  <- unique(as.character(col_anno_ordered$Condition))
condition_colors_ok <- condition_colors[conditions_present]
condition_colors_ok <- condition_colors_ok[!is.na(condition_colors_ok)]

celltypes_present  <- unique(as.character(col_anno_ordered$CellType))
celltype_colors_ok <- celltype_colors[celltypes_present]
celltype_colors_ok <- celltype_colors_ok[!is.na(celltype_colors_ok)]

ha <- HeatmapAnnotation(
  CellType  = col_anno_ordered$CellType,
  Condition = col_anno_ordered$Condition,
  col = list(
    CellType  = celltype_colors_ok,
    Condition = condition_colors_ok
  ),
  annotation_name_gp  = gpar(fontsize = 10, fontface = "bold"),
  annotation_name_side = "right",
  gap = unit(1, "mm")
)

# ------------------------------------------------------------------------------
# 8. Crear Heatmap
# ------------------------------------------------------------------------------
message("Creando heatmap...")

hh_expr <- Heatmap(
  matrix_ordered,
  name = "Z-score",

  # Anotación superior
  top_annotation = ha,

  # *** COLUMNAS: sin clustering, ordenadas por CellType + miRNA ***
  cluster_columns  = FALSE,          # <-- CLAVE: desactiva clustering de columnas
  column_split     = col_anno_ordered$CellType,  # divide en cDC1 | cDC2
  column_gap       = unit(3, "mm"),

  # Filas: sí se clusteriza (pon FALSE si no quieres clustering de genes)
  cluster_rows     = TRUE,
  clustering_distance_rows = "pearson",

  # Etiquetas
  show_row_names    = TRUE,
  show_column_names = TRUE,
  row_names_gp      = gpar(fontsize = 5),
  column_names_gp   = gpar(fontsize = 7),
  column_names_rot  = 45,

  # Título
  column_title      = "Heatmap of Top DEGs across all conditions",
  column_title_gp   = gpar(fontface = "bold", fontsize = 12),

  # Colores de la matriz
  col = colorRamp2(c(-2, 0, 2), c("#3B4CC0", "white", "#B40426")),

  border = TRUE,

  # Leyenda
  heatmap_legend_param = list(
    title          = "Z-score",
    legend_height  = unit(4, "cm"),
    border         = "black"
  )
)

# ------------------------------------------------------------------------------
# 9. Guardar PNG
# ------------------------------------------------------------------------------
out_file <- here::here("Figure3_Heatmap_Top_DEGs_FIXED.png")
message("Guardando en: ", out_file)

png(out_file, width = 2400, height = 3200, res = 300)
  grid.newpage()
  draw(hh_expr, merge_legend = TRUE)
dev.off()

message("✅ Heatmap guardado correctamente en: ", out_file)
