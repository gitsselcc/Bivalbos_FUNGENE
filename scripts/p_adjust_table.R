#!/usr/bin/env Rscript
#
# Nombre:
#     Corrección por comparaciones múltiples para tablas TSV
#
# Versión:
#     2.0.0
#
# Autores:
#     García González Carlos
#     Montiel Vargas Ashley Yael
#
# Descripción:
#     Este script aplica corrección por comparaciones múltiples (p.adjust) a una
#     columna de p-values dentro de una tabla TSV (con encabezado).
#
#     Flujo general:
#       1) Lee una tabla TSV de entrada.
#       2) Localiza la columna de p-values indicada por el usuario (--pcol).
#       3) Convierte esa columna a numérico (NA si falla).
#       4) Calcula p-values ajustados (p_adj) con el método seleccionado:
#            - bonferroni
#            - holm bonferroni
#            - BH (Benjamini-Hochberg / FDR)
#       5) Opcionalmente, si se especifica --group-col, realiza el ajuste dentro
#          de cada grupo de esa columna (p.adjust por subtabla).
#       6) Agrega:
#            - una columna con p-values ajustados
#            - una columna booleana de significancia (TRUE/FALSE) usando alpha
#       7) Escribe la tabla final como TSV.
#
#     Notas:
#       - La corrección ignora NAs: solo ajusta p-values no-NA y preserva NA.
#       - Si se usa --group-col, el número de pruebas "m" cambia por grupo,
#         y por tanto el p_adj se interpreta dentro de cada partición.
#
# Entrada:
#     -i, --input  -> Archivo TSV con encabezado.
#
# Salida:
#     -o, --output -> Archivo TSV con columnas nuevas:
#         * <pcol>_adj_<method>
#         * signif_<method>_alpha_<alpha>
#
# Argumentos:
#     -i, --input
#         Archivo de entrada TSV (con header). Obligatorio.
#
#     -o, --output
#         Archivo de salida TSV. Obligatorio.
#
#     -p, --pcol
#         Nombre EXACTO de la columna de p-values (ej. pval, pval_pic).
#         Obligatorio.
#
#     -m, --method
#         Método de corrección:
#             bonferroni -> Bonferroni
#             holm       -> Holm (Holm-Bonferroni)
#             BH         -> Benjamini-Hochberg (FDR)
#         Obligatorio (acepta alias: bh, fdr, benjamini-hochberg, holm-bonferroni).
#
#     -a, --alpha
#         Umbral de significancia para marcar la columna signif_* (default: 0.05).
#
#     -g, --group-col
#         (Opcional) Columna para corregir por grupos.
#         Si se especifica -> se aplica p.adjust dentro de cada grupo.
#
#     -h, --help
#         Mostrar ayuda y terminar.
#
# Uso:
#     # PGLS con BH (FDR)
#     Rscript p_adjust_table.R \
#       -i pgls_results_orthogroups.tsv \
#       -o pgls_results_orthogroups_BH.tsv \
#       -p pval \
#       -m BH
#
#     # PIC con Holm
#     Rscript p_adjust_table.R \
#       -i pic_results_raw.tsv \
#       -o pic_results_raw_holm.tsv \
#       -p pval_pic \
#       -m holm
#
#     # Bonferroni + alpha 0.01
#     Rscript p_adjust_table.R \
#       -i pgls_results_orthogroups.tsv \
#       -o pgls_results_orthogroups_bonf.tsv \
#       -p pval \
#       -m bonferroni \
#       --alpha 0.01
#
#     # Ajuste por grupos (ej. por clado / orden / familia)
#     Rscript p_adjust_table.R \
#       -i pgls_results_orthogroups.tsv \
#       -o pgls_results_orthogroups_BH_por_orden.tsv \
#       -p pval \
#       -m BH \
#       --group-col Order
#
# Requisitos:
#     - R >= 3.6
#     - Paquete: getopt
#

## Usa tu librería local del cluster
.libPaths("/home/carlosgg/R/library")

suppressPackageStartupMessages({
  library(getopt)
})

spec <- matrix(c(
  "input",     "i", 1, "character",
  "output",    "o", 1, "character",
  "pcol",      "p", 1, "character",
  "method",    "m", 1, "character",
  "alpha",     "a", 1, "double",
  "group_col", "g", 1, "character",
  "help",      "h", 0, "logical"
), byrow = TRUE, ncol = 4)

opt <- getopt(spec)

usage <- function() {
  cat("
==========================================
 p_adjust_table.R
 Corrección por comparaciones múltiples
==========================================

Uso:
  Rscript p_adjust_table.R -i in.tsv -o out.tsv -p pval -m BH [--alpha 0.05] [--group-col col]

Opciones:
  -i, --input       Archivo de entrada TSV (con header).
  -o, --output      Archivo de salida TSV.
  -p, --pcol        Nombre EXACTO de la columna de p-values (ej. 'pval' o 'pval_pic').
  -m, --method      Método de corrección: 'bonferroni', 'holm', 'BH'
                    (BH = Benjamini-Hochberg / FDR).
  -a, --alpha       Umbral de significancia para la columna signif_* (default 0.05).
  -g, --group-col   (Opcional) Nombre de columna para corregir por grupos (se aplica p.adjust dentro de cada grupo).
  -h, --help        Mostrar ayuda.

Ejemplos:
  # PGLS con BH
  Rscript p_adjust_table.R -i pgls_results_orthogroups.tsv -o pgls_results_orthogroups_BH.tsv -p pval -m BH

  # PIC con Holm
  Rscript p_adjust_table.R -i pic_results_orthogroups.tsv -o pic_results_orthogroups_holm.tsv -p pval_pic -m holm

  # Bonferroni y alpha 0.01
  Rscript p_adjust_table.R -i pgls.tsv -o pgls_bonf.tsv -p pval -m bonferroni --alpha 0.01

")
}

if (!is.null(opt$help)) {
  usage()
  quit(status = 0)
}

## Requeridos
req <- c("input", "output", "pcol", "method")
missing <- req[sapply(req, function(x) is.null(opt[[x]]))]
if (length(missing) > 0) {
  cat("[ERROR] Faltan argumentos:", paste(missing, collapse = ", "), "\n\n")
  usage()
  quit(status = 1)
}

if (is.null(opt$alpha)) opt$alpha <- 0.05

method_in <- tolower(opt$method)
method_map <- list(
  "bonferroni" = "bonferroni",
  "holm"       = "holm",
  "holm-bonferroni" = "holm",
  "bh"         = "BH",
  "fdr"        = "BH",
  "benjamini-hochberg" = "BH"
)

if (!method_in %in% names(method_map)) {
  cat("[ERROR] Método inválido:", opt$method, "\n")
  cat("Usa: bonferroni | holm | BH\n")
  quit(status = 1)
}
method <- method_map[[method_in]]

if (!file.exists(opt$input)) {
  cat("[ERROR] No existe el archivo de entrada:", opt$input, "\n")
  quit(status = 1)
}

cat("==========================================\n")
cat(" p_adjust_table.R\n")
cat("==========================================\n")
cat("[INFO] Input   :", opt$input, "\n")
cat("[INFO] Output  :", opt$output, "\n")
cat("[INFO] p-col   :", opt$pcol, "\n")
cat("[INFO] method  :", method, "\n")
cat("[INFO] alpha   :", opt$alpha, "\n")
cat("[INFO] group   :", ifelse(is.null(opt$group_col), "NONE", opt$group_col), "\n\n")

## Leer tabla
df <- read.delim(
  opt$input,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  stringsAsFactors = FALSE
)

if (!opt$pcol %in% colnames(df)) {
  cat("[ERROR] No encuentro la columna de p-values '", opt$pcol, "' en el archivo.\n", sep = "")
  cat("[INFO] Columnas disponibles:\n")
  print(colnames(df))
  quit(status = 1)
}

## Asegurar tipo numérico
p_raw <- suppressWarnings(as.numeric(df[[opt$pcol]]))

## Validación básica
if (all(is.na(p_raw))) {
  cat("[ERROR] La columna ", opt$pcol, " no pudo convertirse a numérico (todo NA).\n", sep = "")
  quit(status = 1)
}

## Columnas de salida
p_adj_name <- paste0(opt$pcol, "_adj_", method)
signif_name <- paste0("signif_", method, "_alpha_", gsub("\\.", "_", as.character(opt$alpha)))

## Función que ajusta cuidando NAs
adjust_vec <- function(p, method) {
  out <- rep(NA_real_, length(p))
  ok <- which(!is.na(p))
  if (length(ok) > 0) out[ok] <- p.adjust(p[ok], method = method)
  out
}

## Ajuste (global o por grupos)
if (!is.null(opt$group_col)) {
  if (!opt$group_col %in% colnames(df)) {
    cat("[ERROR] group-col no existe en la tabla:", opt$group_col, "\n")
    quit(status = 1)
  }
  grp <- df[[opt$group_col]]

  df[[p_adj_name]] <- NA_real_
  for (g in unique(grp)) {
    idx <- which(grp == g)
    df[[p_adj_name]][idx] <- adjust_vec(p_raw[idx], method)
  }
} else {
  df[[p_adj_name]] <- adjust_vec(p_raw, method)
}

df[[signif_name]] <- ifelse(!is.na(df[[p_adj_name]]) & df[[p_adj_name]] < opt$alpha, TRUE, FALSE)

## Guardar
write.table(
  df,
  file = opt$output,
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("[OK] Guardado:", opt$output, "\n")
cat("[OK] Columnas añadidas:\n")
cat("  -", p_adj_name, "\n")
cat("  -", signif_name, "\n\n")
cat("Listo.\n")

