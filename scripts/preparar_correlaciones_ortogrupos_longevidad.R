#!/usr/bin/env Rscript
#
# Nombre:
#   Integración de AnAge, BUSCO y OrthoFinder para preparación de PGLS, PIC, RF y MLP
#
# Version:
#   3.3.5
#
# Autores:
#   Garcia Gonzalez Carlos
#   Pineda Martinez Pedro Daniel
#   Lopez Ordaz Hector Jesus
#   Samano Basilio Mario Alejandro
#
# Descripcion:
#   Este script integra y estandariza insumos para analisis comparativos
#   basados en ortogrupos y filogenia, generando salidas consistentes para:
#
#     - PGLS (Phylogenetic Generalized Least Squares)
#     - PIC  (Phylogenetic Independent Contrasts)
#     - RF   (Random Forest)
#     - MLP  (Red neuronal / multilayer perceptron)
#
#   Integra informacion de:
#     1) AnAge:
#        - Longevidad maxima ("Maximum.longevity..yrs.") por especie.
#     2) BUSCO:
#        - Metricas de calidad/completitud por especie (genoma o proteoma).
#     3) OrthoFinder:
#        - Orthogroups.GeneCount.tsv con conteos de copias por ortogrupo.
#     4) Arbol de especies:
#        - Newick (por ejemplo SpeciesTree_rooted.txt), tipicamente generado
#          por OrthoFinder.
#
#   Objetivos del script:
#     A) Construir una tabla de metadata final por especie (AnAge + BUSCO),
#        limitada a especies que se puedan mapear a Orthogroups.GeneCount.
#
#     B) Construir una matriz de conteos Orthogroups.GeneCount por especie,
#        filtrada por:
#           - Presencia minima en el conjunto FINAL de especies
#             (denominador real), segun un criterio configurable.
#           - Variacion minima en el conteo de copias entre especies, usando
#             un metodo configurable (range/iqr/sd/mad).
#
#     C) Generar un arbol podado a las especies finales y renombrado para que
#        sus tips coincidan EXACTAMENTE con los nombres de AnAge/BUSCO.
#
#     D) Emitir reportes de trazabilidad:
#           - mapping_report: como se mapeo cada especie a columnas de OrthoFinder
#           - filter_stats: estadisticas de filtros por ortogrupo
#
# Notas importantes:
#   - El matching entre fuentes se logra mediante normalizacion y heuristicas
#     sobre nombres de archivo y nombres de especie.
#   - El arbol se "limpia" removiendo sufijos tipo:
#         _GCA_########.#...
#         _GCF_########.#...
#     para evitar fallas de matching con nombres base.
#
# Flujo de trabajo (resumen):
#   1) Leer AnAge, BUSCO y Orthogroups.GeneCount.
#   2) Unir AnAge + BUSCO mediante especie_norm (minusculas y espacios colapsados).
#   3) Mapear especies finales a columnas de Orthogroups usando:
#        - (opcional) 'archivo_descarga' (si existe en BUSCO)
#        - nombre de especie "Genus_species" como fallback
#      y guardar un reporte de mapeo.
#   4) Subset Orthogroups a especies mapeadas y filtrar ortogrupos por:
#        - presencia minima (sobre el conjunto FINAL de especies)
#        - variacion minima segun metodo elegido
#      y guardar stats de filtros por ortogrupo.
#   5) Leer arbol, limpiar sufijos GCA/GCF, podar a especies finales,
#      y renombrar tips a nombres EXACTOS de AnAge.
#   6) Escribir salidas finales.
#
# Salidas:
#   Dado un prefijo P (out-prefix), se generan:
#     - P_mapping_report.tsv
#         Reporte por especie de mapeo a columnas Orthogroups.
#
#     - P_Orthogroups_filter_stats.tsv
#         Estadisticas de filtros por ortogrupo:
#           n_present, var_value, keep_final, etc.
#
#     - P_metadata.tsv
#         Metadata final por especie (AnAge + BUSCO + columnas auxiliares
#         usadas para mapeo).
#
#     - P_species.txt
#         Lista de especies finales (una por linea).
#
#     - P_Orthogroups_counts_filtered.tsv
#         Orthogroups.GeneCount filtrado a OGs retenidos y especies finales,
#         con columnas renombradas exactamente como en AnAge (meta_final$especie).
#
#     - P_SpeciesTree_pruned.nwk
#         Arbol podado y renombrado a nombres AnAge.
#
# Criterios y parametros de filtrado:
#   - presence-pct:
#       Proporcion (0,1] de especies FINALES donde un OG debe estar presente.
#       La presencia se define por presence-mode.
#       El umbral absoluto se calcula como:
#         ceil(presence-pct * n_species_final)
#
#   - presence-mode:
#       * copies: presente si count > 0
#       * any   : presente si no-NA
#       * none  : desactiva filtro de presencia
#
#   - var-method:
#       Metodo para cuantificar variacion por ortogrupo:
#         range: max - min
#         iqr  : IQR
#         sd   : desviacion estandar
#         mad  : desviacion absoluta mediana (constant = 1)
#         none : desactiva filtro de variacion
#
#   - min-var:
#       Umbral minimo para var-method (por ejemplo range >= 1.0).
#
#   - na-to-zero:
#       Si se activa, convierte NA a 0 en la matriz antes de filtrar.
#       Util para matrices incompletas o si se prefiere interpretar NA como 0 copias.
#
# Principios FAIR (resumen):
#   - Findable:
#       * Reportes de mapeo y stats por ortogrupo para auditoria.
#   - Accessible:
#       * TSV / TXT / NWK (texto plano).
#   - Interoperable:
#       * Formatos estandar compatibles con R/Python y herramientas filogeneticas.
#   - Reusable:
#       * Filtros parametrizables y explicitos; outputs reproducibles.
#
# Uso:
#   Rscript preparar_correlaciones_ortogrupos_longevidad.R \
#     -a AnAge_filtrado.tsv \
#     -b busco_tabla.tsv \
#     -c Orthogroups.GeneCount.tsv \
#     -t SpeciesTree_rooted.txt \
#     -o aves_ready \
#     --presence-pct 0.9 \
#     --presence-mode copies \
#     --var-method iqr \
#     --min-var 1 \
#
# ============================================================================

## Libreria local
.libPaths("/home/carlosgg/R/library")

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(stringr)
  library(tidyr)
  library(ape)
})

# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------

normalize_name <- function(x) {
  x %>% tolower() %>% str_squish()
}

# Normalizacion robusta para matching:
# - reemplaza espacios por "_"
# - reemplaza caracteres no alfanumericos por "_"
# - colapsa "__" repetidos
# - elimina "_" final
# - pasa a minusculas
#
# Nota:
#   Esto se usa para comparar etiquetas que pueden variar en signos/puntuacion.
norm_match <- function(x) {
  x <- as.character(x)
  x <- str_replace_all(x, " ", "_")
  x <- str_replace_all(x, "[^A-Za-z0-9_]+", "_")
  x <- str_replace_all(x, "__+", "_")
  x <- str_replace(x, "_$", "")
  tolower(x)
}

# Quita sufijos NCBI tipo:
#   _GCA_########.#...
#   _GCF_########.#...
# y cualquier cosa despues, para quedarnos con un nombre base estable.

clean_gca_gcf <- function(x) {
  x <- as.character(x)
  x <- str_replace_all(x, " ", "_")
  x <- str_replace(x, "_GC[AF]_[0-9]+\\.[0-9]+.*$", "")
  x <- str_replace(x, "[\\._-]GC[AF]_[0-9]+\\.[0-9]+.*$", "")
  x <- str_replace_all(x, "__+", "_")
  x <- str_replace(x, "_$", "")
  x
}

# Variacion por fila.
row_var <- function(mat, method) {
  method <- tolower(method)

  if (method == "range") {
    apply(mat, 1, function(x) {
      x <- x[!is.na(x)]
      if (length(x) == 0) return(NA_real_)
      max(x) - min(x)
    })
  } else if (method == "iqr") {
    apply(mat, 1, function(x) {
      x <- x[!is.na(x)]
      if (length(x) == 0) return(NA_real_)
      IQR(x, na.rm = TRUE, type = 7)
    })
  } else if (method == "sd") {
    apply(mat, 1, function(x) {
      x <- x[!is.na(x)]
      if (length(x) == 0) return(NA_real_)
      stats::sd(x)
    })
  } else if (method == "mad") {
    apply(mat, 1, function(x) {
      x <- x[!is.na(x)]
      if (length(x) == 0) return(NA_real_)
      stats::mad(x, constant = 1)
    })
  } else if (method == "none") {
    rep(Inf, nrow(mat))
  } else {
    stop("var-method invalido. Usa: range | iqr | sd | mad | none", call. = FALSE)
  }
}

# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------
option_list <- list(
  make_option(c("-a", "--anage"), 
              type = "character",
              help = "AnAge filtrado (TSV) con columnas: 'especie' y 'Maximum.longevity..yrs.'"),
  
  make_option(c("-b", "--busco"), 
              type = "character",
              help = "Tabla BUSCO (TSV) con columna 'especie'"),
  
  make_option(c("-c", "--orthogroups-count"), 
              type = "character",
              help = "Orthogroups.GeneCount.tsv de OrthoFinder"),
  
  make_option(c("-t", "--tree"),
              type = "character",
              help = "Arbol de especies (Newick), por ejemplo SpeciesTree_rooted.txt"),
  
  make_option(c("-o", "--out-prefix"), 
              dest = "out_prefix", 
              type = "character",
              help = "Prefijo de salida (OBLIGATORIO)"),

  make_option(c("--presence-pct"), 
              dest = "presence_pct", 
              type = "double", 
              default = 1.0,
              help = "Proporcion minima (0-1] de especies FINALES donde el OG esta presente. Default: %default"),
  
  make_option(c("--presence-mode"), 
              dest = "presence_mode", 
              type = "character", 
              default = "copies",
              help = "Definicion de presencia: 'copies' (count>0) | 'any' (no-NA) | 'none'. Default: %default"),

  make_option(c("--var-method"), 
              dest = "var_method", 
              type = "character", 
              default = "range",
              help = "Metodo de variacion: range | iqr | sd | mad | none. Default: %default"),
  
  make_option(c("--min-var"), 
              dest = "min_var", 
              type = "double", 
              default = 1.0,
              help = "Umbral minimo para var-method (ej. range>=X). Default: %default"),

  make_option(c("--na-to-zero"), 
              dest = "na_to_zero", 
              action = "store_true", 
              default = FALSE,
              help = "Convierte NA a 0 en la matriz antes de filtrar. Default: FALSE")
)

opt <- parse_args(OptionParser(option_list = option_list))

# ----------------------------------------------------------------------------
# Validaciones
# ----------------------------------------------------------------------------
req <- c("anage", "busco", "orthogroups-count", "tree", "out_prefix")
missing <- req[sapply(req, function(k) is.null(opt[[k]]) || opt[[k]] == "")]
if (length(missing) > 0) {
  stop(
    paste0(
      "Faltan argumentos: ", paste(missing, collapse = ", "),
      "\nUsa -h para ayuda."
    ),
    call. = FALSE
  )
}

if (!file.exists(opt$anage)) stop("No existe AnAge: ", opt$anage, call. = FALSE)
if (!file.exists(opt$busco)) stop("No existe BUSCO: ", opt$busco, call. = FALSE)
if (!file.exists(opt$`orthogroups-count`)) stop("No existe Orthogroups.GeneCount: ",
                                                opt$`orthogroups-count`, call. = FALSE)
if (!file.exists(opt$tree)) stop("No existe arbol: ", opt$tree, call. = FALSE)

if (opt$presence_pct <= 0 || opt$presence_pct > 1) {
  stop("--presence-pct debe estar en (0,1].", call. = FALSE)
}
opt$presence_mode <- tolower(opt$presence_mode)
if (!(opt$presence_mode %in% c("copies", "any", "none"))) {
  stop("--presence-mode invalido (copies|any|none).", call. = FALSE)
}

opt$var_method <- tolower(opt$var_method)
if (!(opt$var_method %in% c("range", "iqr", "sd", "mad", "none"))) {
  stop("--var-method invalido.", call. = FALSE)
}
if (!is.finite(opt$min_var) || opt$min_var < 0) {
  stop("--min-var debe ser >= 0.", call. = FALSE)
}

# ----------------------------------------------------------------------------
# Header
# ----------------------------------------------------------------------------
cat("=============================================\n")
cat("  Preparacion comparativa   ")
cat("=============================================\n")
cat("[INFO] AnAge           :", opt$anage, "\n")
cat("[INFO] BUSCO           :", opt$busco, "\n")
cat("[INFO] OrthogroupsCnt  :", opt$`orthogroups-count`, "\n")
cat("[INFO] Arbol           :", opt$tree, "\n")
cat("[INFO] out-prefix      :", opt$out_prefix, "\n")
cat("[INFO] presence-pct    :", opt$presence_pct, "\n")
cat("[INFO] presence-mode   :", opt$presence_mode, "\n")
cat("[INFO] var-method      :", opt$var_method, "\n")
cat("[INFO] min-var         :", opt$min_var, "\n")
cat("[INFO] na-to-zero      :", opt$na_to_zero, "\n\n")

# ----------------------------------------------------------------------------
# 1) Leer tablas
# ----------------------------------------------------------------------------
cat("[INFO] Leyendo AnAge...\n")
anage <- read.delim(
  opt$anage,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  stringsAsFactors = FALSE
)

if (!("especie" %in% colnames(anage))) {
  stop("AnAge no tiene columna 'especie'.", call. = FALSE)
}
if (!("Maximum.longevity..yrs." %in% colnames(anage))) {
  stop("AnAge no tiene columna 'Maximum.longevity..yrs.'.", call. = FALSE)
}

# Conservamos solo especies con longevidad conocida
anage <- anage %>% dplyr::filter(!is.na(`Maximum.longevity..yrs.`))
cat("[INFO] Especies con longevidad no-NA en AnAge: ", nrow(anage), "\n", sep = "")

cat("[INFO] Leyendo BUSCO...\n")
busco <- read.delim(
  opt$busco,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  stringsAsFactors = FALSE
)

if (!("especie" %in% colnames(busco))) {
  stop("BUSCO no tiene columna 'especie'.", call. = FALSE)
}

cat("[INFO] Leyendo Orthogroups.GeneCount...\n")
orth_count <- read.delim(
  opt$`orthogroups-count`,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  stringsAsFactors = FALSE
)

if (!("Orthogroup" %in% colnames(orth_count))) {
  stop("Orthogroups.GeneCount.tsv no tiene columna 'Orthogroup'.", call. = FALSE)
}

# ----------------------------------------------------------------------------
# 2) Join AnAge + BUSCO
# ----------------------------------------------------------------------------
anage <- anage %>% dplyr::mutate(especie_norm = normalize_name(especie))
busco <- busco %>% dplyr::mutate(especie_norm = normalize_name(especie))

meta <- anage %>%
  dplyr::inner_join(busco, by = "especie_norm", suffix = c(".anage", ".busco")) %>%
  dplyr::mutate(especie = especie.anage)

cat("[INFO] Especies tras unir AnAge+BUSCO:  ", nrow(meta), "\n", sep = "")
if (nrow(meta) == 0) {
  stop("Join AnAge+BUSCO dio 0 especies. Revisa nombres.", call. = FALSE)
}

# ----------------------------------------------------------------------------
# 3) Mapeo a columnas Orthogroups
# ----------------------------------------------------------------------------
orth_species_cols <- setdiff(colnames(orth_count), "Orthogroup")

# Normalizador para columnas de OrthoFinder
norm_col <- function(x) {
  x %>%
    str_replace_all("\\.fna$|\\.faa$|\\.fa$|\\.fasta$|\\.gz$", "") %>%
    str_replace_all(" ", "_") %>%
    str_replace_all("[^A-Za-z0-9_\\.]+", "_") %>%
    tolower()
}

orth_cols_norm <- data.frame(
  orth_col = orth_species_cols,
  orth_col_norm = norm_col(orth_species_cols),
  stringsAsFactors = FALSE
)

# Construir claves desde metadata:
meta_map <- meta %>%
  dplyr::mutate(
    especie_us = str_replace_all(especie, " ", "_"),
    especie_key_norm = norm_col(especie_us)
  )

# Si existe archivo_descarga, lo usamos como clave fuerte (cuando esta disponible).
# Esto mantiene compatibilidad con BUSCOs que guardan el nombre del archivo/ensamblado.
if ("archivo_descarga" %in% colnames(meta_map)) {
  meta_map <- meta_map %>%
    dplyr::mutate(
      archivo_key = ifelse(
        !is.na(archivo_descarga) & archivo_descarga != "",
        str_replace_all(archivo_descarga, "\\.fna$|\\.faa$|\\.fa$|\\.fasta$|\\.gz$", ""),
        NA_character_
      ),
      archivo_key_norm = ifelse(!is.na(archivo_key), norm_col(archivo_key), NA_character_)
    )
} else {
  meta_map$archivo_descarga <- NA_character_
  meta_map$archivo_key_norm <- NA_character_
}

# Buscador:
#   1) intenta match por archivo (si existe)
#   2) fallback por especie
buscar_columna <- function(archivo_key_norm, especie_key_norm, tbl) {
  if (!is.na(archivo_key_norm) && archivo_key_norm != "") {
    idx <- which(str_detect(tbl$orth_col_norm, fixed(archivo_key_norm)))
    if (length(idx) >= 1) return(tbl$orth_col[idx[1]])
  }
  if (!is.na(especie_key_norm) && especie_key_norm != "") {
    idx <- which(str_detect(tbl$orth_col_norm, fixed(especie_key_norm)))
    if (length(idx) >= 1) return(tbl$orth_col[idx[1]])
  }
  return(NA_character_)
}

meta_map$orth_col <- mapply(
  buscar_columna,
  meta_map$archivo_key_norm,
  meta_map$especie_key_norm,
  MoreArgs = list(tbl = orth_cols_norm),
  USE.NAMES = FALSE
)

# Reporte de mapeo
map_report <- meta_map %>%
  dplyr::select(especie, especie_us, archivo_descarga, orth_col) %>%
  dplyr::mutate(mapeo_ok = !is.na(orth_col))

map_out <- paste0(opt$out_prefix, "_mapping_report.tsv")
write.table(map_report, file = map_out, sep = "\t", row.names = FALSE, quote = FALSE)
cat("[INFO] mapping report:  ", map_out, "\n", sep = "")

meta_final <- meta_map %>% dplyr::filter(!is.na(orth_col))
cat("[INFO] Especies mapeadas a Orthogroups:  ", nrow(meta_final), "\n", sep = "")
if (nrow(meta_final) == 0) {
  stop("0 especies mapeadas a Orthogroups. Revisa mapping_report.", call. = FALSE)
}

species_final <- meta_final$especie
n_species <- length(species_final)
cat("[INFO] Especies FINALES en analisis (denominador real):  ", n_species, "\n", sep = "")

# ----------------------------------------------------------------------------
# 4) Subset Orthogroups + filtros (presencia + variacion)
# ----------------------------------------------------------------------------
orth_sub <- orth_count %>%
  dplyr::select(Orthogroup, dplyr::all_of(meta_final$orth_col))

mat <- as.matrix(orth_sub[, -1, drop = FALSE])
mode(mat) <- "numeric"

if (isTRUE(opt$na_to_zero)) {
  mat[is.na(mat)] <- 0
}

# ---- Filtro de presencia ----
presence_on <- (opt$presence_mode != "none")
min_present_required <- ceiling(opt$presence_pct * n_species)

if (presence_on) {
  if (opt$presence_mode == "copies") {
    n_present <- rowSums(mat > 0, na.rm = TRUE)
  } else {
    # any: presente si no es NA
    n_present <- rowSums(!is.na(mat))
  }
} else {
  # Si se desactiva, consideramos que todos pasan presencia
  n_present <- rep(n_species, nrow(mat))
  min_present_required <- 0
}

# ---- Filtro de variacion ----
var_values <- row_var(mat, opt$var_method)

keep_presence <- if (presence_on) (n_present >= min_present_required) else rep(TRUE, nrow(mat))
keep_var <- if (opt$var_method != "none") (var_values >= opt$min_var) else rep(TRUE, nrow(mat))
keep <- keep_presence & keep_var

orth_filt <- orth_sub[keep, , drop = FALSE]

# Renombrar columnas EXACTO como en AnAge
colnames(orth_filt) <- c("Orthogroup", meta_final$especie)

cat("[INFO] Filtro de presencia: ", ifelse(presence_on, "ON", "OFF"), "\n", sep = "")
if (presence_on) {
  cat("[INFO] Umbral presence-pct (sobre especies finales):  ", opt$presence_pct, "\n", sep = "")
  cat("[INFO] Requeridas (n_present >=):  ", min_present_required, "\n", sep = "")
}
cat("[INFO] Filtro de variacion: ", ifelse(opt$var_method == "none", "OFF", "ON"), "\n", sep = "")
if (opt$var_method != "none") {
  cat("[INFO] var-method: ", opt$var_method, " | min-var: ", opt$min_var, "\n", sep = "")
}
cat("[INFO] OGs tras filtros:  ", nrow(orth_filt), "\n", sep = "")

# Guardar stats de filtros
stats_out <- paste0(opt$out_prefix, "_Orthogroups_filter_stats.tsv")
stats_df <- data.frame(
  Orthogroup = orth_sub$Orthogroup,
  n_species_final = n_species,
  n_present = as.integer(n_present),
  present_required = as.integer(min_present_required),
  presence_keep = keep_presence,
  var_method = opt$var_method,
  var_value = as.numeric(var_values),
  min_var = opt$min_var,
  var_keep = keep_var,
  keep_final = keep,
  stringsAsFactors = FALSE
)
write.table(stats_df, file = stats_out, sep = "\t", row.names = FALSE, quote = FALSE)
cat("[INFO] stats filtros:  ", stats_out, "\n", sep = "")

# ----------------------------------------------------------------------------
# 5) Arbol: limpiar GCA/GCF, podar y renombrar a AnAge
# ----------------------------------------------------------------------------
cat("[INFO] Leyendo arbol...\n")
tree <- read.tree(opt$tree)
tree$node.label <- NULL

tree$tip.label <- clean_gca_gcf(tree$tip.label)

# Matching contra especies finales
target_clean <- clean_gca_gcf(meta_final$especie)

tree_tip_norm <- norm_match(tree$tip.label)
target_norm <- norm_match(target_clean)

common_norm <- intersect(tree_tip_norm, target_norm)

if (length(common_norm) < 2) {
  stop(
    paste0(
      "Muy pocas especies en comun arbol vs especies finales (", length(common_norm), ").\n",
      "Revisa: tips arbol (limpios) vs nombres AnAge.\n",
      "Ejemplo tips arbol: ", paste(head(tree$tip.label, 10), collapse = ", "), "\n",
      "Ejemplo AnAge     : ", paste(head(meta_final$especie, 10), collapse = ", ")
    ),
    call. = FALSE
  )
}

keep_labels <- tree$tip.label[tree_tip_norm %in% common_norm]
pruned <- drop.tip(tree, setdiff(tree$tip.label, keep_labels))
pruned$node.label <- NULL

# Renombrar tips a nombres EXACTOS de AnAge
map_tbl <- data.frame(
  key_norm = target_norm,
  anage_name = meta_final$especie,
  stringsAsFactors = FALSE
)
map_tbl <- map_tbl[!duplicated(map_tbl$key_norm), , drop = FALSE]

pruned_norm <- norm_match(pruned$tip.label)
new_labels <- map_tbl$anage_name[match(pruned_norm, map_tbl$key_norm)]

if (any(is.na(new_labels))) {
  stop("Fallo renombrado de tips a nombres AnAge (hay NA). Revisa inconsistencias.", call. = FALSE)
}
pruned$tip.label <- new_labels

tree_out <- paste0(opt$out_prefix, "_SpeciesTree_pruned.nwk")
write.tree(pruned, file = tree_out)
cat("[INFO] Arbol podado guardado:  ", tree_out, "\n", sep = "")

# ----------------------------------------------------------------------------
# 6) Outputs finales
# ----------------------------------------------------------------------------
meta_out <- paste0(opt$out_prefix, "_metadata.tsv")
species_out <- paste0(opt$out_prefix, "_species.txt")
orth_out <- paste0(opt$out_prefix, "_Orthogroups_counts_filtered.tsv")

write.table(meta_final, file = meta_out, sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(meta_final$especie, con = species_out)
write.table(orth_filt, file = orth_out, sep = "\t", row.names = FALSE, quote = FALSE)

cat("[INFO] Guardado metadata        : ", meta_out, "\n", sep = "")
cat("[INFO] Guardado lista especies  : ", species_out, "\n", sep = "")
cat("[INFO] Guardado OrthogroupsCount: ", orth_out, "\n", sep = "")
