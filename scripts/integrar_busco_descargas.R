#!/usr/bin/env Rscript
#
# Nombre:
#     Integración de resultados BUSCO con metadatos de descargas
#
# Versión:
#     1.4.2
#
# Autores:
#     García González Carlos
#     Pineda Martínez Pedro Daniel
#
# Descripción:
#     Integra metadatos de descargas (etiqueta_especie<TAB>url) con resultados BUSCO
#     (short_summary.*.json). Une primero por accession y, si no hay match, por especie.
#

# ============================================================
# Configuración de librerías
# ============================================================

# Usa tu librería personal
.libPaths("/home/carlosgg/R/library")

suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(dplyr)
  library(stringr)
  library(purrr)
  library(tibble)
  library(tidyr)
  library(jsonlite)
})

# ============================================================
# Definir y parsear argumentos
# ============================================================

option_list <- list(
  make_option(
    c("-i", "--input"),
    type = "character",
    help = "Archivo de enlaces (TSV sin encabezado): etiqueta_especie<TAB>url"
  ),
  make_option(
    c("-b", "--busco_dir"),
    type = "character",
    default = "busco_resultados",
    help = "Directorio con resultados BUSCO (short_summary.*.json). [default: %default]"
  ),
  make_option(
    c("-t", "--tipo"),
    type = "character",
    default = "cds",
    help = "Tipo de dato descargado: cds, proteoma, genoma, etc. [default: %default]"
  ),
  make_option(
    c("-o", "--output"),
    type = "character",
    default = "tabla_busco_descargas.tsv",
    help = "Nombre del archivo de salida TSV. [default: %default]"
  ),
  make_option(
    c("-L", "--list-output"),
    type = "character",
    default = "especies_pasan_80.txt",
    help = "Archivo con especies que pasan el 80% C (una por línea). [default: %default]"
  )
)

opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$input)) {
  stop("Debes especificar --input con el archivo etiqueta_especie<TAB>url.", call. = FALSE)
}

# ============================================================
# Leer archivo de enlaces
# ============================================================

message("[INFO] Leyendo archivo de enlaces: ", opt$input)

enlaces_df <- read_tsv(
  opt$input,
  col_names = c("especie", "url"),
  show_col_types = FALSE
) %>%
  mutate(
    especie = str_trim(especie),
    url     = str_trim(url)
  ) %>%
  filter(especie != "", url != "")

message("[INFO] Número de filas leídas: ", nrow(enlaces_df))

# ============================================================
# Construir metadatos a partir de la URL (ACCESSION y nombre .fna)
# ============================================================

# Regex robusta
acc_pat <- "GC[AF]_[0-9]+(?:\\.[0-9]+)?"

meta_df <- enlaces_df %>%
  mutate(
    accession = str_extract(url, acc_pat),
    accession_core = str_remove(accession, "\\.[0-9]+$"),
    especie_clean = str_replace_all(especie, " ", "_"),
    archivo_descarga = if_else(
      !is.na(accession),
      paste0(especie_clean, "_", accession, ".fna"),
      paste0(especie_clean, ".fna")
    ),
    tipo = opt$tipo
  )

# ============================================================
# Función para parsear un short_summary JSON de BUSCO
# ============================================================

parse_busco_json <- function(path) {
  j <- jsonlite::fromJSON(path)
  res <- j$results
  if (is.null(res)) res <- j

  rn <- names(res)

  as_num <- function(x) suppressWarnings(as.numeric(x))

  C_pct <- NA_real_
  C_num <- NA_real_

  # ---- BUSCO v5 (algunos JSON usan C / C%) ----
  if ("C" %in% rn) C_num <- as_num(res[["C"]])
  if ("C%" %in% rn) C_pct <- as_num(res[["C%"]])

  if (is.na(C_pct)) {
    if ("Complete percentage" %in% rn) {
      C_pct <- as_num(res[["Complete percentage"]])
    } else if ("Complete.percentage" %in% rn) {
      C_pct <- as_num(res[["Complete.percentage"]])
    } else if ("Complete (%)" %in% rn) {
      C_pct <- as_num(res[["Complete (%)"]])
    } else {
      idx_pct <- which(str_detect(rn, "Complete") & (str_detect(rn, "%") | str_detect(rn, "percent")))
      if (length(idx_pct) > 0) C_pct <- as_num(res[[rn[idx_pct[1]]]])
    }
  }

  if (is.na(C_num)) {
    if ("Complete BUSCOs" %in% rn) {
      C_num <- as_num(res[["Complete BUSCOs"]])
    } else if ("Complete.BUSCOs" %in% rn) {
      C_num <- as_num(res[["Complete.BUSCOs"]])
    } else if ("Complete" %in% rn) {
      C_num <- as_num(res[["Complete"]])
    } else if (all(c("Complete and single-copy", "Complete and duplicated") %in% rn)) {
      C_num <- as_num(res[["Complete and single-copy"]]) + as_num(res[["Complete and duplicated"]])
    } else {
      idx_num <- which(str_detect(rn, "Complete") & !str_detect(rn, "%"))
      if (length(idx_num) > 0) C_num <- as_num(res[[rn[idx_num[1]]]])
    }
  }

  busco_version <- NA_character_
  if (!is.null(j$versions$busco)) {
    busco_version <- as.character(j$versions$busco)
  } else if (!is.null(j$busco_version)) {
    busco_version <- as.character(j$busco_version)
  }

  tibble(
    C_num = C_num,
    C_pct = C_pct,
    busco_version = busco_version
  )
}

# ============================================================
# Buscar y parsear summaries de BUSCO
# ============================================================

message("[INFO] Buscando summaries JSON en: ", opt$busco_dir)

summary_files <- list.files(
  opt$busco_dir,
  pattern = "^short_summary.*\\.json$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(summary_files) == 0) {
  stop(
    "[ERROR] No se encontraron archivos short_summary.*.json en ",
    opt$busco_dir,
    call. = FALSE
  )
}

busco_df <- tibble(
  file = summary_files,
  base = basename(summary_files)
) %>%
  mutate(
    nombre_busco_raw = str_match(
      base,
      "^short_summary\\.[^.]+\\.[^.]+\\.(.+)_busco\\.json$"
    )[, 2],

    accession_busco = str_extract(nombre_busco_raw, acc_pat),
    accession_core_busco = str_remove(accession_busco, "\\.[0-9]+$"),

    especie_busco = if_else(
      !is.na(accession_busco),
      str_replace(nombre_busco_raw, paste0("_", accession_busco, "$"), ""),
      nombre_busco_raw
    ),
    especie_busco_clean = str_replace_all(especie_busco, " ", "_")
  ) %>%
  mutate(parsed = map(file, parse_busco_json)) %>%
  unnest(parsed)

message("[INFO] Registros BUSCO parseados: ", nrow(busco_df))
message("[INFO] Columnas de busco_df: ", paste(names(busco_df), collapse = ", "))

# ============================================================
# Integrar metadatos de descargas con resultados BUSCO
#   Estrategia:
#     1) Unir por accession_core (robusto con/sin versión).
#     2) Para filas sin match, rellenar usando especie_clean.
# ============================================================

# 1) Join principal por ACCESSION
tabla_acc <- meta_df %>%
  left_join(busco_df, by = c("accession_core" = "accession_core_busco"))

# 2) Información de BUSCO agregada por especie
busco_by_sp <- busco_df %>%
  select(especie_busco_clean, C_num, C_pct, busco_version) %>%
  distinct()

# 3) Join adicional por especie_clean
tabla_final <- tabla_acc %>%
  left_join(
    busco_by_sp,
    by = c("especie_clean" = "especie_busco_clean"),
    suffix = c("", "_sp")
  ) %>%
  mutate(
    C_num = if_else(is.na(C_num) & !is.na(C_num_sp), C_num_sp, C_num),
    C_pct = if_else(is.na(C_pct) & !is.na(C_pct_sp), C_pct_sp, C_pct),
    busco_version = if_else(
      is.na(busco_version) & !is.na(busco_version_sp),
      busco_version_sp,
      busco_version
    ),
    pasa_80 = !is.na(C_pct) & C_pct >= 80
  ) %>%
  select(
    especie,
    url,
    archivo_descarga,
    tipo,
    C_num,
    C_pct,
    pasa_80,
    busco_version
  )

# ============================================================
# Guardar tabla integrada
# ============================================================

message("[INFO] Escribiendo tabla a: ", opt$output)
write_tsv(tabla_final, opt$output)

# ============================================================
# Guardar lista de especies que pasan 80% C
# ============================================================

especies_pasan <- tabla_final %>%
  filter(pasa_80) %>%
  pull(especie) %>%
  unique()

if (is.null(opt$list_output) || is.na(opt$list_output) || opt$list_output == "") {
  opt$list_output <- "especies_pasan_80.txt"
}

message("[INFO] Especies que pasan 80% C: ", length(especies_pasan))
message("[INFO] Escribiendo lista a: ", opt$list_output)

if (length(especies_pasan) == 0) {
  write_lines(character(), opt$list_output)
} else {
  write_lines(especies_pasan, opt$list_output)
}

message("[OK] Tabla generada con ", nrow(tabla_final), " filas.")
