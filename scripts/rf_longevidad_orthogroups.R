#!/usr/bin/env Rscript
#
# Nombre:
#     Random Forest de longevidad vs. copias de ortogrupos
#
# Versión:
#     1.3.2
#
# Autor:
#     García González Carlos
#     Pineda Martínez Pedro daniel
#
# Descripción general:
#     Este script ajusta un modelo de Random Forest para estudiar la relación entre
#     la longevidad máxima de distintas especies y el número de copias génicas por
#     ortogrupo (OG), utilizando como entrada:
#
#         1) Una tabla de AnAge filtrada con la longevidad máxima por especie.
#         2) La matriz Orthogroups.GeneCount.tsv generada por OrthoFinder.
#
#     Flujo general:
#
#         1. Lectura y validación de:
#              - Tabla de AnAge (especie + Maximum.longevity..yrs.).
#              - Orthogroups.GeneCount.tsv (columna 'Orthogroup' + columnas de especies).
#
#         2. Normalización de nombres de especies:
#              - Convierte "Genus species" a "Genus_species" para hacerlos
#                compatibles con las columnas de Orthogroups.
#
#         3. Construcción de la matriz especie × OG:
#              - Reorganiza Orthogroups.GeneCount.tsv a formato ancho, donde
#                cada fila es una especie y cada columna un ortogrupo, con el
#                número de copias (sumadas por si hubiera duplicados).
#
#         4. Integración con longevidad:
#              - Une la matriz especie × OG con la longevidad máxima de AnAge.
#              - Filtra especies sin longevidad disponible.
#
#         5. Preparación de X (features) e y (respuesta):
#              - X: columnas de conteos de ortogrupos.
#              - y: longevidad máxima o log10(longevidad), si se usa --log-lon.
#              - Elimina OGs sin variación (columnas con un solo valor).
#
#         6. Entrenamiento de Random Forest:
#              - Ajusta un modelo randomForest::randomForest con ntree árboles,
#                usando la longevidad como respuesta.
#              - Reporta la pseudo-R² (%Var explicada) del modelo.
#
#         7. Importancia de variables:
#              - Calcula la importancia de cada OG usando el %IncMSE.
#              - Define un umbral basado en el cuartil 0.75 (Q3) de IncMSE para
#                clasificar OGs como “importantes” o “no_importantes”.
#
#         8. Dirección del efecto vía dependencia parcial numérica:
#              - Para los OGs marcados como importantes (y hasta un máximo de
#                --top-k-pd), estima una curva de dependencia parcial numérica:
#                   * Fija el valor del OG en un grid de valores.
#                   * Predice la respuesta y promedia sobre las demás variables.
#                   * Calcula la pendiente media de la curva.
#              - Clasifica la dirección cualitativa del efecto:
#                   * "más copias → mayor longevidad"
#                   * "más copias → menor longevidad"
#                   * "sin efecto aparente"
#
#         9. Salidas:
#              - rf_pd_direction.tsv:
#                    Ortogroup, pendiente media (mean_pd_slope), dirección.
#              - rf_variable_importance.tsv:
#                    Ortogroup, IncMSE, flags de importancia, dirección y pendiente
#                    (para OGs importantes).
#
#     En alineación con los principios FAIR:
#         - Findable:
#             * Las tablas de salida tienen nombres descriptivos y se escriben
#               en un directorio de salida explícito (--outdir).
#         - Accessible:
#             * Todas las salidas se generan en formato TSV (texto plano),
#               fácilmente interoperable y legible por múltiples herramientas.
#         - Interoperable:
#             * La estructura de columnas (Orthogroup, IncMSE, importante,
#               importancia_clase, mean_pd_slope, direction) se diseña para
#               integrarse con pipelines de análisis estadístico y bioinformático.
#         - Reusable:
#             * El uso de argumentos explícitos (--log-lon, --ntree, --top-k-pd)
#               permite replicar o extender el análisis en otros conjuntos de datos.
#
# Argumentos:
#     -a, --anage
#         Ruta al TSV de AnAge filtrado. Debe contener:
#             - 'especie'
#             - 'Maximum.longevity..yrs.'
#
#     -g, --orthogroups
#         Ruta al archivo 'Orthogroups.GeneCount.tsv' de OrthoFinder.
#         Debe contener la columna 'Orthogroup' y una columna por especie.
#
#     -o, --outdir
#         Directorio de salida para escribir:
#             - rf_pd_direction.tsv
#             - rf_variable_importance.tsv
#
#     --log-lon
#         Si se incluye, se usa log10(longevidad) como respuesta del modelo.
#
#     --ntree
#         Número de árboles en el Random Forest. [default: 1000]
#
#     --top-k-pd
#         Número máximo de ortogrupos (OGs) importantes para los que se calcula
#         la dirección vía dependencia parcial numérica. [default: 200]
#
# Uso:
#     Rscript rf_longevidad_orthogroups.R \
#         -a AnAge_filtrado.tsv \
#         -g Orthogroups.GeneCount.tsv \
#         -o resultados_rf \
#         --log-lon \
#         --ntree 1000 \
#         --top-k-pd 200
#

## Usa tu librería local
.libPaths("/home/carlosgg/R/library")

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(randomForest)
})

## ============================================================
## Helpers
## ============================================================
norm_species <- function(x) {
  x <- as.character(x)
  x <- gsub("[[:space:]]+", "_", x)  # espacios -> _
  x
}

## ============================================================
## 1) Opciones de línea de comando
## ============================================================

option_list <- list(
  make_option(
    c("-a", "--anage"),
    type = "character",
    help = "TSV de AnAge filtrado con columnas 'especie' y 'Maximum.longevity..yrs.'"
  ),
  make_option(
    c("-g", "--orthogroups"),
    type = "character",
    help = "Orthogroups.GeneCount.tsv de OrthoFinder"
  ),
  make_option(
    c("-o", "--outdir"),
    type = "character",
    help = "Directorio de salida"
  ),
  make_option(
    c("--log-lon"),
    action = "store_true",
    default = FALSE,
    help = "Usar log10(longevidad) como respuesta (default: FALSE)"
  ),
  make_option(
    c("--ntree"),
    type = "integer",
    default = 1000,
    help = "Número de árboles en el Random Forest [default: %default]"
  ),
  make_option(
    c("--top-k-pd"),
    type = "integer",
    default = 200,
    help = "Número máximo de OGs para los que se calcula la dirección (PD) [default: %default]"
  )
)

opt <- parse_args(OptionParser(option_list = option_list))

## Comprobación de argumentos obligatorios
required_args <- c("anage", "orthogroups", "outdir")
missing <- required_args[sapply(required_args, function(x) is.null(opt[[x]]))]
if (length(missing) > 0) {
  stop(
    paste0(
      "Faltan argumentos: ",
      paste(missing, collapse = ", "),
      "\nUsa -h o --help."
    ),
    call. = FALSE
  )
}

## Comprobación de existencia de archivos / directorio
if (!file.exists(opt$anage)) {
  stop("No se encuentra AnAge: ", opt$anage)
}
if (!file.exists(opt$orthogroups)) {
  stop("No se encuentra Orthogroups: ", opt$orthogroups)
}
if (!dir.exists(opt$outdir)) {
  dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
}

cat("=============================================\n")
cat("   Random Forest: longevidad ~ copias OG\n")
cat("=============================================\n")
cat("[INFO] AnAge       :", opt$anage, "\n")
cat("[INFO] Orthogroups :", opt$orthogroups, "\n")
cat("[INFO] Outdir      :", opt$outdir, "\n")
cat("[INFO] log-lon     :", opt$`log-lon`, "\n")
cat("[INFO] ntree       :", opt$ntree, "\n")
cat("[INFO] top-k-pd    :", opt$`top-k-pd`, "\n\n")

## ============================================================
## 2) Lectura de datos
## ============================================================

cat("[INFO] Leyendo AnAge...\n")
anage <- read.delim(
  opt$anage,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  stringsAsFactors = FALSE
)

needed_cols_anage <- c("especie", "Maximum.longevity..yrs.")
if (!all(needed_cols_anage %in% colnames(anage))) {
  stop("AnAge debe tener columnas: ", paste(needed_cols_anage, collapse = ", "))
}

cat("[INFO] Leyendo Orthogroups...\n")
og <- read.delim(
  opt$orthogroups,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  stringsAsFactors = FALSE
)
if (!"Orthogroup" %in% colnames(og)) {
  stop("Orthogroups.GeneCount.tsv debe tener columna 'Orthogroup'.")
}

## --- NORMALIZACIÓN CLAVE: especies en Orthogroups (encabezados) ---
colnames(og) <- c("Orthogroup", norm_species(colnames(og)[-1]))

## asegurar conteos numéricos (por si vienen como strings)
for (cc in colnames(og)[-1]) {
  og[[cc]] <- suppressWarnings(as.numeric(og[[cc]]))
  og[[cc]][is.na(og[[cc]])] <- 0
}

## ============================================================
## 3) Preparar longevidad por especie
## ============================================================

cat("[INFO] Preparando tabla de longevidad...\n")

## Las columnas de ortogrupos (excepto la primera) corresponden a especies
bird_species <- colnames(og)[-1]

## Estandarizar nombres de especie (espacio → guion bajo)
anage2 <- anage %>%
  mutate(especie_std = norm_species(especie))

## Filtrar especies presentes tanto en Orthogroups como en AnAge
longev_aves <- anage2 %>%
  filter(especie_std %in% bird_species) %>%
  select(
    especie = especie_std,
    max_lon = `Maximum.longevity..yrs.`
  ) %>%
  filter(!is.na(max_lon))

cat("[INFO] Especies con longevidad disponible:", nrow(longev_aves), "\n")

## DEBUG: si no hay match, parar aquí con mensaje útil
if (nrow(longev_aves) == 0) {
  stop(
    "No hay especies comunes entre Orthogroups y AnAge.\n",
    "Revisa normalización (espacios vs _), o que AnAge sí contenga tus especies."
  )
}

cat("[DEBUG] Especies Orthogroups (cols):", length(bird_species), "\n")
cat("[DEBUG] Ejemplo Orthogroups:", paste(head(bird_species, 5), collapse = ", "), "\n")
cat("[DEBUG] Ejemplo AnAge match:", paste(head(longev_aves$especie, 5), collapse = ", "), "\n\n")

## ============================================================
## 4) Construir matriz especie × OG
## ============================================================

cat("[INFO] Construyendo matriz especie × OG...\n")

## species_og: una fila por especie, una columna por OG
species_og <- og %>%
  tidyr::pivot_longer(
    cols = -Orthogroup,
    names_to = "especie",
    values_to = "count"
  ) %>%
  mutate(especie = norm_species(especie)) %>%
  group_by(especie, Orthogroup) %>%
  summarise(count = sum(as.numeric(count), na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(
    names_from  = Orthogroup,
    values_from = count,
    values_fill = 0
  )

cat(
  "[INFO] Dimensiones especie_og:",
  nrow(species_og), "especies x",
  ncol(species_og) - 1, "OGs\n"
)

## ============================================================
## 5) Unir con longevidad
## ============================================================

cat("[INFO] Combinando matriz con longevidad...\n")

dat <- species_og %>%
  left_join(longev_aves, by = "especie") %>%
  filter(!is.na(max_lon))

cat("[INFO] Especies finales en el modelo:", nrow(dat), "\n")

if (nrow(dat) < 20) {
  warning("[WARN] Muy pocas especies en el modelo (<20); resultados serán débiles.")
}

## ============================================================
## 6) Preparar X (features) e y (respuesta)
## ============================================================

og_cols <- setdiff(colnames(dat), c("especie", "max_lon"))
X <- as.data.frame(dat[, og_cols, drop = FALSE])

## Mantener solo OGs con varianza > 0
keep <- apply(X, 2, function(v) length(unique(v)) > 1)
X <- X[, keep, drop = FALSE]
cat("[INFO] OGs con varianza > 0:", ncol(X), "\n")

if (ncol(X) == 0) {
  stop("Tras filtrar OGs sin variación, no quedan features. Revisa tus datos/filtrado.")
}

## Variable respuesta (longevidad cruda o log10)
y <- if (opt$`log-lon`) log10(dat$max_lon) else dat$max_lon

## Seguridad: si log-lon, max_lon debe ser >0
if (opt$`log-lon` && any(!is.finite(y))) {
  stop("Hay valores no válidos al aplicar log10(max_lon). Asegura max_lon > 0 y no NA.")
}

## ============================================================
## 7) Entrenar Random Forest
## ============================================================

set.seed(123)
cat("[INFO] Entrenando Random Forest...\n")
rf <- randomForest(
  x          = X,
  y          = y,
  ntree      = opt$ntree,
  importance = TRUE
)

cat("[INFO] Modelo entrenado.\n")
cat("[INFO] %Var explicada (pseudo-R2 RF):", rf$rsq[opt$ntree], "\n")

## ============================================================
## 8) Importancia de variables (+ flag 'importante')
## ============================================================

## importance(..., type = 1): %IncMSE, medida de importancia
imp <- importance(rf, type = 1)

var_imp <- data.frame(
  Orthogroup = rownames(imp),
  IncMSE     = imp[, 1],
  row.names  = NULL
) %>%
  arrange(desc(IncMSE))

## Umbral (Q3) para marcar OGs importantes
thr <- stats::quantile(var_imp$IncMSE, 0.75, na.rm = TRUE)
cat("[INFO] Umbral de importancia (Q3 IncMSE):", thr, "\n")

var_imp <- var_imp %>%
  mutate(
    importante        = IncMSE >= thr,
    importancia_clase = ifelse(importante, "importante", "no_importante")
  )

## ============================================================
## 9) Dirección del efecto vía dependencia parcial numérica
##    (solo para OGs más importantes)
## ============================================================

cat("[INFO] Calculando dirección del efecto (PD numérico)...\n")

## Seleccionar OGs importantes, limitando a top-k-pd
ogs_pd <- var_imp %>%
  filter(importante) %>%
  arrange(desc(IncMSE)) %>%
  slice_head(n = opt$`top-k-pd`) %>%
  pull(Orthogroup)

cat("[INFO] OGs para PD:", length(ogs_pd), "\n")

pd_results <- vector("list", length(ogs_pd))

for (i in seq_along(ogs_pd)) {
  og_id <- ogs_pd[i]
  cat("   [PD]", i, "/", length(ogs_pd), "-", og_id, "...\n")

  x_vec <- X[[og_id]]

  ## Definir grid de valores:
  uniq_vals <- sort(unique(x_vec))
  if (length(uniq_vals) > 15) {
    grid <- unique(stats::quantile(uniq_vals, probs = seq(0, 1, length.out = 15), na.rm = TRUE))
  } else {
    grid <- uniq_vals
  }

  pd_y <- numeric(length(grid))

  ## Para cada valor en el grid, fijar el OG y promediar la predicción del RF
  for (j in seq_along(grid)) {
    X_tmp <- X
    X_tmp[[og_id]] <- grid[j]
    preds <- predict(rf, newdata = X_tmp)
    pd_y[j] <- mean(preds)
  }

  ## Pendiente media de la curva PD
  if (length(grid) > 1) {
    slopes <- diff(pd_y) / diff(grid)
    mean_slope <- mean(slopes)
  } else {
    mean_slope <- 0
  }

  ## Clasificar la dirección del efecto (usando un epsilon para evitar ruido)
  eps <- 1e-6
  if (mean_slope > eps) {
    direction <- "más copias → mayor longevidad"
  } else if (mean_slope < -eps) {
    direction <- "más copias → menor longevidad"
  } else {
    direction <- "sin efecto aparente"
  }

  pd_results[[i]] <- data.frame(
    Orthogroup    = og_id,
    mean_pd_slope = mean_slope,
    direction     = direction,
    stringsAsFactors = FALSE
  )
}

pd_df <- dplyr::bind_rows(pd_results)

## Guardar tabla de PD solo para OGs importantes
out_pd <- file.path(opt$outdir, "rf_pd_direction.tsv")
readr::write_tsv(pd_df, out_pd)
cat("[OK] Dirección (PD) guardada en:\n  ", out_pd, "\n")

## ============================================================
## 10) Construir tabla de resultados final
## ============================================================

results_df <- var_imp %>%
  left_join(pd_df, by = "Orthogroup")

out_imp <- file.path(opt$outdir, "rf_variable_importance.tsv")
readr::write_tsv(results_df, out_imp)

cat("[OK] Tabla final RF guardada en:\n  ", out_imp, "\n")
cat("[OK] Columnas:\n")
print(colnames(results_df))
cat("\nListo.\n")
