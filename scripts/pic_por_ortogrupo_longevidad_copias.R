#!/usr/bin/env Rscript
#
# Nombre:
#     PIC por ortogrupo: contrastes filogenéticos independientes para longevidad ~ copias
#
# Versión:
#     2.3.2
#
# Autores:
#     García González Carlos
#     Pineda Martínez Pedro Daniel
#     López Ordaz Héctor Jesus
#     Samano Basilio Mario Alejandro
#
# Descripción:
#     Este script calcula contrastes filogenéticos independientes (PIC; Phylogenetic
#     Independent Contrasts) para evaluar, ortogrupo por ortogrupo, la relación entre:
#
#         copias de un ortogrupo (Orthogroup count) -> longevidad máxima (AnAge)
#
#     La idea central es remover el efecto de no-independencia entre especies
#     debido a su historia evolutiva. Para cada ortogrupo (OG), el flujo es:
#
#         1) Tomar las especies con:
#               - conteos del OG (OrthoFinder)
#               - longevidad máxima disponible (AnAge)
#               - presencia en el árbol filogenético (Newick)
#
#         2) Podar el árbol a las especies comunes (drop.tip).
#
#         3) Calcular:
#               PIC(count) y PIC(longevidad)
#
#         4) Ajustar un modelo lineal por el origen:
#               lm( PIC(longevidad) ~ PIC(count) - 1 )
#
#         5) Extraer métricas:
#               - beta_pic  -> pendiente (dirección/fuerza en espacio PIC)
#               - r2_pic    -> varianza explicada del ajuste PIC
#               - pval_pic  -> significancia cruda (sin corrección)
#               - direction -> interpretación cualitativa (positiva/negativa)
#
#     Importante:
#         - Si un OG no tiene variación suficiente en PIC(count), se marca como
#           no_informativo.
#
# Entrada:
#     -a, --anage
#         Archivo TSV de AnAge con al menos las columnas:
#             especie
#             Maximum.longevity..yrs.
#
#     -g, --orthogroups
#         Archivo Orthogroups.GeneCount.tsv de OrthoFinder:
#             Orthogroup<TAB>Especie1<TAB>Especie2<...>
#         donde cada celda es el número de genes/coplas asignados a ese OG en esa especie.
#
#     -t, --tree
#         Árbol de especies en formato Newick (ej. SpeciesTree_rooted.txt).
#
# Salida:
#     -o, --outdir
#         Directorio donde se guardará:
#             pic_results_raw.tsv
#
# Formato de salida:
#     pic_results_raw.tsv con columnas:
#         Orthogroup  -> ID del OG (p.ej. OG0001234)
#         n_species   -> especies usadas en el OG tras filtrar y podar
#         beta_pic    -> pendiente del modelo PIC
#         r2_pic      -> R2 del ajuste PIC
#         pval_pic    -> p-value crudo (NA si no informativo)
#         direction   -> "más copias -> mayor longevidad"
#                       "más copias -> menor longevidad"
#                       "no_informativo"
#
# Argumentos:
#     -a, --anage
#         TSV AnAge con: especie, Maximum.longevity..yrs.
#         Obligatorio.
#
#     -g, --orthogroups
#         Orthogroups.GeneCount.tsv de OrthoFinder.
#         Obligatorio.
#
#     -t, --tree
#         Árbol Newick con etiquetas de especies.
#         Obligatorio.
#
#     -o, --outdir
#         Directorio de salida.
#         Obligatorio.
#
#     -m, --min-species
#         Mínimo de especies por OG para correr PIC.
#         Default: 10
#
#     --log-lon
#         Si se activa, transforma la longevidad como:
#             max_lon -> log10(max_lon)
#         Esto puede estabilizar varianza y reducir colas largas.
#
# Uso:
#     # Ejecución mínima
#     Rscript pic_por_ortogrupo.R \
#       -a AnAge_filtrado.tsv \
#       -g Orthogroups.GeneCount.tsv \
#       -t SpeciesTree_rooted.txt \
#       -o pic_out
#
#     # Con mínimo más estricto y log10(longevidad)
#     Rscript pic_por_ortogrupo.R \
#       -a AnAge_filtrado.tsv \
#       -g Orthogroups.GeneCount.tsv \
#       -t SpeciesTree_rooted.txt \
#       -o pic_out \
#       -m 20 \
#       --log-lon
#
# Requisitos:
#     - R >= 3.6
#     - Paquetes: optparse, dplyr, tidyr, readr, ape
#
# Consideraciones y buenas prácticas:
#     - Consistencia de nombres:
#         * Este script estandariza nombres a Genus_species (reemplaza " " -> "_").
#         * El árbol y Orthogroups deben tener el mismo esquema.
#
#     - Interpretación:
#         * beta_pic > 0 -> más copias -> mayor longevidad (en promedio, controlando filogenia)
#         * beta_pic < 0 -> más copias -> menor longevidad
#         * pval_pic crudo
#

## ============================================================
## PIC por ortogrupo
## ============================================================

## Librería local
.libPaths("/home/carlosgg/R/library")

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ape)
})

## --------------------------
## Helpers
## --------------------------
norm_species <- function(x) {
  x <- as.character(x)
  x <- gsub("[[:space:]]+", "_", x)  # espacios -> _
  x
}

## --------------------------
## 1) Opciones CLI
## --------------------------
option_list <- list(
  make_option(c("-a", "--anage"), type = "character",
              help = "TSV AnAge con columnas: especie, Maximum.longevity..yrs."),
  make_option(c("-g", "--orthogroups"), type = "character",
              help = "Orthogroups.GeneCount.tsv"),
  make_option(c("-t", "--tree"), type = "character",
              help = "Árbol (SpeciesTree_rooted.txt)"),
  make_option(c("-o", "--outdir"), type = "character",
              help = "Directorio de salida"),
  make_option(c("-m", "--min-species"), type = "integer", default = 10,
              help = "Mínimo de especies por OG [default: %default]"),
  make_option(c("--log-lon"), action = "store_true", default = FALSE,
              help = "Usar log10(longevidad)")
)

opt <- parse_args(OptionParser(option_list = option_list))

req <- c("anage", "orthogroups", "tree", "outdir")
missing <- req[sapply(req, function(x) is.null(opt[[x]]))]
if (length(missing) > 0) {
  stop("Faltan argumentos: ", paste(missing, collapse = ", "), call. = FALSE)
}

if (!file.exists(opt$anage))       stop("No existe AnAge: ", opt$anage, call. = FALSE)
if (!file.exists(opt$orthogroups)) stop("No existe Orthogroups: ", opt$orthogroups, call. = FALSE)
if (!file.exists(opt$tree))        stop("No existe árbol: ", opt$tree, call. = FALSE)

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

cat("=============================================\n")
cat(" PIC por ortogrupo\n")
cat("=============================================\n")
cat("[INFO] AnAge       :", opt$anage, "\n")
cat("[INFO] Orthogroups :", opt$orthogroups, "\n")
cat("[INFO] Árbol       :", opt$tree, "\n")
cat("[INFO] Outdir      :", opt$outdir, "\n")
cat("[INFO] min-species :", opt$`min-species`, "\n")
cat("[INFO] log-lon     :", opt$`log-lon`, "\n\n")

## --------------------------
## 2) Lectura de datos
## --------------------------
cat("[INFO] Leyendo AnAge...\n")
anage <- read.delim(
  opt$anage,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  stringsAsFactors = FALSE
)

if (!all(c("especie", "Maximum.longevity..yrs.") %in% colnames(anage))) {
  stop("AnAge debe tener columnas: especie, Maximum.longevity..yrs.", call. = FALSE)
}

## estandarizar especies (AnAge)
anage$especie <- norm_species(anage$especie)

cat("[INFO] Leyendo Orthogroups...\n")
og <- read.delim(
  opt$orthogroups,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  stringsAsFactors = FALSE
)

if (!"Orthogroup" %in% colnames(og)) {
  stop("Orthogroups debe tener columna 'Orthogroup'.", call. = FALSE)
}

## estandarizar especies (Orthogroups headers) al MISMO esquema
colnames(og) <- c("Orthogroup", norm_species(colnames(og)[-1]))

## asegurar tipo numérico
for (cc in colnames(og)[-1]) {
  og[[cc]] <- suppressWarnings(as.numeric(og[[cc]]))
  og[[cc]][is.na(og[[cc]])] <- 0
}

cat("[INFO] Leyendo árbol...\n")
tree <- read.tree(opt$tree)
tree$tip.label <- norm_species(tree$tip.label)
tree$node.label <- NULL

## --------------------------
## 3) Longevidad
## --------------------------
longev <- anage %>%
  select(especie, max_lon = `Maximum.longevity..yrs.`) %>%
  filter(!is.na(max_lon))

if (opt$`log-lon`) {
  ## seguridad: log10 solo si > 0
  longev <- longev %>% filter(max_lon > 0)
  longev$max_lon <- log10(longev$max_lon)
}

## --------------------------
## DEBUG: intersección real
## --------------------------
cat("[DEBUG] Especies AnAge (longev):", length(unique(longev$especie)), "\n")
cat("[DEBUG] Especies Orthogroups (cols):", length(colnames(og)) - 1, "\n")
cat("[DEBUG] Especies árbol (tips):", length(tree$tip.label), "\n")
cat("[DEBUG] Intersección (OG vs AnAge):",
    length(intersect(colnames(og)[-1], longev$especie)), "\n")
cat("[DEBUG] Intersección (OG vs árbol):",
    length(intersect(colnames(og)[-1], tree$tip.label)), "\n")
cat("[DEBUG] Intersección (AnAge vs árbol):",
    length(intersect(longev$especie, tree$tip.label)), "\n\n")

## --------------------------
## 4) Orthogroups en formato largo
## --------------------------
cat("[INFO] Construyendo og_long...\n")

og_long <- og %>%
  pivot_longer(
    cols = -Orthogroup,
    names_to = "especie",
    values_to = "count"
  ) %>%
  mutate(especie = norm_species(especie)) %>%
  mutate(count = as.numeric(count)) %>%
  left_join(longev, by = "especie") %>%
  filter(!is.na(max_lon))

cat("[INFO] Filas og_long:", nrow(og_long), "\n")
cat("[INFO] OGs únicos:", length(unique(og_long$Orthogroup)), "\n\n")

## --------------------------
## 5) Función PIC por OG
## --------------------------
run_pic_for_og <- function(og_id, tree, og_long, min_species) {

  dat <- og_long %>%
    filter(Orthogroup == og_id) %>%
    select(especie, count, max_lon) %>%
    distinct()

  ## filtro mínimo de especies (antes de podar)
  if (nrow(dat) < min_species) return(NULL)

  ## intersección con el árbol
  spp <- intersect(tree$tip.label, dat$especie)
  if (length(spp) < min_species) return(NULL)

  ## podar árbol a especies comunes
  tr <- drop.tip(tree, setdiff(tree$tip.label, spp))

  dat2 <- dat %>%
    filter(especie %in% tr$tip.label) %>%
    arrange(match(especie, tr$tip.label))

  ## calcular PIC
  pic_count <- tryCatch(pic(dat2$count, tr), error = function(e) NULL)
  pic_lon   <- tryCatch(pic(dat2$max_lon, tr), error = function(e) NULL)

  ## si falla, o si no hay variación útil == no informativo
  if (is.null(pic_count) || is.null(pic_lon) ||
      length(unique(pic_count)) <= 1 ||
      all(is.na(pic_count)) || all(is.na(pic_lon))) {
    return(data.frame(
      Orthogroup = og_id,
      n_species  = nrow(dat2),
      beta_pic   = NA_real_,
      r2_pic     = NA_real_,
      pval_pic   = NA_real_,
      direction  = "no_informativo",
      stringsAsFactors = FALSE
    ))
  }

  ## regresión por el origen
  fit <- lm(pic_lon ~ pic_count - 1)
  s   <- summary(fit)

  beta <- as.numeric(coef(fit)[1])
  r2   <- as.numeric(s$r.squared)

  pval <- NA_real_
  if (!is.null(s$coefficients) && nrow(s$coefficients) >= 1 && ncol(s$coefficients) >= 4) {
    pval <- as.numeric(s$coefficients[1, 4])
  }

  direction <- ifelse(
    is.na(beta), "no_informativo",
    ifelse(beta > 0,
           "más copias -> mayor longevidad",
           "más copias -> menor longevidad")
  )

  data.frame(
    Orthogroup = og_id,
    n_species  = nrow(dat2),
    beta_pic   = beta,
    r2_pic     = r2,
    pval_pic   = pval,
    direction  = direction,
    stringsAsFactors = FALSE
  )
}

## --------------------------
## 6) Loop PIC
## --------------------------
cat("[INFO] Ejecutando PIC por ortogrupo...\n")

og_ids <- sort(unique(og_long$Orthogroup))

if (length(og_ids) == 0) {
  cat("[WARN] og_long está vacío. Revisa intersecciones en [DEBUG].\n")
  pic_df <- data.frame(
    Orthogroup = character(),
    n_species  = integer(),
    beta_pic   = numeric(),
    r2_pic     = numeric(),
    pval_pic   = numeric(),
    direction  = character(),
    stringsAsFactors = FALSE
  )
} else {

  res_list <- vector("list", length(og_ids))

  for (i in seq_along(og_ids)) {
    og_id <- og_ids[i]
    cat("[INFO]", i, "/", length(og_ids), og_id, "\n")

    res_list[[i]] <- tryCatch(
      run_pic_for_og(og_id, tree, og_long, opt$`min-species`),
      error = function(e) {
        cat("[WARN] Falló", og_id, ":", conditionMessage(e), "\n")
        NULL
      }
    )
  }

  pic_df <- bind_rows(res_list)
}

## --------------------------
## 7) Guardar salida
## --------------------------
out_file <- file.path(opt$outdir, "pic_results_raw.tsv")
write_tsv(pic_df, out_file)

cat("\n[OK] Resultados PIC guardados en:\n  ", out_file, "\n")
cat("[OK] Filas:", nrow(pic_df), "\n")
cat("[OK] Informativos:",
    if ("pval_pic" %in% colnames(pic_df)) sum(!is.na(pic_df$pval_pic)) else 0,
    "\n")
cat("\nListo.\n")
