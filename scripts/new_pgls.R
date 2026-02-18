#!/usr/bin/env Rscript
#
# Nombre:
#     PGLS por ortogrupo usando árbol de OrthoFinder y rasgo fenotípico numérico
#
# Versión:
#     3.0.0
#
# Autor:
#     García González Carlos
#     Pineda Martínez Pedro Daniel
#

## ============================================================
## 0) Librería local
## ============================================================
.libPaths("/home/carlosgg/R/library")

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ape)
  library(nlme)
  library(caper)
})

## ============================================================
## 1) Opciones de línea de comandos
## ============================================================
option_list <- list(
  make_option(
    c("-p", "--phenotype"), type = "character",
    help = "TSV con fenotipo/rasgo numérico por especie (mínimo: especie + rasgo)."
  ),
  make_option(
    c("--species-col"), type = "character", default = "species",
    help = "Nombre de columna con especie (nombre científico) en phenotype.tsv [default: %default]"
  ),
  make_option(
    c("--trait-col"), type = "character", default = "trait",
    help = "Nombre de columna con rasgo numérico en phenotype.tsv [default: %default]"
  ),
  make_option(
    c("-g", "--orthogroups"), type = "character",
    help = "Orthogroups.GeneCount.tsv de OrthoFinder"
  ),
  make_option(
    c("-t", "--tree"), type = "character",
    help = "Árbol de especies (Newick), p.ej. SpeciesTree_rooted.txt"
  ),
  make_option(
    c("-o", "--outdir"), type = "character",
    help = "Directorio de salida"
  ),
  make_option(
    c("-m", "--min-species"), type = "integer", default = 10,
    help = "Mínimo de especies por OG para correr PGLS [default: %default]"
  ),
  make_option(
    c("--log-transform"), action = "store_true", default = FALSE,
    help = "Usar log10(trait) ~ log10(count+1) [default: FALSE]"
  )
)

opt <- parse_args(OptionParser(option_list = option_list))

## ------------------------------------------------------------
## Validación
## ------------------------------------------------------------
required_args <- c("phenotype", "orthogroups", "tree", "outdir")
missing <- required_args[sapply(required_args, function(x) is.null(opt[[x]]))]
if (length(missing) > 0) {
  stop(
    paste0("Faltan argumentos: ", paste(missing, collapse = ", "), "\nUsa -h o --help."),
    call. = FALSE
  )
}

if (!file.exists(opt$phenotype))   stop("No se encuentra phenotype: ", opt$phenotype, call. = FALSE)
if (!file.exists(opt$orthogroups)) stop("No se encuentra Orthogroups: ", opt$orthogroups, call. = FALSE)
if (!file.exists(opt$tree))        stop("No se encuentra árbol: ", opt$tree, call. = FALSE)

if (!dir.exists(opt$outdir)) dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

cat("=============================================\n")
cat("   PGLS por ortogrupo (rasgo fenotípico)\n")
cat("=============================================\n")
cat("[INFO] Phenotype     :", opt$phenotype, "\n")
cat("[INFO] species-col   :", opt$`species-col`, "\n")
cat("[INFO] trait-col     :", opt$`trait-col`, "\n")
cat("[INFO] Orthogroups   :", opt$orthogroups, "\n")
cat("[INFO] Árbol         :", opt$tree, "\n")
cat("[INFO] Outdir        :", opt$outdir, "\n")
cat("[INFO] min-species   :", opt$`min-species`, "\n")
cat("[INFO] log-transform :", opt$`log-transform`, "\n\n")

## ============================================================
## 2) Lectura de inputs
## ============================================================
cat("[INFO] Leyendo phenotype...\n")
pheno_raw <- read.delim(
  opt$phenotype,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  stringsAsFactors = FALSE
)

if (!(opt$`species-col` %in% colnames(pheno_raw))) {
  stop("phenotype.tsv no tiene la columna species-col: ", opt$`species-col`,
       "\nColumnas: ", paste(colnames(pheno_raw), collapse = ", "),
       call. = FALSE)
}
if (!(opt$`trait-col` %in% colnames(pheno_raw))) {
  stop("phenotype.tsv no tiene la columna trait-col: ", opt$`trait-col`,
       "\nColumnas: ", paste(colnames(pheno_raw), collapse = ", "),
       call. = FALSE)
}

cat("[INFO] Leyendo Orthogroups...\n")
og <- read.delim(
  opt$orthogroups,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  stringsAsFactors = FALSE
)
if (!("Orthogroup" %in% colnames(og))) {
  stop("Orthogroups debe tener columna 'Orthogroup'.", call. = FALSE)
}

cat("[INFO] Leyendo árbol de especies...\n")
tree <- read.tree(opt$tree)
tree$tip.label <- gsub(" ", "_", tree$tip.label)
tree$node.label <- NULL

## ============================================================
## 3) Preparar fenotipo por especie (ROBUSTO)
## ============================================================
cat("[INFO] Preparando tabla de fenotipo...\n")

norm_sp <- function(x) {
  x <- as.character(x)
  x <- gsub("^\\s+|\\s+$", "", x)
  x <- gsub("\\s+", "_", x)
  x
}

pheno <- pheno_raw %>%
  dplyr::transmute(
    species = norm_sp(.data[[opt$`species-col`]]),
    trait   = suppressWarnings(as.numeric(.data[[opt$`trait-col`]]))
  ) %>%
  dplyr::filter(!is.na(species), nzchar(species), !is.na(trait))

# Si hay duplicados por especie, colapsar (median por default)
pheno <- pheno %>%
  dplyr::group_by(species) %>%
  dplyr::summarise(trait = median(trait, na.rm = TRUE), .groups = "drop")

# Columnas de especies en Orthogroups (normalizar a underscore)
og_species_raw <- colnames(og)[-1]
og_species <- norm_sp(og_species_raw)

# Renombrar Orthogroups para que TODAS las columnas sean Genus_species (underscore)
colnames(og) <- c("Orthogroup", og_species)

# Intersección Orthogroups ∩ phenotype
pheno_in_og <- pheno %>%
  dplyr::filter(species %in% og_species)

cat("[INFO] Especies en Orthogroups:", length(og_species), "\n")
cat("[INFO] Especies con rasgo (phenotype) tras limpiar:", nrow(pheno), "\n")
cat("[INFO] Intersección Orthogroups ∩ phenotype:", nrow(pheno_in_og), "especies\n\n")

if (nrow(pheno_in_og) == 0) {
  stop("No hay especies comunes entre Orthogroups y phenotype tras estandarizar.", call. = FALSE)
}

## ============================================================
## 4) Construir og_long
## ============================================================
cat("[INFO] Construyendo tabla larga og_long...\n")

# Asegurar numérico en conteos
for (cc in colnames(og)[-1]) {
  og[[cc]] <- suppressWarnings(as.numeric(og[[cc]]))
  og[[cc]][is.na(og[[cc]])] <- 0
}

og_long <- og %>%
  tidyr::pivot_longer(
    cols = -Orthogroup,
    names_to = "species",
    values_to = "count"
  ) %>%
  dplyr::left_join(pheno_in_og, by = "species") %>%
  dplyr::filter(!is.na(trait))

cat("[INFO] Filas en og_long (sin NA):", nrow(og_long), "\n")
cat("[INFO] OGs con ≥1 especie:", length(unique(og_long$Orthogroup)), "\n\n")

## ============================================================
## 5) Función PGLS por OG
## ============================================================
run_pgls_for_og <- function(og_id, tree, og_long_clean, min_species = 10, log_transform = FALSE) {

  dat <- og_long_clean %>%
    dplyr::filter(Orthogroup == og_id) %>%
    dplyr::select(species, count, trait) %>%
    dplyr::distinct()

  if (nrow(dat) < min_species) {
    stop(paste("Muy pocas especies para", og_id, "(", nrow(dat), "<", min_species, ")"))
  }

  dat$species <- gsub(" ", "_", dat$species)
  common_spp <- intersect(tree$tip.label, dat$species)

  if (length(common_spp) < min_species) {
    stop(paste("Pocas especies en común para", og_id, "(", length(common_spp), "<", min_species, ")"))
  }

  pruned_tree <- ape::drop.tip(tree, setdiff(tree$tip.label, common_spp))
  pruned_tree$node.label <- NULL

  dat2 <- dat %>%
    dplyr::filter(species %in% pruned_tree$tip.label) %>%
    dplyr::arrange(match(species, pruned_tree$tip.label)) %>%
    as.data.frame()
  rownames(dat2) <- dat2$species

  if (log_transform) {
    dat2 <- dat2 %>%
      dplyr::filter(trait > 0) %>%
      dplyr::mutate(
        log_count = log10(count + 1),
        log_trait = log10(trait)
      )
    if (nrow(dat2) < min_species) {
      stop(paste("Tras filtrar trait>0 quedan pocas especies para", og_id,
                 "(", nrow(dat2), "<", min_species, ")"))
    }
  }

  comp <- caper::comparative.data(
    phy          = pruned_tree,
    data         = dat2,
    names.col    = "species",
    vcv          = TRUE,
    warn.dropped = TRUE
  )

  if (log_transform) {
    model <- caper::pgls(log_trait ~ log_count, data = comp, lambda = "ML")
    coef_name <- "log_count"
    resp_name <- "log_trait"
  } else {
    model <- caper::pgls(trait ~ count, data = comp, lambda = "ML")
    coef_name <- "count"
    resp_name <- "trait"
  }

  summ <- summary(model)
  coef_tab <- if (!is.null(summ$coefficients)) summ$coefficients else summ$tTable

  get_col_name <- function(tab, candidates) {
    cols <- intersect(candidates, colnames(tab))
    if (length(cols) == 0) {
      stop("No se encontró ninguna de las columnas: ", paste(candidates, collapse = ", "))
    }
    cols[1]
  }

  if (!(coef_name %in% rownames(coef_tab))) {
    stop("No se encontró la fila de coeficiente ", coef_name, " en summary(pgls) para ", og_id)
  }

  beta_col <- get_col_name(coef_tab, c("Estimate", "Value"))
  se_col   <- get_col_name(coef_tab, c("Std. Error", "Std.Error"))
  t_col    <- get_col_name(coef_tab, c("t value", "t-value", "t.value"))
  p_col    <- get_col_name(coef_tab, c("Pr(>|t|)", "p-value", "pvalue", "P-value"))

  beta <- as.numeric(coef_tab[coef_name, beta_col])
  se   <- as.numeric(coef_tab[coef_name, se_col])
  tval <- as.numeric(coef_tab[coef_name, t_col])
  pval <- as.numeric(coef_tab[coef_name, p_col])

  lambda <- NA_real_
  if (!is.null(model$param)) {
    if ("lambda" %in% names(model$param)) lambda <- as.numeric(model$param[["lambda"]])
    else lambda <- as.numeric(model$param)[1]
  }

  r2     <- if (!is.null(summ$r.squared)) summ$r.squared else NA_real_
  r2_adj <- if (!is.null(summ$adj.r.squared)) summ$adj.r.squared else NA_real_

  list(
    n_species = nrow(dat2),
    coef_name = coef_name,
    resp_name = resp_name,
    beta      = beta,
    se        = se,
    tval      = tval,
    pval      = pval,
    lambda    = lambda,
    r2        = r2,
    r2_adj    = r2_adj
  )
}

## ============================================================
## 6) Loop OGs
## ============================================================
cat("[INFO] Iniciando PGLS por ortogrupo...\n")

og_ids <- sort(unique(og_long$Orthogroup))
results_list <- vector("list", length(og_ids))

get_or_na <- function(x, name, default) {
  v <- x[[name]]
  if (is.null(v) || length(v) == 0 || all(is.na(v))) default else v[1]
}

for (i in seq_along(og_ids)) {
  og_id <- og_ids[i]
  cat("[INFO]", i, "/", length(og_ids), "- OG:", og_id, "...\n")

  res <- tryCatch(
    run_pgls_for_og(
      og_id         = og_id,
      tree          = tree,
      og_long_clean = og_long,
      min_species   = opt$`min-species`,
      log_transform = opt$`log-transform`
    ),
    error = function(e) {
      cat("[WARN] Falló PGLS para", og_id, ":", conditionMessage(e), "\n")
      list()
    }
  )

  results_list[[i]] <- data.frame(
    Orthogroup = og_id,
    n_species  = get_or_na(res, "n_species", NA_integer_),
    coef_name  = get_or_na(res, "coef_name", ifelse(opt$`log-transform`, "log_count", "count")),
    resp_name  = get_or_na(res, "resp_name", ifelse(opt$`log-transform`, "log_trait", "trait")),
    beta       = get_or_na(res, "beta", NA_real_),
    se         = get_or_na(res, "se", NA_real_),
    tval       = get_or_na(res, "tval", NA_real_),
    pval       = get_or_na(res, "pval", NA_real_),
    lambda     = get_or_na(res, "lambda", NA_real_),
    r2         = get_or_na(res, "r2", NA_real_),
    r2_adj     = get_or_na(res, "r2_adj", NA_real_),
    stringsAsFactors = FALSE
  )
}

## ============================================================
## 7) Salida final
## ============================================================
cat("[INFO] Construyendo tabla final de resultados...\n")

results_df <- dplyr::bind_rows(results_list) %>%
  dplyr::mutate(
    n_species = as.integer(n_species),
    beta      = as.numeric(beta),
    se        = as.numeric(se),
    tval      = as.numeric(tval),
    pval      = as.numeric(pval),
    lambda    = as.numeric(lambda),
    r2        = as.numeric(r2),
    r2_adj    = as.numeric(r2_adj)
  )

# Interpretación genérica (no asume longevidad)
results_df <- results_df %>%
  dplyr::mutate(
    phylo_class = dplyr::case_when(
      is.na(lambda) ~ "desconocida",
      lambda >= 0.7 ~ "alta",
      lambda >= 0.3 ~ "moderada",
      TRUE          ~ "baja"
    ),
    strong_assoc = !is.na(pval) & pval < 0.05,
    direction = dplyr::case_when(
      strong_assoc & beta > 0 ~ "Más copias → mayor rasgo",
      strong_assoc & beta < 0 ~ "Más copias → menor rasgo",
      TRUE                    ~ "Sin evidencia clara de asociación"
    ),
    interpretacion = paste0(
      direction,
      "; señal filogenética ", phylo_class,
      ifelse(strong_assoc, " (asociación fuerte)", "")
    )
  )

out_file <- file.path(opt$outdir, "pgls_results_orthogroups_trait.tsv")
readr::write_tsv(results_df, out_file)

cat("[OK] Resultados guardados en:\n  ", out_file, "\n")
cat("[OK] Filas:", nrow(results_df), "\n")
cat("[OK] Informativos (pval no-NA):", sum(!is.na(results_df$pval)), "\n")
cat("\nListo.\n")
