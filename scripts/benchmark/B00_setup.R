# paralog benchmark: settings and helpers (plan: scripts/benchmark/PLAN.md)
suppressPackageStartupMessages({
  library(data.table)
  library(glmnet)
  library(sandwich)
  library(lmtest)
})
Sys.setlocale("LC_COLLATE", "C")

bcfg <- list(
  release = "DepMap Public 26Q3",
  raw_dir = Sys.getenv("BENCH_RAW_DIR", "data/raw"),
  paralog_file = "data/external/ens111_paralog_pairs.csv.gz",
  out_dir = Sys.getenv("BENCH_OUT_DIR", "results/paralog_benchmark"),
  min_identity = 0.20,
  min_status1 = as.integer(Sys.getenv("BENCH_MIN1", "10")),
  min_status2 = as.integer(Sys.getenv("BENCH_MIN2", "10")),
  n_controls_per_A = 5L,
  seed = 20261201L,
  cv_repeats = 3L,
  cv_outer = 5L,
  cv_inner = 5L,
  nlambda = 40L,
  pair_boot = 500L,
  meta_boot = 2000L,
  equivalence_margin = 0.005,
  n_cores = as.integer(Sys.getenv("BENCH_CORES", "2")),
  pair_limit = as.integer(Sys.getenv("BENCH_PAIR_LIMIT", "0"))
)
bcfg$table_dir <- file.path(bcfg$out_dir, "tables")
bcfg$figure_dir <- file.path(bcfg$out_dir, "figures")
bcfg$cache_dir <- file.path(bcfg$out_dir, "cache")
for (p in c(bcfg$table_dir, bcfg$figure_dir, bcfg$cache_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

bsave <- function(x, name) fwrite(as.data.table(x), file.path(bcfg$table_dir, name))

braw <- function(names) {
  for (nm in names) for (ext in c("", ".gz")) {
    p <- file.path(bcfg$raw_dir, paste0(nm, ext))
    if (file.exists(p)) return(p)
  }
  stop("DepMap file not found: ", paste(names, collapse = " OR "))
}

# read a ModelID x gene matrix; columns renamed to Entrez IDs
read_entrez_matrix <- function(path, keep_entrez = NULL) {
  headers <- names(fread(path, nrows = 0L, check.names = FALSE))
  id <- intersect(c("ModelID", "DepMap_ID"), headers)
  id <- if (length(id)) id[1] else headers[1]
  default <- intersect("IsDefaultEntryForModel", headers)
  entrez <- suppressWarnings(as.integer(sub(".*\\((\\d+)\\)$", "\\1", headers)))
  gene_idx <- which(!is.na(entrez) & grepl("\\(\\d+\\)$", headers))
  if (!is.null(keep_entrez)) gene_idx <- gene_idx[entrez[gene_idx] %in% keep_entrez]
  sel <- unique(c(id, default, headers[gene_idx]))
  d <- fread(path, select = sel, check.names = FALSE, showProgress = FALSE)
  if (length(default)) {
    d <- d[tolower(trimws(as.character(get(default)))) == "yes"]
    d[, (default) := NULL]
  }
  ids <- d[[id]]
  if (anyDuplicated(ids)) stop("Duplicate ModelID in ", basename(path))
  d[, (id) := NULL]
  m <- as.matrix(d)
  storage.mode(m) <- "double"
  rownames(m) <- ids
  e <- as.integer(sub(".*\\((\\d+)\\)$", "\\1", colnames(m)))
  sym <- sub(" \\(\\d+\\)$", "", colnames(m))
  keep <- !duplicated(e)
  if (any(!keep)) warning(basename(path), ": ", sum(!keep), " duplicated Entrez columns dropped")
  m <- m[, keep, drop = FALSE]
  colnames(m) <- as.character(e[keep])
  attr(m, "symbol") <- setNames(sym[keep], colnames(m))
  m
}

# patient-grouped folds stratified by the patient's highest status (same as step 12)
patient_folds <- function(status, patient, k, seed) {
  patient <- as.character(patient)
  bad <- is.na(patient) | trimws(patient) == ""
  patient[bad] <- paste0("missing_patient_", which(bad))
  bp <- data.table(patient = patient, status = as.integer(status))[
    , .(stratum = max(status), n_lines = .N), by = patient]
  if (nrow(bp) < k) stop("Not enough patients for CV")
  set.seed(seed)
  assigned <- integer(nrow(bp)); load_total <- numeric(k)
  for (s in sort(unique(bp$stratum))) {
    ix <- which(bp$stratum == s)
    ix <- ix[sample.int(length(ix), length(ix))]
    load_status <- numeric(k)
    for (j in ix) {
      choices <- which(load_status == min(load_status))
      target <- choices[which.min(load_total[choices])]
      assigned[j] <- target
      load_status[target] <- load_status[target] + bp$n_lines[j]
      load_total[target] <- load_total[target] + bp$n_lines[j]
    }
  }
  assigned[match(patient, bp$patient)]
}

ladder_formulas <- list(
  K = ~ expression_A + lineage_group,
  A = ~ binary + expression_A + lineage_group,
  B = ~ status_factor + expression_A + lineage_group,
  C = ~ status_factor + expression_A + copy_number_A + lineage_group,
  D = ~ status_factor + expression_A + copy_number_A + max_vaf + n_lof +
    n_truncating + n_splice + lineage_group,
  E = ~ status_factor + expression_A + expression_B + lineage_group,
  F = ~ status_factor + expression_A + expression_B + binary:expression_B + lineage_group
)
ladder_steps <- data.table(
  gain = c("G_signal", "G_category", "G_CN", "G_variant", "G_paralog_expr", "G_interaction"),
  from = c("K", "A", "B", "C", "B", "E"),
  to   = c("A", "B", "C", "D", "E", "F")
)

design_list <- function(d, formulas = ladder_formulas) {
  lapply(formulas, function(f) {
    if (uniqueN(d$lineage_group) < 2L) f <- update(f, . ~ . - lineage_group)
    x <- model.matrix(f, data = d)
    x <- x[, colnames(x) != "(Intercept)", drop = FALSE]
    x[, apply(x, 2, function(v) length(unique(v)) > 1L), drop = FALSE]
  })
}

# nested CV for the ladder; returns mean OOF squared error per line and model
run_ladder_cv <- function(d, seed, formulas = ladder_formulas) {
  xs <- design_list(d, formulas)
  y <- d$effect
  se_sum <- matrix(0, nrow(d), length(xs), dimnames = list(NULL, names(xs)))
  for (r in seq_len(bcfg$cv_repeats)) {
    outer <- patient_folds(d$status, d$PatientID, bcfg$cv_outer, seed + r * 31L)
    for (fold in seq_len(bcfg$cv_outer)) {
      tr <- which(outer != fold); te <- which(outer == fold)
      inner <- patient_folds(d$status[tr], d$PatientID[tr], bcfg$cv_inner, seed + 10000L + r * 113L + fold)
      for (nm in names(xs)) {
        fit <- cv.glmnet(xs[[nm]][tr, , drop = FALSE], y[tr], alpha = 0, foldid = inner,
                         type.measure = "mse", standardize = TRUE, nlambda = bcfg$nlambda)
        p <- as.numeric(predict(fit, newx = xs[[nm]][te, , drop = FALSE], s = "lambda.min"))
        se_sum[te, nm] <- se_sum[te, nm] + (y[te] - p)^2
      }
    }
  }
  se <- se_sum / bcfg$cv_repeats
  data.table(ModelID = d$ModelID, PatientID = d$PatientID, status = d$status, y = y, se)
}

# cluster-robust coefficients by patient
cl_coef <- function(fit, cluster, terms) {
  ct <- coeftest(fit, vcov. = vcovCL(fit, cluster = cluster, type = "HC1"))
  ct <- ct[intersect(terms, rownames(ct)), , drop = FALSE]
  setNames(as.list(c(ct[, 1], ct[, 2], ct[, 4])),
           c(paste0("est_", rownames(ct)), paste0("se_", rownames(ct)), paste0("p_", rownames(ct))))
}

message("Benchmark setup: ", bcfg$out_dir)
