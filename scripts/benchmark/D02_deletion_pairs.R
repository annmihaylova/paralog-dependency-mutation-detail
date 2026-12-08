# deletion-aware benchmark: per-pair association and ladder (cached per pair)
if (!exists("dcfg")) source("scripts/benchmark/D00_config.R")

if (!exists("dinputs")) dinputs <- readRDS(file.path(dcfg$cache_dir, "inputs.rds"))
dpair_dir <- file.path(dcfg$cache_dir, "pairs"); dir.create(dpair_dir, showWarnings = FALSE)

deletion_formulas <- list(
  K = ~ expression_A + lineage_group,
  M = ~ mut3_factor + expression_A + lineage_group,
  L3 = ~ loss3 + expression_A + lineage_group,
  L4 = ~ cat4 + expression_A + lineage_group,
  E = ~ loss3 + expression_A + expression_B + lineage_group
)
deletion_steps <- data.table(gain = c("G_mut", "G_deletion", "G_HD_separate", "G_paralog_expr"),
                             from = c("K", "M", "L3", "L3"), to = c("M", "L3", "L4", "E"))

make_del_pair <- function(a, b) {
  d <- merge(dinputs$models, dinputs$a_feat[A_entrez == a, !"A_entrez"], by = "ModelID")
  d[, effect := dinputs$eff[ModelID, b]]
  d[, expression_B := dinputs$expr_B[ModelID, b]]
  d <- d[is.finite(effect) & is.finite(expression_B)]
  d <- d[!ModelID %in% dinputs$hd_B[entrez == b, ModelID]]  # B itself deleted
  counts <- table(d$OncotreeLineage)
  d[, lineage_group := factor(ifelse(counts[OncotreeLineage] >= 15, OncotreeLineage, "Other"))]
  d[, `:=`(mut3_factor = factor(mut3, levels = 0:2),
           loss3 = factor(fifelse(cat4 %in% c("complete_mut", "HD"), "complete", cat4), levels = c("intact", "partial", "complete")),
           cat4 = factor(cat4, levels = c("intact", "partial", "complete_mut", "HD")))]
  d[, status := c(intact = 0L, partial = 1L, complete_mut = 2L, HD = 3L)[as.character(cat4)]]
  d[, loss3 := droplevels(loss3)]; d[, cat4 := droplevels(cat4)]; d[, mut3_factor := droplevels(mut3_factor)]
  setorder(d, ModelID)
  d
}

run_del_pair <- function(i) {
  p <- dinputs$pairs[i]
  out_file <- file.path(dpair_dir, paste0(gsub("[^A-Za-z0-9_.-]", "_", p$pair_id), ".rds"))
  if (file.exists(out_file)) return(invisible(out_file))
  res <- tryCatch({
    d <- make_del_pair(p$A_entrez, p$B_entrez)
    n <- table(factor(as.character(d$cat4), levels = c("intact", "partial", "complete_mut", "HD")))
    if (n[["complete_mut"]] + n[["HD"]] < dcfg$min_complete) stop("too few complete-loss lines after joining B")
    f3 <- lm(effect ~ loss3 + expression_A + lineage_group, d)
    f4 <- lm(effect ~ cat4 + expression_A + lineage_group, d)
    assoc <- c(cl_coef(f3, d$PatientID, c("loss3partial", "loss3complete")),
               cl_coef(f4, d$PatientID, c("cat4complete_mut", "cat4HD")))
    fm <- deletion_formulas
    if (nlevels(d$mut3_factor) < 2L) fm$M <- ~ expression_A + lineage_group
    se <- run_ladder_cv(d, dcfg$seed + i * 7L, fm)
    alt <- se[status > 0]; hdl <- se[status == 3]
    mcols <- names(fm)
    rm_alt <- sqrt(colMeans(as.matrix(alt[, mcols, with = FALSE])))
    rm_hd <- if (nrow(hdl)) sqrt(colMeans(as.matrix(hdl[, mcols, with = FALSE]))) else setNames(rep(NA_real_, length(mcols)), mcols)
    var_alt <- mean((alt$y - mean(alt$y))^2)
    list(pair_id = p$pair_id, ok = TRUE,
         info = data.table(n = nrow(d), n_intact = n[["intact"]], n_partial = n[["partial"]],
                           n_complete_mut = n[["complete_mut"]], n_HD = n[["HD"]],
                           n_patients = uniqueN(d$PatientID), sd_alt = sd(alt$y)),
         assoc = as.data.table(assoc), rmse_alt = as.list(rm_alt), rmse_hd = as.list(rm_hd),
         r2_alt = as.list(1 - rm_alt^2 / var_alt), se_alt = alt)
  }, error = function(e) list(pair_id = p$pair_id, ok = FALSE, error = conditionMessage(e)))
  saveRDS(res, out_file)
  invisible(out_file)
}

todo <- seq_len(nrow(dinputs$pairs))
t0 <- Sys.time()
message("Running ", length(todo), " deletion-aware pairs on ", bcfg$n_cores, " cores ...")
if (bcfg$n_cores > 1L && .Platform$OS.type == "unix") {
  invisible(parallel::mclapply(todo, run_del_pair, mc.cores = bcfg$n_cores, mc.preschedule = FALSE))
} else invisible(lapply(todo, run_del_pair))
message("Done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
