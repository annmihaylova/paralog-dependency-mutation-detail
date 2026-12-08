# protein of gene A (plan: scripts/benchmark/PLAN_protein.md): P1-P5 on a long protein table
# needs: B00 (bcfg, inputs), Z00 + zinputs (zygosity classes), pcfg and `prot` from P01
if (!exists("prot")) prot <- readRDS(file.path(pcfg$cache_dir, "protein_long.rds"))
sym <- function(e) inputs$symbols$symbol[match(e, inputs$symbols$entrez)]
signal <- fread(file.path(bcfg$table_dir, "B03_pair_results.csv"), colClasses = list(character = c("A_entrez", "B_entrez")))[signal == TRUE]
genes <- unique(c(signal$A_entrez, inputs$pairs[A == "CREBBP", A_entrez]))

gene_table <- function(g, ds) {
  d <- merge(inputs$models, zinputs$a_zyg[A_entrez == g], by = "ModelID")
  p <- prot[dataset == ds & symbol == sym(g), .(ModelID, protein)]
  d[, in_dataset := ModelID %in% prot[dataset == ds, unique(ModelID)]]
  d <- merge(d, p, by = "ModelID", all.x = TRUE)
  wt <- d[status == 0 & is.finite(protein), protein]
  d[, protein_z := (protein - mean(wt)) / sd(wt)]
  counts <- table(d$OncotreeLineage)
  d[, lineage_group := factor(ifelse(counts[OncotreeLineage] >= 15, OncotreeLineage, "Other"))]
  d[, `:=`(status_factor = factor(status, levels = 0:2), zyg = factor(zyg, levels = c("wt", "mono", "possible_bi", "bi")))]
  d
}

contrast <- function(f, V, a, b) {   # one-sided test of coef a - coef b < 0
  cf <- coef(f); if (!all(c(a, b) %in% names(cf)) || anyNA(cf[c(a, b)])) return(list(diff = NA_real_, se = NA_real_, p1 = NA_real_))
  k <- setNames(numeric(length(cf)), names(cf)); k[c(a, b)] <- c(1, -1)
  dl <- sum(k * cf); se <- sqrt(drop(t(k) %*% V[names(cf), names(cf)] %*% k))
  list(diff = dl, se = se, p1 = pt(dl / se, f$df.residual))
}
fit_cl <- function(formula, d) {
  lin <- if (nlevels(droplevels(d$lineage_group)) > 1L) " + lineage_group" else ""
  f <- lm(as.formula(paste0(formula, lin)), d)
  list(f = f, V = vcovCL(f, cluster = d$PatientID, type = "HC1"))
}

rows <- list(); p3 <- list(); miss <- list()
set.seed(pcfg$seed)
for (ds in unique(prot$dataset)) for (g in genes) {
  d <- gene_table(g, ds)
  m <- d[in_dataset == TRUE]
  miss[[length(miss) + 1]] <- m[, .(dataset = ds, A = sym(g), n_in_dataset = .N, frac_missing = mean(!is.finite(protein))), by = status]
  dp <- m[is.finite(protein_z)]
  n1 <- sum(dp$status == 1); n2 <- sum(dp$status == 2)
  r <- data.table(dataset = ds, A = sym(g), n_wt = sum(dp$status == 0), n1 = n1, n2 = n2,
                  mean_z_s1 = mean(dp[status == 1, protein_z]), mean_z_s2 = mean(dp[status == 2, protein_z]))
  if (n1 >= pcfg$min_n && n2 >= pcfg$min_n) {
    a <- fit_cl("protein_z ~ status_factor", dp); cs <- contrast(a$f, a$V, "status_factor2", "status_factor1")
    r[, `:=`(diff_s2_s1 = cs$diff, se_s2_s1 = cs$se, p1_s2_s1 = cs$p1)]
    lv <- names(which(table(dp$zyg) >= 3L)); dz <- dp[zyg %in% lv]; dz[, zyg := droplevels(zyg)]
    b <- fit_cl("protein_z ~ zyg", dz); cz <- contrast(b$f, b$V, "zygbi", "zygmono")
    cf <- coef(b$f)
    r[, `:=`(n_mono = sum(dz$zyg == "mono"), n_possible_bi = sum(dz$zyg == "possible_bi"), n_bi = sum(dz$zyg == "bi"),
             est_mono = cf["zygmono"], est_possible_bi = cf["zygpossible_bi"], est_bi = cf["zygbi"],
             diff_bi_mono = cz$diff, se_bi_mono = cz$se, p1_bi_mono = cz$p1)]
    r[, pos_possible_bi := (est_possible_bi - est_mono) / (est_bi - est_mono)]
    # P3: does protein explain the dependency (signal pairs, CRISPR effect of B)
    for (j in which(signal$A_entrez == g)) {
      b_ent <- signal$B_entrez[j]
      e <- copy(dp); e[, effect := inputs$eff[ModelID, b_ent]]; e <- e[is.finite(effect)]
      if (sum(e$status == 1) >= pcfg$min_n && sum(e$status == 2) >= pcfg$min_n) {
        f0 <- fit_cl("effect ~ status_factor + expression_A", e)
        f1 <- fit_cl("effect ~ status_factor + expression_A + protein_z", e)
        p3[[length(p3) + 1]] <- data.table(dataset = ds, pair = paste(sym(g), "->", signal$B[j]), n = nrow(e),
          beta_s2_without_protein = coef(f0$f)[["status_factor2"]], beta_s2_with_protein = coef(f1$f)[["status_factor2"]],
          beta_protein = coef(f1$f)[["protein_z"]], se_protein = sqrt(f1$V["protein_z", "protein_z"]))
      }
    }
  }
  rows[[length(rows) + 1]] <- r
}
p12 <- rbindlist(rows, fill = TRUE)
psave(p12, "P02_protein_by_status_and_zygosity.csv")
psave(rbindlist(miss)[order(dataset, A, status)], "P02_missing_protein_by_status.csv")
psave(if (length(p3)) rbindlist(p3) else data.table(), "P02_protein_and_dependency.csv")

ivw <- function(est, se) { w <- 1 / se^2; ok <- is.finite(est) & is.finite(w)
  if (!any(ok)) return(c(est = NA, lo = NA, hi = NA, k = 0))
  m <- sum(w[ok] * est[ok]) / sum(w[ok]); s <- sqrt(1 / sum(w[ok])); c(est = m, lo = m - 1.96 * s, hi = m + 1.96 * s, k = sum(ok)) }
pool <- rbindlist(lapply(unique(p12$dataset), function(ds) { x <- p12[dataset == ds]
  rbind(data.table(dataset = ds, analysis = "P1 status 2 - status 1", t(ivw(x$diff_s2_s1, x$se_s2_s1))),
        data.table(dataset = ds, analysis = "P2 bi - mono", t(ivw(x$diff_bi_mono, x$se_bi_mono)))) }))
psave(pool, "P02_pooled.csv")

pri <- p12[dataset == pcfg$primary & is.finite(p1_s2_s1)]
pp <- pool[dataset == pcfg$primary & analysis == "P1 status 2 - status 1"]
pos <- p12[dataset == pcfg$primary & is.finite(pos_possible_bi), pos_possible_bi]
reading <- data.table(
  item = c("Primary dataset", "Genes analysable", "Genes with status 2 < status 1, one-sided p < 0.05",
           "Pooled status 2 - status 1 (protein z), 95% CI",
           "Reading: status 2 means loss of A protein (>= 4 genes and pooled CI < 0)",
           "Possible-bi positions (primary)"),
  value = c(pcfg$primary, nrow(pri), sum(pri$p1_s2_s1 < 0.05),
            sprintf("%.2f [%.2f, %.2f]", pp$est, pp$lo, pp$hi),
            nrow(pri) >= 4 && sum(pri$p1_s2_s1 < 0.05) >= 4 && isTRUE(pp$hi < 0),
            paste(round(pos, 2), collapse = ", ")))
psave(reading, "P02_readings.csv")
print(reading); print(p12[, .(dataset, A, n1, n2, mean_z_s1, mean_z_s2, diff_s2_s1, p1_s2_s1, n_possible_bi, pos_possible_bi)])

# exploratory (added after the run, PLAN_protein.md deviation 1): in DIA data a lost protein is often simply not
# detected, so missingness itself is a readout. Fisher test: missing in status 2 vs status 0 and vs status 1.
miss_tab <- rbindlist(lapply(unique(prot$dataset), function(ds) rbindlist(lapply(genes, function(g) {
  m <- gene_table(g, ds)[in_dataset == TRUE]
  cnt <- m[, .(n = .N, n_missing = sum(!is.finite(protein))), by = status]
  get <- function(s, col) { v <- cnt[status == s][[col]]; if (length(v)) v else 0L }
  ft <- function(a, b) { mt <- matrix(c(get(a, "n_missing"), get(a, "n") - get(a, "n_missing"),
                                        get(b, "n_missing"), get(b, "n") - get(b, "n_missing")), 2)
    if (any(colSums(mt) == 0) || sum(mt[1, ]) == 0) return(NA_real_); fisher.test(mt, alternative = "greater")$p.value }
  data.table(dataset = ds, A = sym(g),
             missing_s0 = sprintf("%d/%d", get(0, "n_missing"), get(0, "n")),
             missing_s1 = sprintf("%d/%d", get(1, "n_missing"), get(1, "n")),
             missing_s2 = sprintf("%d/%d", get(2, "n_missing"), get(2, "n")),
             p_s2_vs_s0 = ft(2, 0), p_s2_vs_s1 = ft(2, 1))
}))))
psave(miss_tab, "P02_missingness_tests_exploratory.csv")
print(miss_tab)
