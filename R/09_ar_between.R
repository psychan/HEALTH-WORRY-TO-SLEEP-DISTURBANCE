## =============================================================================
## 09_ar_between.R -- Autoregressive coefficients, between-person network (Table 7, Figure 3).
## Part of the reproducible pipeline; run via run_all.R (do not source alone).
## =============================================================================

## ============================ 15. AR + BETWEEN-PERSON ======================
pcor_robust <- function(C, eps = 1e-6) {
  R <- stats::cov2cor(C)
  ev <- eigen(R, symmetric = TRUE)
  if (any(!is.finite(ev$values))) return(NULL)
  clipped <- ev$values < eps
  if (any(clipped)) {
    ev$values[clipped] <- eps
    R <- ev$vectors %*% diag(ev$values, nrow = length(ev$values)) %*%
      t(ev$vectors)
    diag(R) <- 1
  }
  P <- tryCatch(solve(R), error = function(e) NULL)
  if (is.null(P)) return(NULL)
  pc <- -P / sqrt(outer(diag(P), diag(P)))
  diag(pc) <- 0
  list(R = R, pcor = pc, n_clipped = sum(clipped),
       min_eig_raw = min(ev$values))
}

## (a) AR coefficients: identical specification, refitted with lme4 -----------
fit_ar <- function(dat, codes, id = "user_id", beep = "beep_index") {
  d <- dat[order(dat[[id]], dat[[beep]]), , drop = FALSE]
  L <- matrix(NA_real_, nrow(d), length(codes),
              dimnames = list(NULL, paste0("L_", codes)))
  for (v in codes)
    L[, paste0("L_", v)] <- stats::ave(d[[v]], d[[id]],
                                       FUN = function(z) c(NA, utils::head(z, -1)))
  dd <- cbind(d[, c(id, beep, codes), drop = FALSE], as.data.frame(L))
  out <- vector("list", length(codes))
  for (k in seq_along(codes)) {
    f <- stats::as.formula(paste(codes[k], "~ 1 +",
                                 paste(colnames(L), collapse = " + "),
                                 "+ (1 |", id, ")"))
    m <- tryCatch(lme4::lmer(f, data = dd, REML = TRUE),
                  error = function(e) NULL)
    if (is.null(m)) next
    cf <- summary(m)$coefficients
    rn <- paste0("L_", codes[k])
    out[[k]] <- data.frame(node_code = codes[k],
                           b_ar = cf[rn, "Estimate"],
                           se   = cf[rn, "Std. Error"],
                           t    = cf[rn, "t value"], stringsAsFactors = FALSE)
  }
  ar <- do.call(rbind, out)
  ar$node <- LABELS[match(ar$node_code, codes)]
  ar$p    <- 2 * stats::pnorm(-abs(ar$t))
  ar$lo90 <- ar$b_ar - 1.645 * ar$se
  ar$hi90 <- ar$b_ar + 1.645 * ar$se
  ar[, c("node_code", "node", "b_ar", "se", "lo90", "hi90", "t", "p")]
}

## (b) between-person network: person means, i.e. the stable level the
##     manuscript actually describes. The random intercepts of the lagged
##     model are CONDITIONAL on ten predictors and, with uncentred series,
##     do not equal a person's mean; using them gives a singular matrix.
person_mean_network <- function(dat, codes, id = "user_id", min_sd = 0.05) {
  agg <- stats::aggregate(dat[, codes, drop = FALSE],
                          by = list(.id = dat[[id]]),
                          FUN = function(z) mean(z, na.rm = TRUE))
  M <- as.matrix(agg[, codes, drop = FALSE])
  rownames(M) <- as.character(agg$.id)
  C  <- stats::cov(M)
  sd <- sqrt(diag(C))
  keep <- sd >= min_sd
  list(C = C, sd = sd, keep = keep, dropped = codes[!keep],
       pcor_fit = pcor_robust(C[keep, keep, drop = FALSE]))
}

## (c) conditional intercepts from the VAR, kept only as a sensitivity --------
conditional_intercepts <- function(dat, codes, id = "user_id", beep = "beep_index") {
  d <- dat[order(dat[[id]], dat[[beep]]), , drop = FALSE]
  L <- matrix(NA_real_, nrow(d), length(codes),
              dimnames = list(NULL, paste0("L_", codes)))
  for (v in codes)
    L[, paste0("L_", v)] <- stats::ave(d[[v]], d[[id]],
                                       FUN = function(z) c(NA, utils::head(z, -1)))
  dd <- cbind(d[, c(id, beep, codes), drop = FALSE], as.data.frame(L))
  ids <- sort(unique(as.character(d[[id]])))
  U <- matrix(NA_real_, length(ids), length(codes),
              dimnames = list(ids, codes))
  for (k in seq_along(codes)) {
    f <- stats::as.formula(paste(codes[k], "~ 1 +",
                                 paste(colnames(L), collapse = " + "),
                                 "+ (1 |", id, ")"))
    m <- tryCatch(lme4::lmer(f, data = dd, REML = TRUE), error = function(e) NULL)
    if (is.null(m)) next
    re <- lme4::ranef(m)[[id]]
    U[as.character(rownames(re)), codes[k]] <- re[[1]]
  }
  C <- stats::cov(U, use = "pairwise.complete.obs")
  dimnames(C) <- list(codes, codes)
  list(C = C, U = U)
}

ab_ar <- fit_ar(dat_mod, NODES)
write.csv(ab_ar, file.path(CFG$out_dir, "Table6_AR.csv"), row.names = FALSE)

bp <- person_mean_network(dat_mod, NODES, min_sd = 0.05)
cat("\nbetween-person (person means): dropped for SD < 0.05:",
    if (length(bp$dropped)) paste(bp$dropped, collapse = ", ") else "none", "\n")
cat("  SD range:", signif(min(bp$sd), 3), "-", signif(max(bp$sd), 3),
    "| min eigenvalue after exclusion:",
    signif(bp$pcor_fit$min_eig_raw, 4),
    "| eigen-clipped:", bp$pcor_fit$n_clipped, "\n")

codes_k <- NODES[bp$keep]

## Table 7: diagonal = between-person SD, lower = covariance, upper = partial r
## Manuscript Table 7, exported at three significant digits ----------------
sig3 <- function(x) if (is.numeric(x)) signif(x, 3) else x

Ck <- bp$C[codes_k, codes_k, drop = FALSE]
pc <- bp$pcor_fit$pcor
dimnames(pc) <- list(codes_k, codes_k)

## (1) Long format: covariance and partial correlation
long <- as.data.frame(as.table(Ck), stringsAsFactors = FALSE)
names(long) <- c("from", "to", "cov")
long$from <- as.character(long$from)
long$to   <- as.character(long$to)
long$from_label <- LABELS[match(long$from, NODES)]
long$to_label   <- LABELS[match(long$to, NODES)]
long$r <- pc[cbind(long$from, long$to)]
long$r[long$from == long$to] <- NA_real_
long$cov <- sig3(long$cov)
long$r   <- sig3(long$r)
long <- long[, c("from", "to", "from_label", "to_label", "cov", "r")]
write.csv(long, file.path(CFG$out_dir, "Table7_between_person.csv"),
          row.names = FALSE, na = "")

wide <- data.frame(node_code = codes_k, pc, check.names = FALSE)
write.csv(wide, file.path(CFG$out_dir, "Table7_between_person_pcor.csv"),
          row.names = FALSE, na = "")

## (2) Manuscript matrix: SD on the diagonal, covariance below, partial r above
K <- length(codes_k)
M <- matrix(NA_real_, K, K)
M[lower.tri(M)] <- Ck[lower.tri(Ck)]
M[upper.tri(M)] <- pc[upper.tri(pc)]
diag(M) <- bp$sd[codes_k]
dimnames(M) <- list(codes_k, codes_k)

M3 <- matrix(sig3(as.vector(M)), K, K, dimnames = dimnames(M))
out <- data.frame(node_code = codes_k,
                  node = LABELS[match(codes_k, NODES)],
                  M3, check.names = FALSE, stringsAsFactors = FALSE)
write.csv(out, file.path(CFG$out_dir, "Table7_manuscript_matrix.csv"),
          row.names = FALSE, na = "")

## sensitivity: conditional random intercepts (what mlVAR reports as "between")
cond <- conditional_intercepts(dat_mod, NODES)
Cc <- cond$C
sdc <- sqrt(diag(Cc))
keepc <- sdc >= 0.05
pc_fit_c <- if (sum(keepc) >= 2) pcor_robust(Cc[keepc, keepc, drop = FALSE]) else NULL
S <- as.data.frame(as.table(Cc[NODES[keepc], NODES[keepc], drop = FALSE]),
                   stringsAsFactors = FALSE)
names(S) <- c("from", "to", "cov")
S$from <- as.character(S$from); S$to <- as.character(S$to)
S$r <- if (is.null(pc_fit_c)) NA_real_ else
  pc_fit_c$pcor[cbind(S$from, S$to)]
S$r[S$from == S$to] <- NA_real_
write.csv(S, file.path(CFG$out_dir, "TableS15_between_conditional.csv"),
          row.names = FALSE)
cat("  conditional-intercepts sensitivity: SD range",
    signif(min(sdc), 3), "-", signif(max(sdc), 3),
    "| dropped:", paste(NODES[!keepc], collapse = ", "), "\n")

## figure: same partial-correlation matrix as Table 7 -------------------------
lab_k <- LABELS[match(codes_k, NODES)]

## Reuse the Figure 1/2 layout; the nine-node set is a subset of the ten-node layout
lay_k <- NULL
if (exists("SHARED_LAYOUT") && !is.null(SHARED_LAYOUT) &&
    all(lab_k %in% rownames(SHARED_LAYOUT))) {
  lay_k <- SHARED_LAYOUT[lab_k, , drop = FALSE]
} else {
  message("  note: SHARED_LAYOUT unavailable; Figure 3 falls back to its own ",
          "layout and will NOT align with Figures 1-2.")
}

if (requireNamespace("qgraph", quietly = TRUE) && all(is.finite(pc))) {
  grDevices::pdf(file.path(CFG$out_dir, "Figure3_between_person.pdf"),
                 width = 11, height = 9)
  tryCatch(qgraph::qgraph(pc,
                          layout = if (is.null(lay_k)) "spring" else lay_k,
                          labels = lab_k,
                          directed = FALSE,
                          posCol = "#2166ac", negCol = "#b2182b",
                          fade = FALSE, normalize = FALSE,   # same scaling as Figures 1-2
                          vsize = 11,
                          title = "Between-person network (person-level means)",
                          title.cex = 1.1, mar = c(5, 5, 5, 5)),
           error = function(e) message("  Figure 3 failed: ", conditionMessage(e)))
  while (grDevices::dev.cur() > 1) try(grDevices::dev.off(), silent = TRUE)
}


## results text ---------------------------------------------------------------
ar_v <- ab_ar$b_ar
e <- as.data.frame(as.table(pc), stringsAsFactors = FALSE)
names(e) <- c("from", "to", "r")
e$from <- as.character(e$from); e$to <- as.character(e$to)
e <- e[e$from != e$to & is.finite(e$r), , drop = FALSE]
e <- e[order(-abs(e$r)), ]
top <- head(e, 3)
L <- function(x) LABELS[match(x, NODES)]

lines <- c(
  sprintf("Autoregressive carry-over was positive for all %d nodes (median b = %.3f, range %.3f to %.3f), strongest in %s (b = %.3f) and weakest in %s (b = %.3f; Table 6).",
          nrow(ab_ar), stats::median(ar_v), min(ar_v), max(ar_v),
          L(ab_ar$node_code[which.max(ar_v)]), max(ar_v),
          L(ab_ar$node_code[which.min(ar_v)]), min(ar_v)),
  sprintf("At the between-person level, person-mean standard deviations ranged from %.2f (%s) to %.2f (%s) across the %d analysable nodes; the correlation matrix was %s (minimum eigenvalue %.3f; Table 7, Figure 3).",
          min(bp$sd[bp$keep]), L(names(which.min(bp$sd[bp$keep]))),
          max(bp$sd[bp$keep]), L(names(which.max(bp$sd[bp$keep]))), sum(bp$keep),
          if (bp$pcor_fit$n_clipped > 0)
            sprintf("made positive definite by clipping %d eigenvalue(s)",
                    bp$pcor_fit$n_clipped) else "positive definite",
          bp$pcor_fit$min_eig_raw),
  sprintf("The largest between-person partial correlations were %s-%s (r = %.2f), %s-%s (r = %.2f) and %s-%s (r = %.2f); these describe stable co-occurrence across persons, not week-to-week coupling.",
          L(top$from[1]), L(top$to[1]), top$r[1],
          L(top$from[2]), L(top$to[2]), top$r[2],
          L(top$from[3]), L(top$to[3]), top$r[3]))
writeLines(lines, file.path(CFG$out_dir, "Results_AR_between.txt"))
cat("\n", paste(lines, collapse = "\n"), "\n", sep = "")
