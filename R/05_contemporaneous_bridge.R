## =============================================================================
## 05_contemporaneous_bridge.R -- Contemporaneous network and bridge centrality.
## Part of the reproducible pipeline; run via run_all.R (do not source alone).
## =============================================================================

## ============================ 10. CONTEMPORANEOUS NETWORK ==================
## ---- P0: helpers for the contemporaneous network ---------------------------
CFG$sym_tol             <- CFG$sym_tol %||% 1e-6
CFG$n_contemp_resamples <- CFG$n_contemp_resamples %||% 200
CFG$run_contemp_boot    <- CFG$run_contemp_boot %||% TRUE

# long edge table -> K x K matrix (rows = from, cols = to)
edges_to_matrix <- function(ed, codes) {
  if (is.null(ed) || !nrow(ed)) return(NULL)
  nm <- tolower(names(ed))
  if (!all(c("from", "to") %in% nm)) return(NULL)
  names(ed)[match(c("from", "to"), nm)] <- c("from", "to")
  wc <- intersect(c("weight", "r", "estimate", "value", "strength"), nm)
  if (!length(wc)) return(NULL)
  names(ed)[match(wc[1], nm)] <- "weight"
  M <- matrix(0, length(codes), length(codes), dimnames = list(codes, codes))
  f <- as.character(ed$from); t <- as.character(ed$to)
  ok <- f %in% codes & t %in% codes
  if (!all(ok)) {
    message("  note: ", sum(!ok), " contemporaneous edge(s) reference codes ",
            "absent from NODES; dropped.")
    ed <- ed[ok, , drop = FALSE]; f <- f[ok]; t <- t[ok]
  }
  if (!nrow(ed)) return(NULL)
  M[cbind(f, t)] <- as.numeric(ed$weight)
  M
}

# matrix / data.frame / list slot -> symmetric K x K matrix of partial r
as_contemp_matrix <- function(x, codes) {
  if (is.data.frame(x)) return(edges_to_matrix(x, codes))
  if (is.list(x) && !is.data.frame(x)) {
    hit <- Filter(function(z) is.matrix(z) &&
                    nrow(z) == length(codes) && ncol(z) == length(codes), x)
    if (length(hit)) x <- hit[[1]] else return(NULL)
  }
  M <- tryCatch(as.matrix(x), error = function(e) NULL)
  if (is.null(M) || nrow(M) != length(codes) || ncol(M) != length(codes)) return(NULL)
  rn <- rownames(M); cn <- colnames(M)
  if (is.null(rn) || is.null(cn)) {
    message("  note: contemporaneous matrix had no dimnames; assuming order = NODES.")
    dimnames(M) <- list(codes, codes)
  } else if (all(rn %in% codes) && all(cn %in% codes)) {
    M <- M[codes, codes, drop = FALSE]
  } else if (all(rn %in% LABELS) && all(cn %in% LABELS)) {
    message("  note: contemporaneous matrix labelled with node labels; mapped to codes.")
    dimnames(M) <- list(codes[match(rn, LABELS)], codes[match(cn, LABELS)])
    M <- M[codes, codes, drop = FALSE]
  } else {
    stop("Contemporaneous matrix dimnames are neither codes nor labels: ",
         paste(rn, collapse = ", "))
  }
  storage.mode(M) <- "double"
  if (anyNA(M)) stop("Contemporaneous matrix contains NA; refusing to guess.")
  diag(M) <- 0
  M
}

# read the contemporaneous network from the fitted object, with hard checks
contemp_from_fit <- function(fit, codes, strict = TRUE, tol = CFG$sym_tol) {
  cand <- c("contemporaneous", "contemp", "contemporaneous_network", "contemp_network")
  M <- NULL; src <- NA_character_
  for (nm in cand) {
    x <- fit[[nm]]
    if (is.null(x)) next
    if (is.matrix(x) || is.data.frame(x) || is.list(x)) {
      M <- as_contemp_matrix(x, codes)
      if (!is.null(M)) { src <- paste0("fit$", nm); break }
    }
  }
  if (is.null(M)) {
    e <- tryCatch(get_edges(fit, "contemporaneous"), error = function(e) NULL)
    if (!is.null(e) && nrow(e)) {
      M <- edges_to_matrix(e, codes); src <- "get_edges(fit, 'contemporaneous')"
      message("  note: no contemporaneous slot found; used the extractor, which ",
              "is verified below like every other source.")
    }
  }
  if (is.null(M))
    stop("Cannot find a contemporaneous network on the fitted object. Slots: ",
         paste(names(fit), collapse = ", "),
         ". Do NOT fall back to the temporal matrix; fix the extraction instead.")
  
  asym <- max(abs(M - t(M)))
  if (asym > tol) {
    low0 <- all(abs(M[lower.tri(M)]) < tol)
    up0  <- all(abs(M[upper.tri(M)]) < tol)
    if (xor(low0, up0)) {
      M <- M + t(M)
      message("  note: one triangular half only; mirrored (max|asym| = ",
              signif(asym, 3), ").")
    } else if (strict) {
      stop("Contemporaneous matrix is NOT symmetric (max|r - t(r)| = ",
           signif(asym, 3), "). An asymmetric K x K slot is almost always the ",
           "TEMPORAL network. Refusing to write Table 4.")
    } else {
      M <- (M + t(M)) / 2
      message("  note: non-symmetric contemporaneous matrix averaged.")
    }
  }
  diag(M) <- 0
  attr(M, "source") <- src
  M
}

# decisive guard: the contemporaneous matrix must not reproduce temporal b
guard_not_temporal <- function(M, temporal_annot, codes,
                               frac_exact = 0.50, r_cut = 0.90) {
  Tm <- matrix(0, length(codes), length(codes), dimnames = list(codes, codes))
  idx <- temporal_annot$from != temporal_annot$to
  Tm[cbind(temporal_annot$from[idx], temporal_annot$to[idx])] <-
    temporal_annot$weight[idx]
  off <- row(M) != col(M)
  cv <- M[off]; tv <- Tm[off]
  ok <- is.finite(cv) & is.finite(tv)
  fe <- mean(abs(cv[ok] - tv[ok]) < 5e-3)
  cr <- suppressWarnings(stats::cor(cv[ok], tv[ok]))
  cat("  contemporaneous vs temporal: identical at 3 dp =",
      sprintf("%.1f%%", 100 * fe), "| r =",
      ifelse(is.na(cr), "NA", sprintf("%.2f", cr)), "\n")
  if (fe > frac_exact || (!is.na(cr) && cr > r_cut))
    stop("The extracted 'contemporaneous' matrix reproduces the temporal network (",
         sprintf("%.0f%% of cells equal b at 3 dp; r = %.2f", 100 * fe, cr),
         "). This is the v6 failure. Table 4 NOT written.")
  invisible(list(frac_exact = fe, cor = cr))
}

# stability bands for one network only; unlabelled rows are NOT treated as temporal
stab_matrix <- function(STAB, network, codes) {
  if (is.null(STAB) || !nrow(STAB) || !"network" %in% names(STAB)) return(NULL)
  d <- STAB[STAB$network == network, , drop = FALSE]
  if (!nrow(d) || !all(c("from", "to", "q05", "q95") %in% names(d))) return(NULL)
  mk <- function(col) {
    A <- matrix(NA_real_, length(codes), length(codes), dimnames = list(codes, codes))
    A[cbind(as.character(d$from), as.character(d$to))] <- as.numeric(d[[col]])
    for (i in seq_along(codes)) for (j in seq_along(codes))
      if (is.na(A[i, j]) && !is.na(A[j, i])) A[i, j] <- A[j, i]
    A
  }
  list(q05 = mk("q05"), q95 = mk("q95"), n_rows = nrow(d))
}

# person-level bootstrap for the contemporaneous network (only if bands absent)
boot_contemp_bands <- function(dat, codes, R, seed,
                               id = "user_id", beep = "beep_index") {
  ids <- unique(dat[[id]])
  arr <- array(NA_real_, c(length(codes), length(codes), R),
               dimnames = list(codes, codes, NULL))
  n_ok <- 0L
  for (b in seq_len(R)) {
    set.seed(seed + b)
    pick <- sample(ids, length(ids), replace = TRUE)
    d <- do.call(rbind, lapply(seq_along(pick), function(k) {
      x <- dat[dat[[id]] == pick[k], , drop = FALSE]
      if (!nrow(x)) return(NULL)
      x[[id]] <- sprintf("boot%05d", k)
      x
    }))
    fb <- tryCatch(call_supported(idiographic::fit_mlvar,
                                  list(data = d, vars = codes, id = id,
                                       beep = beep, estimator = "lmer")),
                   error = function(e) NULL)
    if (is.null(fb)) next
    Mb <- tryCatch(suppressMessages(contemp_from_fit(fb, codes, strict = FALSE)),
                   error = function(e) NULL)
    if (is.null(Mb)) next
    arr[, , b] <- Mb
    n_ok <- n_ok + 1L
  }
  if (!n_ok) return(NULL)
  q <- function(p) apply(arr, c(1, 2), stats::quantile, probs = p, na.rm = TRUE)
  list(q05 = q(0.05), q95 = q(0.95), n_ok = n_ok)
}
## contemporaneous network
contemp_M <- contemp_from_fit(fit, NODES)
cat("\ncontemporaneous source:", attr(contemp_M, "source"), "\n")
cat("  max |r - t(r)| after extraction:",
    signif(max(abs(contemp_M - t(contemp_M))), 3), "\n")
guard_not_temporal(contemp_M, temporal_annot, NODES)

r <- contemp_M; diag(r) <- 0

## retention: contemporaneous bands only; bootstrap only if absent
bands <- stab_matrix(STAB, "contemporaneous", NODES)
bands_source <- "estimate_stability (network = contemporaneous)"
if (is.null(bands) && isTRUE(CFG$run_contemp_boot)) {
  message("  note: no contemporaneous bands; running person bootstrap (R = ",
          CFG$n_contemp_resamples, ").")
  bb <- boot_contemp_bands(dat_mod, NODES, CFG$n_contemp_resamples, CFG$seed)
  if (!is.null(bb)) {
    bands <- list(q05 = bb$q05, q95 = bb$q95, n_rows = bb$n_ok)
    bands_source <- sprintf("person bootstrap (R = %d valid draws)", bb$n_ok)
  }
}
if (is.null(bands)) {
  warning("No contemporaneous stability bands and bootstrap failed; Table 4 is ",
          "screened on |r| >= ", CFG$min_abs_r, " ONLY.")
  bands_source <- "NONE (magnitude rule only)"
}

q05m <- if (is.null(bands)) NULL else bands$q05
q95m <- if (is.null(bands)) NULL else bands$q95

## a pair with no band cannot be judged on stability: keep on |r| and flag it
if (is.null(bands)) {
  has_band <- matrix(FALSE, length(NODES), length(NODES),
                     dimnames = list(NODES, NODES))
  stable   <- matrix(NA, length(NODES), length(NODES),
                     dimnames = list(NODES, NODES))
} else {
  has_band <- !is.na(q05m) & !is.na(q95m)
  stable   <- ((q05m > 0 & q95m > 0) | (q05m < 0 & q95m < 0))
  stable[!has_band] <- NA
}
keep <- (abs(r) >= CFG$min_abs_r) & (!has_band | (!is.na(stable) & stable))
diag(keep) <- FALSE

W_sym <- r * keep
diag(W_sym) <- 0
stopifnot(max(abs(W_sym - t(W_sym))) < 1e-9)

contemp_export <- as.data.frame(as.table(W_sym))
names(contemp_export) <- c("from", "to", "r")
contemp_export <- contemp_export[contemp_export$from != contemp_export$to &
                                   contemp_export$r != 0, , drop = FALSE]
contemp_export$from <- as.character(contemp_export$from)
contemp_export$to   <- as.character(contemp_export$to)
contemp_export$from_label <- LABELS[match(contemp_export$from, NODES)]
contemp_export$to_label   <- LABELS[match(contemp_export$to, NODES)]
contemp_export$q05 <- if (is.null(q05m)) NA_real_ else
  q05m[cbind(contemp_export$from, contemp_export$to)]
contemp_export$q95 <- if (is.null(q95m)) NA_real_ else
  q95m[cbind(contemp_export$from, contemp_export$to)]
contemp_export$band_available <- !is.na(contemp_export$q05) &
  !is.na(contemp_export$q95)
contemp_export$stable <- ifelse(
  contemp_export$band_available,
  (contemp_export$q05 > 0 & contemp_export$q95 > 0) |
    (contemp_export$q05 < 0 & contemp_export$q95 < 0),
  NA)
contemp_export <- contemp_export[order(-abs(contemp_export$r)), ]

write.csv(contemp_export, file.path(CFG$out_dir, "Table4_contemporaneous.csv"),
          row.names = FALSE)
saveRDS(W_sym, file.path(CFG$out_dir, "Table4_W_sym.rds"))

cat("\nretained contemporaneous edges:", nrow(contemp_export),
    "of", sum(row(r) != col(r)), "possible directed rows\n")
cat("stability source:", bands_source, "\n")
cat("kept on magnitude only (no band):", sum(keep & !has_band), "\n")
cat("excluded by |r| <", CFG$min_abs_r, ":", sum(abs(r) >= CFG$min_abs_r & !keep), "\n")

## ============================ 11. BRIDGE CENTRALITY ========================
# The "bridging hub" claim is the paper's main contribution, yet no bridge
# statistic was computed. networktools::bridge() returns bridge strength per
# node relative to the remaining nodes.
#
# v6 -- WHY THIS BLOCK USED TO FAIL, AND WHAT REPLACES IT
#  (1) bridge() locates communities with igraph::cluster_spinglass(), and the
#      original spinglass implementation REFUSES NEGATIVE WEIGHTS:
#        "Weights must not be negative when using the original implementation
#         of spinglass communities ... community/spinglass/clustertool.cpp:244"
#      The contemporaneous network is SIGNED (posCol/negCol), so the internal
#      call aborts before any strength value is returned, and the old code then
#      reported "no strength values this version". The network is the object
#      being described, so it must not be edited (centring it, dropping the
#      negative edges or taking |W| everywhere would all answer a different
#      question). Instead the PARTITION is estimated on the absolute-value
#      graph, which spinglass accepts, and that partition is handed to
#      bridge(), so bridge() never runs spinglass itself.
#  (2) The returned object has changed shape across versions (bridgeStrength /
#      BridgeStrength / a list keyed by community), which is why the old
#      `br$bridgeStrength` test fell through even when bridge() succeeded.
#      Values are now pulled by name from several slots and unlisted.
#  (3) A guaranteed fallback computes bridge strength directly from W_sym and
#      the partition: by definition it is the sum of ABSOLUTE weights from a
#      node to nodes OUTSIDE its own community (networktools normalises only
#      on request, and this script does not). That needs no igraph call, so
#      TableS7 is always produced, and both columns are reported side by side.
#  (4) A signed, sparse network can also yield a single spinglass community,
#      in which case bridge strength is undefined for every node; an a priori
#      four-domain partition is then used instead, and it is labelled as such.

bridge_strength_manual <- function(W, comm) {
  nodes <- rownames(W)
  stopifnot(!is.null(nodes), all(nodes %in% names(comm)))
  bs <- vapply(nodes, function(i) {
    o <- setdiff(nodes, i); o <- o[comm[o] != comm[i]]
    if (!length(o)) 0 else sum(abs(W[i, o]))
  }, numeric(1))
  nb <- vapply(nodes, function(i) {
    o <- setdiff(nodes, i); o <- o[comm[o] != comm[i]]
    length(unique(comm[o]))
  }, integer(1))
  data.frame(node_code = nodes, bridge_strength = round(bs, 3),
             n_other_communities = nb, row.names = NULL,
             stringsAsFactors = FALSE)
}

# A priori partition: four content domains, fixed before seeing any bridge
# value, so a degenerate spinglass solution cannot quietly reshuffle it.
prior_communities <- function(codes) {
  map <- list(
    "infection & appraisal" = c("covid1", "mhem1", "phqd_a"),
    "internalising"         = c("phq9_d", "phq9_i", "gad7_c"),
    "functioning"           = c("qol17", "schlaf_5"),
    "behaviour"             = c("sport2", "alk_1"))
  comm <- stats::setNames(rep("other", length(codes)), codes)
  for (k in names(map)) comm[codes %in% map[[k]]] <- k
  comm
}

stopifnot(is.matrix(W_sym), identical(rownames(W_sym), NODES),
          max(abs(W_sym - t(W_sym))) < 1e-9)
cat("\nbridge input = contemporaneous W_sym (", nrow(contemp_export),
    " edges; max|W - t(W)| =", signif(max(abs(W_sym - t(W_sym))), 3), ")\n")

if (CFG$run_bridge && nrow(contemp_export)) {
  labs <- rownames(W_sym)
  if (!HAS_NETWORKTOOLS)
    message("  note: networktools is not installed; bridge strength is ",
            "computed directly from W_sym and the partition (same definition).")
  
  ## --- (1) partition on the ABSOLUTE-VALUE graph ----------------------------
  comm <- NULL
  comm_source <- "a priori four-domain partition"
  if (requireNamespace("igraph", quietly = TRUE)) {
    A <- abs(W_sym); diag(A) <- 0
    part <- tryCatch({
      ig <- igraph::graph_from_adjacency_matrix(A, mode = "undirected",
                                                weighted = TRUE, diag = FALSE)
      igraph::cluster_spinglass(ig)
    }, error = function(e) {
      message("  note: spinglass on |W| failed (", conditionMessage(e),
              "); using the a priori partition.")
      NULL
    })
    if (!is.null(part)) {
      m <- igraph::membership(part)
      if (length(unique(m)) >= 2) {
        comm <- stats::setNames(as.character(m), names(m))
        comm_source <- "spinglass on |W|"
      } else {
        message("  note: spinglass returned a single community; ",
                "using the a priori partition (bridge strength is undefined ",
                "for a one-community partition).")
      }
    }
  }
  if (is.null(comm)) comm <- prior_communities(labs)
  comm <- comm[labs]                       # align to the matrix, names = codes
  names(comm) <- labs
  write.csv(data.frame(node_code = labs,
                       node = LABELS[match(labs, NODES)],
                       community = unname(comm),
                       row.names = NULL),
            file.path(CFG$out_dir, "TableS7a_bridge_communities.csv"),
            row.names = FALSE)
  cat("\nbridge partition (", comm_source, "): ",
      paste(sprintf("%s=%s", labs, comm), collapse = " | "), "\n", sep = "")
  
  ## --- (2) networktools::bridge() on the SIGNED graph -----------------------
  g_b <- tryCatch(qgraph::qgraph(W_sym, layout = "circle", DoNotPlot = TRUE,
                                 labels = LABELS,
                                 posCol = "#2166ac", negCol = "#b2182b"),
                  error = function(e) {
                    message("  note: qgraph object for bridge() failed: ",
                            conditionMessage(e)); NULL })
  
  nt_tab <- NULL
  if (HAS_NETWORKTOOLS && !is.null(g_b)) {
    # communities must be supplied, or bridge() calls spinglass itself and
    # hits the negative-weight error again. A list of node-name vectors is the
    # documented shape; an igraph communities object is tried second.
    comm_objs <- list(split(labs, comm),
                      lapply(split(labs, comm), function(x) which(labs %in% x)))
    if (requireNamespace("igraph", quietly = TRUE)) {
      ig <- tryCatch(igraph::graph_from_adjacency_matrix(
        abs(W_sym), mode = "undirected", weighted = TRUE, diag = FALSE),
        error = function(e) NULL)
      if (!is.null(ig))
        comm_objs <- c(comm_objs,
                       list(tryCatch(igraph::cluster_spinglass(ig),
                                     error = function(e) NULL)))
    }
    br <- NULL
    for (co in comm_objs) {
      if (is.null(co)) next
      br <- tryCatch(networktools::bridge(g_b, communities = co),
                     error = function(e) { message("  note: bridge() rejected ",
                                                   "the supplied partition (",
                                                   conditionMessage(e), ")"); NULL })
      if (!is.null(br)) break
    }
    
    if (!is.null(br)) {
      val <- NULL
      for (nm in c("bridgeStrength", "BridgeStrength", "bridge_strength")) {
        if (!is.null(br[[nm]])) { val <- br[[nm]]; break }
      }
      if (is.null(val)) {
        hit <- grep("strength", names(br), ignore.case = TRUE)
        if (length(hit)) val <- br[[names(br)[hit[1]]]]
      }
      if (!is.null(val)) {
        if (is.list(val) && !is.numeric(val))
          val <- tryCatch(unlist(val, use.names = TRUE), error = function(e) NULL)
        if (!is.null(val)) {
          v  <- as.numeric(val); nmv <- names(val)
          if (is.null(nmv) || length(nmv) != length(v)) nmv <- LABELS[seq_along(v)]
          nt_tab <- data.frame(node_label = nmv,
                               bridge_strength_nt = round(v, 3),
                               stringsAsFactors = FALSE)
        }
      } else {
        message("  note: bridge() returned an object without a strength slot ",
                "(elements: ", paste(names(br), collapse = ", "), ")")
      }
    }
  }
  
  ## --- (3) direct computation, always available -----------------------------
  bs <- bridge_strength_manual(W_sym, comm)
  bs$node <- LABELS[match(bs$node_code, NODES)]
  bs$community <- unname(comm[bs$node_code])
  bs$source <- if (is.null(nt_tab)) "direct computation (bridge() unavailable)"
  else "direct computation; networktools values in next column"
  if (!is.null(nt_tab)) {
    nt_tab$node_code <- NODES[match(nt_tab$node_label, LABELS)]
    bs <- merge(bs, nt_tab[, c("node_code", "bridge_strength_nt")],
                by = "node_code", all.x = TRUE)
    bs$abs_diff <- round(abs(bs$bridge_strength - bs$bridge_strength_nt), 3)
  }
  bs <- bs[order(-bs$bridge_strength), ]
  write.csv(bs, file.path(CFG$out_dir, "TableS7_bridge_strength.csv"),
            row.names = FALSE)
  cat("\n--- bridge strength (", comm_source, ") ---\n", sep = "")
  print(bs, row.names = FALSE)
  if (!is.null(nt_tab) && "abs_diff" %in% names(bs) && any(bs$abs_diff > 0.05, na.rm = TRUE))
    message("  note: the two implementations disagree by up to ",
            max(bs$abs_diff, na.rm = TRUE),
            "; report the direct computation and say so, because bridge() ",
            "boundary/normalisation rules differ across versions.")
}
