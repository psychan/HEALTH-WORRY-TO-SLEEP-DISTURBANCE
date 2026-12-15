## =============================================================================
## 04_temporal_edges.R -- Temporal edge table and the centring check.
## Part of the reproducible pipeline; run via run_all.R (do not source alone).
## =============================================================================

## ============================ 9. TEMPORAL EDGES ============================

temporal_all <- get_edges(fit, "temporal", include_self = TRUE)
report_edge_sanity(temporal_all)
has_self <- any(temporal_all$from == temporal_all$to)
if (!has_self)
  message("  note: this idiographic version returns no self-loops; ",
          "Table S6 will contain cross-node edges only.")

## --- v4: one explicit check that pre-centering does not move the slopes -----
if (CFG$run_center_check) {
  cat("\n--- centering check: raw (random intercept) vs person-mean centred ---\n")
  dat_c <- center_within(dat_main, NODES)
  fit_c <- tryCatch(
    suppressWarnings(call_supported(idiographic::fit_mlvar,
                                    list(data = dat_c, vars = NODES, id = "user_id",
                                         beep = "beep_index", estimator = "lmer"))),
    error = function(e) { message("  centred refit failed: ",
                                  conditionMessage(e)); NULL })
  if (!is.null(fit_c)) {
    e_c <- tryCatch(get_edges(fit_c, "temporal", include_self = TRUE),
                    error = function(e) NULL)
    if (!is.null(e_c)) {
      a <- temporal_all[, c("from", "to", "weight")]
      b <- e_c[, c("from", "to", "weight")]
      names(b)[3] <- "weight_centred"
      cmp <- merge(a, b, by = c("from", "to"), all = TRUE)
      cmp$delta <- round(cmp$weight_centred - cmp$weight, 4)
      cmp <- cmp[cmp$from != cmp$to, ]
      cmp <- cmp[order(-abs(cmp$delta)), ]
      write.csv(cmp, file.path(CFG$out_dir, "TableS11b_centering_check.csv"),
                row.names = FALSE)
      cat("  max |delta b| across cross-node edges : ",
          max(abs(cmp$delta), na.rm = TRUE), "\n", sep = "")
      cat("  edges with |delta b| > 0.01           : ",
          sum(abs(cmp$delta) > 0.01, na.rm = TRUE), " of ", nrow(cmp), "\n",
          sep = "")
      cat("  small delta = the centring choice is cosmetic; a large one means ",
          "the published tables came from a different specification.\n", sep = "")
    }
  }
}

temporal_annot <- temporal_all
temporal_annot$q05 <- NA_real_
temporal_annot$q95 <- NA_real_

st_temporal <- NULL
if (!is.null(STAB) && nrow(STAB)) {
  d <- STAB
  st_temporal <- if ("network" %in% names(d)) d[d$network == "temporal", , drop = FALSE] else d
  if (!nrow(st_temporal)) st_temporal <- NULL
}

if (!is.null(st_temporal) && nrow(st_temporal)) {
  idx <- match(paste(temporal_annot$from, temporal_annot$to),
               paste(st_temporal$from, st_temporal$to))
  temporal_annot$q05 <- st_temporal$q05[idx]
  temporal_annot$q95 <- st_temporal$q95[idx]
}

st_available <- !is.null(st_temporal) && nrow(st_temporal) > 0
if (!st_available)
  cat("\nNOTE: no percentile bands available; edges are retained on |b| only ",
      "(Table 3/S6 are then NOT comparable to the published screening).\n")

temporal_annot <- temporal_annot %>%
  mutate(
    is_self   = from == to,
    ci_excl0  = !is.na(q05) & !is.na(q95) &
      ((q05 > 0 & q95 > 0) | (q05 < 0 & q95 < 0)),
    # AUDIT: a point estimate must lie inside its own percentile band.
    inside_pi = !is.na(q05) & !is.na(q95) & weight >= q05 & weight <= q95,
    keep = if (st_available) {
      is_self | (ci_excl0 & abs(weight) >= CFG$min_abs_b)
    } else {
      is_self | (abs(weight) >= CFG$min_abs_b)   # documented fallback
    }
  ) %>%
  arrange(desc(abs(weight)))

audit <- temporal_annot %>%
  transmute(from, to,
            b = round(weight, 4), q05 = round(q05, 4), q95 = round(q95, 4),
            inside_pi, self_loop = is_self,
            flag = dplyr::case_when(
              is.na(q05) | is.na(q95) ~ "no percentile band returned",
              !inside_pi ~ "POINT ESTIMATE OUTSIDE ITS OWN 90% PI",
              TRUE ~ "ok"))
write.csv(audit, file.path(CFG$out_dir, "TableS5_stability_audit.csv"), row.names = FALSE)

cat("\n--- stability audit ---\n")
cat("edges with a percentile band        :", sum(!is.na(audit$q05)), "\n")
cat("self-loops with a percentile band   :", sum(audit$self_loop & !is.na(audit$q05)), "\n")
cat("point estimates outside their band  :",
    sum(audit$flag == "POINT ESTIMATE OUTSIDE ITS OWN 90% PI", na.rm = TRUE), "\n")

temporal_retained <- temporal_annot %>%
  filter(keep, !is_self) %>%
  transmute(from, to, from_label = LABELS[match(from, NODES)],
            to_label = LABELS[match(to, NODES)],
            b = round(weight, 3), q05 = round(q05, 3), q95 = round(q95, 3))
write.csv(temporal_retained, file.path(CFG$out_dir, "Table3_temporal_retained.csv"),
          row.names = FALSE)
cat("\nretained cross-node temporal edges:", nrow(temporal_retained),
    "of", sum(!temporal_annot$is_self), "\n")

temporal_S6 <- temporal_annot %>%
  filter(keep) %>%
  transmute(from, to, from_label = LABELS[match(from, NODES)],
            to_label = LABELS[match(to, NODES)],
            weight = round(weight, 4), q05 = round(q05, 4), q95 = round(q95, 4),
            self_loop = is_self)
write.csv(temporal_S6, file.path(CFG$out_dir, "TableS6_temporal_full.csv"),
          row.names = FALSE)
