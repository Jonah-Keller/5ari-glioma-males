# Detection filter and abundance-matched per-subclone test for SRD5A1 across
# CNV-defined malignant subclones (Supplementary Table 13, Supplementary Fig. 3).
# Outputs: 03_tissue_plausibility/data_aggregates/clonal_srd5a1/detection_gate.csv,
#          per_subclone_tests.csv, donor_gene_summary.csv
source(here::here("03_tissue_plausibility", "02_cellular_and_clonal", "04_clonal_cnv", "helpers_clonal.R"))

COH <- fread(file.path(OUT, "cohort.csv"), colClasses = c(donor = "character"))
gate_rows <- list(); sub_rows <- list(); don_rows <- list()

for (i in seq_len(nrow(COH))) {
  set <- COH$set[i]; d <- COH$donor[i]
  cf <- donor_file(set, d, "clones.tsv.gz")
  if (!file.exists(cf)) next
  CL <- fread(cf)
  m  <- readRDS(donor_file(set, d, "counts.rds"))[, CL$cell, drop = FALSE]
  B  <- m > 0
  N  <- ncol(B)
  x_all <- Matrix::rowSums(B); D <- x_all / N
  subs  <- sort(unique(CL$subclone))
  nsub  <- as.vector(table(CL$subclone)[subs]); names(nsub) <- subs
  X <- sapply(subs, function(s) Matrix::rowSums(B[, CL$subclone == s, drop = FALSE]))
  if (is.null(dim(X))) X <- matrix(X, ncol = 1, dimnames = list(rownames(B), subs))
  Dsub <- sweep(X, 2, nsub, "/")
  R <- Dsub / D
  g <- rownames(B)
  # Exclude target and control genes from the abundance-matched background pool.
  pool <- D > 0 & !grepl("^MT-|^RPL|^RPS", g) & !g %in% NULL_POOL_EXCLUDE
  informative <- subs[nsub >= MIN_SUBCLONE]

  G <- TARGET
  if (!G %in% g) {
    gate_rows[[length(gate_rows) + 1]] <- data.table(set = set, donor = d,
      n_nuclei = N, n_pos = NA, detection_frac = NA, gate = "gene absent from matrix")
    next
  }
  xT <- x_all[G]; DT <- D[G]
  gate <- DT >= GATE_FRAC && xT >= GATE_N
  gate_rows[[length(gate_rows) + 1]] <- data.table(set = set, donor = d,
    n_nuclei = N, n_pos = xT, detection_frac = round(DT, 5),
    detection_ci_lo = round(wilson_ci(xT, N)[1], 5),
    detection_ci_hi = round(wilson_ci(xT, N)[2], 5),
    gate = ifelse(gate, "PASS", "not tested"))
  testable   <- informative[nsub[informative] * DT >= MIN_EXPECTED]
  Kt         <- length(testable)
  band       <- which(pool & abs(D - DT) <= NULL_BAND * DT)
  mB         <- length(band)
  calibrated <- mB >= MIN_BAND
  tested     <- gate && Kt >= 2 && calibrated
  thr        <- ALPHA / max(Kt, 1)
  below <- logical(0); enr <- logical(0)
  if (tested) {
    for (s in testable) {
      n_s <- nsub[s]; x_s <- X[G, s]; rT <- R[G, s]
      w <- wilson_ci(x_s, n_s)
      rb <- R[band, s]
      Pl  <- (1 + sum(rb <= rT)) / (mB + 1)
      Ph  <- (1 + sum(rb >= rT)) / (mB + 1)
      res <- quantile(rb, thr, names = FALSE)
      b   <- Pl < thr
      e   <- Ph < thr
      below <- c(below, b); enr <- c(enr, e)
      sub_rows[[length(sub_rows) + 1]] <- data.table(set = set, donor = d,
        subclone = s, n = n_s, n_pos = x_s, subclone_det = round(x_s / n_s, 5),
        subclone_det_lo = round(w[1], 5), subclone_det_hi = round(w[2], 5), r = round(rT, 4),
        r_lo = round(w[1] / DT, 4), r_hi = round(w[2] / DT, 4),
        n_matched_genes = mB, P_low = signif(Pl, 4),
        alpha_K = signif(thr, 4), below_null = b,
        enriched = e, resolution_r = round(res, 4))
    }
  }
  don_rows[[length(don_rows) + 1]] <- data.table(set = set, donor = d,
    gate = ifelse(gate, "PASS", "not tested"),
    K_testable = Kt, n_matched_genes = mB,
    tested = tested,
    n_below = if (tested) sum(below) else NA,
    all_subclones = if (tested) all(!below) else NA,
    n_enriched = if (tested) sum(enr) else NA)
}

fwrite(rbindlist(gate_rows, fill = TRUE), file.path(OUT, "detection_gate.csv"))
fwrite(rbindlist(sub_rows), file.path(OUT, "per_subclone_tests.csv"))
fwrite(rbindlist(don_rows), file.path(OUT, "donor_gene_summary.csv"))
cat(sprintf("[done] 04_detection_test.R -> %s\n", OUT))
