# CNV confirmation of malignant nuclei and deterministic Ward.D2 subclone
# partitioning on inferCNV arm scores for 04_detection_test.R.
# Output: data/interim/clonal_srd5a1/<set>__<donor>__clones.tsv.gz
source(here::here("03_tissue_plausibility", "02_cellular_and_clonal", "04_clonal_cnv", "helpers_clonal.R"))

COH <- fread(file.path(OUT, "cohort.csv"), colClasses = c(donor = "character"))

for (i in seq_len(nrow(COH))) {
  set <- COH$set[i]; d <- COH$donor[i]
  f <- donor_file(set, d, "armscores.tsv.gz")
  if (!file.exists(f)) next
  A <- fread(f); cells <- fread(donor_file(set, d, "cells.tsv.gz"))
  A <- merge(cells[, .(cell, role)], A, by = "cell")
  arms <- setdiff(names(A), c("cell", "role"))
  X <- as.matrix(A[, ..arms])
  isref <- A$role == "reference"; iscand <- A$role == "candidate"
  refmean <- colMeans(X[isref, , drop = FALSE])
  cons <- colMeans(X[iscand, , drop = FALSE]) - refmean
  Xc <- sweep(X, 2, refmean)
  p <- as.vector(Xc %*% cons) / sum(cons^2)
  thr <- quantile(p[isref], CONFIRM_Q)
  confirmed <- iscand & p > thr
  frac <- sum(confirmed) / sum(iscand)
  delta <- DELTA_FRAC * max(abs(cons))
  if (frac < GATE_M_FRAC) next

  C <- A[confirmed]; Y <- Xc[confirmed, , drop = FALSE]
  hc <- hclust(dist(Y), method = "ward.D2")
  best <- 1L; best_cl <- rep(1L, nrow(Y))
  for (k in K_RANGE) {
    cl <- cutree(hc, k)
    sz <- tabulate(cl, k)
    mu <- apply(Y, 2, function(v) tapply(v, cl, mean))
    pr <- combn(k, 2)
    pdiff <- apply(pr, 2, function(ab) max(abs(mu[ab[1], ] - mu[ab[2], ])))
    if (all(sz >= MIN_SUBCLONE) && all(pdiff >= delta)) {
      best <- k; best_cl <- cl
    }
  }
  o <- order(-tabulate(best_cl, best))
  C[, subclone := paste0("S", match(best_cl, o))]
  fwrite(C[, .(cell, subclone)], donor_file(set, d, "clones.tsv.gz"), sep = "\t")
}
cat("[done] 03_confirm_and_subclones.R\n")
