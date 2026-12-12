# 04_ld_ivw.R: Multi-instrument LD-aware generalized IVW sensitivity analysis
# for cortical SRD5A1 cis-eQTLs against MVP and FinnGen R13.
#
# Uses the five conditionally independent SRD5A1 signals from MetaBrain
# cortex-EUR (de Klein et al., Supplementary Table 2) to define the instrument
# set (rs824810, rs11740537, rs508415, rs16877779, rs116711598), paired with
# marginal betas on both exposure and outcome sides and the 1000G EUR founder
# LD correlation matrix R (n = 525) via Burgess's generalized IVW:
#
#   b = (Bx' O^-1 Bx)^-1 Bx' O^-1 By ,   O = diag(Sy) %*% R %*% diag(Sy)
#
# Both unshrunk R and shrinkage-stabilized (0.5 * R + 0.5 * I) estimates are
# reported alongside the condition number kappa(R) on stdout.
#
# Inputs : data/reference/metabrain/metabrain_conditional_SRD5A.csv
#          data/reference/ld_1kgp_grch38/SRD5A1.{pgen,pvar,psam}
#          $MR_IN_DIR/harmonized_{MVP_brain,FinnGen_GBM,FinnGen_brain}.tsv
# Outputs: 04_genetics_mr/outputs/ld_ivw.csv
# Run    : Rscript 04_genetics_mr/04_ld_ivw.R
suppressPackageStartupMessages({
  library(data.table)
})

.script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(if (!is.na(.script) && nzchar(.script)) file.path(dirname(.script), "helpers", "mr_ld.R") else "04_genetics_mr/helpers/mr_ld.R")

IN_DIR <- Sys.getenv("MR_IN_DIR", repo_path("04_genetics_mr", "data_aggregates", "mr"))
OUT    <- repo_path("04_genetics_mr", "outputs")
REF    <- Sys.getenv("MR_REF_DIR", repo_path("data", "reference"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

PLINK2 <- Sys.getenv("PLINK2", unset = "plink2")

cond <- fread(file.path(REF, "metabrain", "metabrain_conditional_SRD5A.csv"))
cond <- cond[GeneSymbol == "SRD5A1"][order(QTLRank)]
cond[, rsid := tstrsplit(SNP, ":")[[3]]]
cond[, key := {
  a <- tstrsplit(SNPAlleles, "/", fixed = TRUE)
  paste(SNPChr, SNPPos, pmin(a[[1]], a[[2]]), pmax(a[[1]], a[[2]]), sep = ":")
}]
cat("[conditional instruments]\n")
print(cond[, .(QTLRank, rsid, MetaBeta, MetaSE, F = round((MetaBeta / MetaSE)^2))])

# LD matrix from 1000G EUR founder panel
pvar <- fread(file.path(REF, "ld_1kgp_grch38", "SRD5A1.pvar"), skip = "#CHROM")
setnames(pvar, c("#CHROM", "POS", "ID", "REF", "ALT"),
         c("chr", "pos", "id", "ref", "alt"), skip_absent = TRUE)
pvar[, key := paste(chr, pos, pmin(ref, alt), pmax(ref, alt), sep = ":")]
cond <- merge(cond, pvar[, .(key, panel_id = id)], by = "key", all.x = TRUE)
setorder(cond, QTLRank)
if (anyNA(cond$panel_id))
  message("[warn] not in LD panel: ",
          paste(cond[is.na(panel_id), rsid], collapse = ", "))

tmp <- tempfile()
writeLines(na.omit(cond$panel_id), paste0(tmp, ".snps"))
system(sprintf("%s --pfile %s --extract %s.snps --r-unphased square ref-based --out %s > /dev/null 2>&1",
               shQuote(PLINK2), shQuote(file.path(REF, "ld_1kgp_grch38", "SRD5A1")), tmp, tmp))
if (!file.exists(paste0(tmp, ".unphased.vcor1"))) {
  unlink(Sys.glob(paste0(tmp, "*")), force = TRUE)
  stop("plink2 produced no LD matrix")
}
ids <- fread(paste0(tmp, ".unphased.vcor1.vars"), header = FALSE)$V1
ld_mat <- as.matrix(fread(paste0(tmp, ".unphased.vcor1"), header = FALSE))
unlink(Sys.glob(paste0(tmp, "*")), force = TRUE)
dimnames(ld_mat) <- list(ids, ids)
cat("\n[LD] r among instruments (1000G EUR, n = 525)\n")
print(round(ld_mat[cond[panel_id %in% ids, panel_id], cond[panel_id %in% ids, panel_id]], 3))

# Generalized IVW per outcome
OUTCOMES <- c("MVP_brain", "FinnGen_GBM", "FinnGen_brain")

res <- rbindlist(lapply(OUTCOMES, function(o) {
  h <- fread(file.path(IN_DIR, paste0("harmonized_", o, ".tsv")))
  d <- merge(cond[, .(key, panel_id, rsid)],
             h[, .(key, ea_x, bx = beta_x, by = beta_y, sy = se_y)],
             by = "key")
  d <- d[panel_id %in% ids]
  if (nrow(d) < 2L) return(NULL)
  ld_aligned <- align_reference_ld(ld_mat, d$panel_id, d$ea_x, pvar)
  fit <- function(Rm) {
    omega     <- diag(d$sy) %*% Rm %*% diag(d$sy)
    omega_inv <- solve(omega); bx <- d$bx; by <- d$by
    v         <- as.numeric(1 / (t(bx) %*% omega_inv %*% bx))
    b         <- as.numeric(v * (t(bx) %*% omega_inv %*% by))
    c(b = b, se = sqrt(v))
  }
  fit_unshrunk <- fit(ld_aligned)
  fit_shrunk   <- fit(0.5 * ld_aligned + 0.5 * diag(nrow(ld_aligned)))
  data.table(outcome = o, k = nrow(d),
             kappa = round(kappa(ld_aligned), 1),
             OR = round(exp(fit_unshrunk[["b"]]), 3),
             lo = round(exp(fit_unshrunk[["b"]] - 1.96 * fit_unshrunk[["se"]]), 3),
             hi = round(exp(fit_unshrunk[["b"]] + 1.96 * fit_unshrunk[["se"]]), 3),
             p = signif(2 * pnorm(-abs(fit_unshrunk[["b"]] / fit_unshrunk[["se"]])), 3),
             OR_shrunk = round(exp(fit_shrunk[["b"]]), 3),
             lo_shrunk = round(exp(fit_shrunk[["b"]] - 1.96 * fit_shrunk[["se"]]), 3),
             hi_shrunk = round(exp(fit_shrunk[["b"]] + 1.96 * fit_shrunk[["se"]]), 3))
}))

cat("\n[generalized IVW: marginal betas both sides, LD-aware; kappa = condition number of R]\n")
print(res)
fwrite(res[, .(outcome, k, OR, lo, hi, p, OR_shrunk, lo_shrunk, hi_shrunk)],
       file.path(OUT, "ld_ivw.csv"))
