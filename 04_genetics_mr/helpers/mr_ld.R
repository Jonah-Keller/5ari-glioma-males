# Shared repo-root helper and PLINK2 LD orientation for 04_genetics_mr.

repo_path <- function(...) {
  d <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  while (!file.exists(file.path(d, ".here")) && dirname(d) != d) d <- dirname(d)
  file.path(d, ...)
}

# PLINK must be invoked with --r-unphased square ref-based. Orient its
# reference-allele correlations to the effect alleles used for BOTH betas.
align_reference_ld <- function(R, panel_ids, effect_alleles, pvar) {
  stopifnot(!anyDuplicated(panel_ids), length(panel_ids) == length(effect_alleles),
            all(panel_ids %in% rownames(R)), all(panel_ids %in% colnames(R)))
  p <- pvar[match(panel_ids, pvar$id), ]
  ea <- toupper(effect_alleles)
  signs <- ifelse(ea == toupper(p$ref), 1,
                  ifelse(ea == toupper(p$alt), -1, NA_real_))
  if (anyNA(signs)) stop("LD panel alleles do not match exposure effect alleles")
  aligned <- R[panel_ids, panel_ids, drop = FALSE] * outer(signs, signs)
  if (any(!is.finite(aligned)) || !isSymmetric(aligned, tol = 1e-7) ||
      any(abs(diag(aligned) - 1) > 1e-7)) stop("Invalid LD correlation matrix")
  chol(aligned) # Fail explicitly if the matrix cannot support this estimator.
  aligned
}
