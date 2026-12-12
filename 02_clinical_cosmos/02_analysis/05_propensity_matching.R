# 05_propensity_matching.R
# Logistic propensity-score estimation and 1:20 ATT nearest-neighbor matching
# (0.1 SD logit caliper, without replacement, random matching order, seed 20260919).

cosmos_estimate_propensity <- function(d, covariates) {
  stopifnot(
    is.data.frame(d),
    all(c("patient_id", "exposed", covariates) %in% names(d)),
    is.character(d$patient_id), !anyNA(d$patient_id), !anyDuplicated(d$patient_id),
    all(d$exposed %in% 0:1),
    !anyDuplicated(covariates), length(covariates) > 0L,
    all(complete.cases(d[c("exposed", covariates)])),
    all(vapply(d[covariates], is.numeric, logical(1))),
    all(vapply(d[covariates], function(x) all(is.finite(x)), logical(1)))
  )
  fit <- stats::glm(
    stats::reformulate(covariates, "exposed"),
    data = d,
    family = stats::binomial("logit"),
    model = FALSE, x = FALSE, y = FALSE
  )
  lp <- as.numeric(stats::predict(fit, type = "link"))
  p <- stats::plogis(lp)
  list(
    patient_id = d$patient_id,
    linear_predictor = lp,
    probability = p,
    coefficients = stats::coef(fit),
    converged = isTRUE(fit$converged),
    ready = isTRUE(fit$converged) && all(is.finite(lp)) &&
      all(is.finite(stats::coef(fit))) && all(p > 0 & p < 1) && stats::sd(lp) > 0
  )
}

cosmos_match_1to20 <- function(d, covariates, ps, caliper_sd = 0.1, seed = 20260919L) {
  stopifnot(
    requireNamespace("MatchIt", quietly = TRUE),
    requireNamespace("cobalt", quietly = TRUE),
    isTRUE(ps$ready),
    identical(d$patient_id, ps$patient_id),
    is.numeric(caliper_sd), length(caliper_sd) == 1L, is.finite(caliper_sd), caliper_sd > 0,
    length(seed) == 1L, !is.na(seed)
  )
  ord <- order(d$patient_id)
  d <- d[ord, , drop = FALSE]
  rownames(d) <- NULL
  lp <- ps$linear_predictor[ord]
  p <- ps$probability[ord]
  set.seed(as.integer(seed))
  m <- MatchIt::matchit(
    stats::reformulate(covariates, "exposed"),
    data = d,
    method = "nearest",
    distance = lp,
    estimand = "ATT",
    ratio = 20L,
    caliper = caliper_sd,
    std.caliper = TRUE,
    replace = FALSE,
    m.order = "random",
    discard = "none"
  )
  keep <- m$weights > 0
  assignment <- data.frame(
    patient_id = d$patient_id[keep],
    exposed = d$exposed[keep],
    subclass = as.character(m$subclass[keep]),
    weight = unname(m$weights[keep]),
    propensity = p[keep],
    stringsAsFactors = FALSE
  )
  bal <- cobalt::bal.tab(
    m, un = TRUE, s.d.denom = "pooled", continuous = "std", binary = "std", stats = "mean.diffs"
  )$Balance
  list(
    assignment = assignment,
    balance = bal,
    achieved_ratio = sum(assignment$exposed == 0) / sum(assignment$exposed == 1)
  )
}
