# Shared hierarchy checks and donor-clustered CR2 extraction. No data access.
check_hierarchy <- function(d) {
  d <- as.data.frame(d)
  needed <- c('donor', 'sample')
  if (!all(needed %in% names(d))) stop('Explicit donor and sample IDs are required')
  if (anyNA(d[needed]) || any(!nzchar(as.character(d$donor))) || any(!nzchar(as.character(d$sample))))
    stop('Missing donor/sample identity')
  mapping <- unique(d[needed])
  if (anyDuplicated(mapping$sample)) stop('A sample maps to more than one donor')
  invisible(mapping)
}

# Donor-clustered CR2/Satterthwaite extraction from a fitted REML model.
section_cr2_inference <- function(model, donor) {
  ct <- clubSandwich::coef_test(model, vcov='CR2', cluster=donor, test='Satterthwaite')
  ci <- clubSandwich::conf_int(model, vcov='CR2', cluster=donor, test='Satterthwaite')
  data.frame(effect=tanh(ct$beta), lo=tanh(ci$CI_L), hi=tanh(ci$CI_U),
             p=ct$p_Satt, se_z=ct$SE, df=ct$df_Satt,
             inference_status=ifelse(ct$df_Satt<4, 'low_effective_df', 'estimable'))
}
