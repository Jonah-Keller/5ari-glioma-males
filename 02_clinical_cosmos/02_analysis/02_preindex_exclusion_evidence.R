# 02_preindex_exclusion_evidence.R
# Classify qualifying exclusion records relative to the index date.
# Strictly earlier records exclude; same-day records do not.
# Undated records or records with unknown qualification are flagged as uncertain.
cosmos_preindex_exclusion_evidence <- function(date, index, qualified) {
  stopifnot(
    inherits(date, "Date"), inherits(index, "Date"), is.logical(qualified),
    length(date) == length(index), length(date) == length(qualified)
  )
  prior <- !is.na(date) & !is.na(index) & date < index
  possible <- is.na(date) | is.na(index) | prior
  data.frame(
    positive = prior & qualified %in% TRUE,
    uncertain = possible & (is.na(qualified) | (!qualified %in% FALSE & (is.na(date) | is.na(index))))
  )
}
