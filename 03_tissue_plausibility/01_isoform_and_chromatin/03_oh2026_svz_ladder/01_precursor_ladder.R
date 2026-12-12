# Paired SVZ-to-GBM expression summary and precursor ladder (Oh et al., GSE301596):
# patient-level expression by tissue group and control SVZ -> tumor-free SVZ -> GBM
# contrasts overall and by inferred sex (Supplementary Table 12A-C).
suppressPackageStartupMessages({library(here); library(data.table)})

REF <- Sys.getenv("OH2026_REF", here::here("data", "reference", "oh2026"))
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "oh2026"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

Y_GENES <- c("RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY")
FOCUS   <- c("SRD5A1", "SRD5A2", "AR")

sm <- readLines(gzfile(file.path(REF, "GSE301596_series_matrix.txt.gz")))
extract_series_field <- function(tag) gsub('"', "", strsplit(grep(paste0("^!", tag), sm, value = TRUE)[1], "\t")[[1]][-1])
meta <- data.table(title = extract_series_field("Sample_title"),
                   lib   = sub("Library name: ", "", extract_series_field("Sample_description")),
                   src   = extract_series_field("Sample_source_name_ch1"))
meta[, patient := sub("^Patient ([^,]+),.*", "\\1", title)]
# Match control SVZ before generic subventricular pattern.
meta[, tissue := fcase(grepl("^control", src, ignore.case = TRUE),        "SVZ_control",
                       grepl("subventricular", src, ignore.case = TRUE),  "SVZ_GBMpatient",
                       grepl("cortex", src, ignore.case = TRUE),          "Cortex_GBMpatient",
                       grepl("[Gg]lioblastoma", src),                     "GBM",
                       default = src)]

tpm <- fread(file.path(REF, "GSE301596_TRANSCRIPTS_PER_MILLION.tsv.gz"))
setnames(tpm, 1, "gene")

mat <- as.matrix(tpm[, -1]); rownames(mat) <- tpm$gene
d <- as.data.table(mat[rownames(mat) %in% c(FOCUS, "XIST", Y_GENES), , drop = FALSE],
                   keep.rownames = "gene")
d <- melt(d, id.vars = "gene", variable.name = "lib", value.name = "tpm")
d[, lib := as.character(lib)]
d <- merge(d, meta[, .(lib, patient, tissue)], by = "lib")
pt <- d[, .(tpm = mean(tpm)), by = .(gene, patient, tissue)]

# Section A: patient-level expression by tissue group.
expr_by_tissue <- copy(pt)[gene %in% FOCUS][
  , tissue_grp := fcase(tissue == "Cortex_GBMpatient",                        "Cortex",
                        tissue %in% c("SVZ_control", "SVZ_GBMpatient"),       "SVZ_tumor_free",
                        tissue == "GBM",                                      "GBM",
                        default = NA_character_)
][!is.na(tissue_grp),
  .(n_patients   = .N,
    median       = round(median(tpm), 2),
    q25          = round(quantile(tpm, 0.25), 2),
    q75          = round(quantile(tpm, 0.75), 2),
    pct_detected = round(100 * mean(tpm >= 1))),
  by = .(gene, tissue = tissue_grp)
][order(gene, tissue)]
fwrite(expr_by_tissue, file.path(OUT, "expression_by_tissue.csv"))

# Infer sex once per patient from Y-linked genes and XIST.
wide <- dcast(pt, patient + tissue ~ gene, value.var = "tpm")
wide[, y_sum := rowSums(.SD, na.rm = TRUE), .SDcols = intersect(Y_GENES, names(wide))]
wide[, call := fifelse(y_sum > 1 & XIST < y_sum, "Male",
               fifelse(XIST > 1 & y_sum < 1, "Female", NA_character_))]
psex <- wide[!is.na(call), .(sex = if (uniqueN(call) == 1) call[1] else NA_character_), by = patient]
pt <- merge(pt, psex[!is.na(sex)], by = "patient", all.x = TRUE)

# Sections B-C: SVZ-to-GBM precursor ladder contrasts.
CONTRASTS <- list(
  list(gene = "SRD5A1", a = "SVZ_control",    b = "SVZ_GBMpatient"),
  list(gene = "SRD5A1", a = "SVZ_GBMpatient", b = "GBM"),
  list(gene = "SRD5A1", a = "SVZ_control",    b = "GBM"),
  list(gene = "AR",     a = "SVZ_GBMpatient", b = "GBM"),
  list(gene = "AR",     a = "SVZ_control",    b = "GBM")
)

run_ladder_contrast <- function(g, a, b, sexsel = NULL) {
  x <- pt[gene == g & tissue %in% c(a, b)]
  if (!is.null(sexsel)) x <- x[sex == sexsel]
  pairable <- intersect(x[tissue == a, patient], x[tissue == b, patient])
  if (length(pairable) >= 4) {
    wd <- dcast(x[patient %in% pairable], patient ~ tissue, value.var = "tpm")
    t <- suppressWarnings(wilcox.test(wd[[b]], wd[[a]], paired = TRUE))
    data.table(gene = g, step = paste(a, "->", b), design = "paired",
               n_a = length(pairable), n_b = length(pairable),
               med_a = round(median(wd[[a]]), 2), med_b = round(median(wd[[b]]), 2),
               p = signif(t$p.value, 3))
  } else {
    A <- x[tissue == a][["tpm"]]; B <- x[tissue == b][["tpm"]]
    if (length(A) < 4 || length(B) < 4) return(NULL)
    t <- suppressWarnings(wilcox.test(B, A))
    data.table(gene = g, step = paste(a, "->", b), design = "unpaired",
               n_a = length(A), n_b = length(B),
               med_a = round(median(A), 2), med_b = round(median(B), 2),
               p = signif(t$p.value, 3))
  }
}

res <- rbindlist(lapply(CONTRASTS, function(c) run_ladder_contrast(c$gene, c$a, c$b)))
fwrite(res, file.path(OUT, "precursor_ladder.csv"))

# Omit female n = 2 control-SVZ contrasts automatically via length(A) < 4 threshold.
bysex <- rbindlist(lapply(c("SRD5A1", "AR"), function(g) {
  cs <- Filter(function(c) c$gene == g, CONTRASTS)
  rbindlist(lapply(c("Male", "Female"), function(s)
    rbindlist(lapply(cs, function(c) {
      r <- run_ladder_contrast(c$gene, c$a, c$b, sexsel = s)
      if (!is.null(r) && nrow(r)) cbind(sex = s, r) else NULL
    }))))
}))
fwrite(bysex, file.path(OUT, "precursor_ladder_by_sex.csv"))
cat(sprintf("[done] 01_precursor_ladder.R -> %s\n", OUT))
