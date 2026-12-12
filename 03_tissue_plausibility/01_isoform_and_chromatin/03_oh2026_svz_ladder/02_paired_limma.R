# Paired SVZ-to-GBM empirical Bayes limma-trend model (Oh et al., GSE301596)
# on per-patient log2(GBM + 1) - log2(SVZ + 1) differences, stratified by
# inferred sex with a sex-by-tissue interaction test (Supplementary Table 12D).
suppressPackageStartupMessages({library(here); library(data.table); library(limma)})

REF <- Sys.getenv("OH2026_REF", here::here("data", "reference", "oh2026"))
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "oh2026"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

FOCUS <- c("SRD5A1", "AR")

sm <- readLines(gzfile(file.path(REF, "GSE301596_series_matrix.txt.gz")))
extract_series_field <- function(tag) gsub('"', "", strsplit(grep(paste0("^!", tag), sm, value = TRUE)[1], "\t")[[1]][-1])
meta <- data.table(title = extract_series_field("Sample_title"),
                   lib   = sub("Library name: ", "", extract_series_field("Sample_description")),
                   src   = extract_series_field("Sample_source_name_ch1"))
meta[, patient := sub("^Patient ([^,]+),.*", "\\1", title)]
meta[, tissue := fcase(!grepl("^control", src, ignore.case = TRUE) &
                       grepl("subventricular", src, ignore.case = TRUE), "SVZ",
                       grepl("[Gg]lioblastoma", src),                    "GBM",
                       default = "other")]

tpm <- fread(file.path(REF, "GSE301596_TRANSCRIPTS_PER_MILLION.tsv.gz"))
setnames(tpm, 1, "gene"); tpm <- tpm[!duplicated(gene)]
tpm_mat <- as.matrix(tpm[, -1]); rownames(tpm_mat) <- tpm$gene
sample_meta <- meta[match(colnames(tpm_mat), lib)]

sexcall <- {
  y <- colSums(tpm_mat[intersect(c("RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY"), rownames(tpm_mat)), , drop = FALSE])
  s <- fifelse(y > 1 & tpm_mat["XIST", ] < y, "Male", fifelse(tpm_mat["XIST", ] > 1 & y < 1, "Female", NA))
  data.table(patient = sample_meta$patient, s)[!is.na(s)][
    , .(sex = if (uniqueN(s) == 1) s[1] else NA_character_), by = patient][!is.na(sex)]
}

log2_mat <- log2(tpm_mat + 1)
average_by_patient <- function(ti) {
  cols <- which(sample_meta$tissue == ti)
  sapply(split(cols, sample_meta$patient[cols]), function(i) rowMeans(log2_mat[, i, drop = FALSE]))
}
svz_mat <- average_by_patient("SVZ"); gbm_mat <- average_by_patient("GBM")
pats <- intersect(colnames(svz_mat), colnames(gbm_mat))
diff_mat <- gbm_mat[, pats] - svz_mat[, pats]
keep <- rowMeans(tpm_mat[, sample_meta$tissue %in% c("SVZ", "GBM")] > 0) >= 0.8
diff_mat <- diff_mat[keep[rownames(diff_mat)], ]

# Sex-stratified models and sex-by-tissue interaction.
patient_sex <- sexcall[match(colnames(diff_mat), patient), sex]
ok <- !is.na(patient_sex)
design_interaction <- model.matrix(~ sex, data.frame(sex = factor(patient_sex[ok], c("Male", "Female"))))
colnames(design_interaction) <- c("Male", "Female_vs_Male")
fit_interaction <- eBayes(lmFit(diff_mat[, ok], design_interaction), trend = TRUE)
male  <- data.table(gene = rownames(diff_mat), topTable(fit_interaction, coef = "Male", number = Inf, sort.by = "none"))
inter <- data.table(gene = rownames(diff_mat), topTable(fit_interaction, coef = "Female_vs_Male", number = Inf, sort.by = "none"))

design_by_sex <- model.matrix(~ 0 + sex, data.frame(sex = factor(patient_sex[ok], c("Male", "Female"))))
fit_by_sex <- eBayes(lmFit(diff_mat[, ok], design_by_sex), trend = TRUE)
fem <- data.table(gene = rownames(diff_mat), topTable(fit_by_sex, coef = "sexFemale", number = Inf, sort.by = "none"))

out <- merge(
  merge(male[gene %in% FOCUS, .(gene, male_log2FC = round(logFC, 2), male_FDR = signif(adj.P.Val, 3))],
        fem[gene %in% FOCUS,  .(gene, female_log2FC = round(logFC, 2), female_FDR = signif(adj.P.Val, 3))],
        by = "gene"),
  inter[gene %in% FOCUS, .(gene, interaction_log2FC = round(logFC, 2),
                           interaction_P = signif(P.Value, 3),
                           interaction_FDR = signif(adj.P.Val, 3))],
  by = "gene"
)
fwrite(out, file.path(OUT, "paired_limma_sex.csv"))
cat(sprintf("[done] 02_paired_limma.R (%d genes x %d paired patients -> %s)\n", nrow(diff_mat), sum(ok), OUT))
