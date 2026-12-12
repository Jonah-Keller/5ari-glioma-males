# TCGA bulk ATAC-seq (Corces et al., Science 2018; GBM n = 9, LGG n = 12):
# within-patient promoter accessibility across ACTB, SRD5A1, SRD5A3, and SRD5A2
# with paired SRD5A2 - SRD5A1 sign tests (ED7a; Supplementary Table 11G).
suppressPackageStartupMessages({
  library(here); library(data.table); library(jsonlite); library(httr)
})

HUB    <- "https://atacseq.xenahubs.net/data/"
DS     <- "TCGA_ATAC_peak_Log2Counts_dedup_promoter"
PM_URL <- "https://atacseq.xenahubs.net/download/TCGA_ATAC_peak.promoter.probeMap"
RAW    <- Sys.getenv("TCGA_ATAC_RAW", here::here("data", "reference", "tcga_atac"))
OUT    <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "tcga_atac"))
dir.create(RAW, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

GENES <- c("SRD5A1", "SRD5A2", "SRD5A3", "ACTB")
WIN   <- 2000L

xena_query <- function(q) {
  r <- POST(HUB, body = q, content_type("text/plain"), timeout(600))
  stop_for_status(r)
  fromJSON(content(r, as = "text", encoding = "UTF-8"), simplifyVector = TRUE)
}
to_edn_vector <- function(x) paste0("[", paste0('"', x, '"', collapse = " "), "]")
fetch_xena_matrix <- function(probes, samples) {
  m <- xena_query(sprintf('(fetch [{:table "%s" :columns %s :samples %s}])',
                          DS, to_edn_vector(probes), to_edn_vector(samples)))
  matrix(suppressWarnings(as.numeric(m)), nrow = length(probes),
         dimnames = list(probes, samples))
}

# 1. Probe map and primary promoter peak per gene (TSS +/- 2 kb).
pm_f <- file.path(RAW, "TCGA_ATAC_peak.promoter.probeMap")
if (!file.exists(pm_f)) download.file(PM_URL, pm_f, mode = "wb", quiet = TRUE)
pm <- fread(pm_f)
stopifnot(all(pm$chromEnd - pm$chromStart == 501L))

tss <- unique(fread(here::here("03_tissue_plausibility", "data_aggregates", "terekhanova2023",
                               "promoter_regions.csv"))[
  symbol %in% GENES, .(symbol, chrom, tss, strand)])
stopifnot(nrow(tss) == length(GENES))

peaks <- rbindlist(lapply(seq_len(nrow(tss)), function(i) {
  g <- tss[i]
  x <- pm[chrom == g$chrom & chromStart <= g$tss + WIN & chromEnd >= g$tss - WIN]
  if (!nrow(x)) return(NULL)
  x[, .(symbol = g$symbol, id,
        dist_to_tss = round(((chromStart + chromEnd) / 2 - g$tss) * g$strand))]
}))
peaks[, primary := abs(dist_to_tss) == min(abs(dist_to_tss)), by = symbol]
stopifnot(peaks[primary == TRUE, .N, by = symbol][, all(N == 1)])

# 2. GBM and LGG samples.
smp_f <- file.path(RAW, "samples.json")
if (!file.exists(smp_f)) {
  s <- xena_query(sprintf(paste0('(map :value (query {:select [:value] :from [:dataset] ',
    ':join [:field [:= :dataset.id :dataset_id] :code [:= :field.id :field_id]] ',
    ':where [:and [:= :dataset.name "%s"] [:= :field.name "sampleID"]]}))'), DS))
  write_json(s, smp_f)
}
all_s <- fromJSON(smp_f)
phen  <- fread(here::here("data", "reference", "xena_pancan",
                          "TCGA_phenotype_denseDataOnlyDownload.tsv.gz"))
smp <- data.table(sample = all_s, sample15 = substr(all_s, 1, 15))
smp <- merge(smp, phen[, .(sample15 = sample, sample_type, primary_disease = `_primary_disease`)],
             by = "sample15", all.x = TRUE)
smp <- smp[primary_disease %in% c("glioblastoma multiforme", "brain lower grade glioma")]
smp[, project := fifelse(primary_disease == "glioblastoma multiforme", "GBM", "LGG")]
smp[, patient := substr(sample, 1, 12)]
setorder(smp, project, sample)
stopifnot(nrow(smp) > 0)

# 3. Fetch primary promoter peak values and average within patient.
prim_peaks <- peaks[primary == TRUE]
tv <- fetch_xena_matrix(prim_peaks$id, smp$sample)
stopifnot(sum(is.na(tv)) == 0L)
tv_long <- as.data.table(as.table(tv))
setnames(tv_long, c("id", "sample", "value"))
tv_long <- merge(tv_long, prim_peaks[, .(id, symbol)], by = "id")
tv_long <- merge(tv_long, smp[, .(sample, patient, project)], by = "sample")

pp  <- tv_long[, .(value = mean(value)), by = .(patient, project, symbol)]
ppw <- dcast(pp, patient + project ~ symbol, value.var = "value")
setorder(ppw, project, patient)
fwrite(ppw, file.path(OUT, "per_patient_promoter.csv"))

# 4. Within-patient SRD5A2 - SRD5A1 exact sign tests (ST11G).
sign_row <- function(d, a, b, stratum) {
  delta <- d[[a]] - d[[b]]
  nz <- delta[delta != 0]
  k  <- sum(nz < 0)
  data.table(stratum, n = length(delta),
             n_negative = k, n_positive = sum(nz > 0),
             median_delta = round(median(delta), 3),
             q25 = round(quantile(delta, 0.25), 3), q75 = round(quantile(delta, 0.75), 3),
             p_sign = if (length(nz)) signif(binom.test(k, length(nz))$p.value, 4) else NA_real_)
}

res <- rbindlist(lapply(c("pooled", "GBM", "LGG"), function(sr) {
  d <- ppw[sr == "pooled" | project == sr]
  sign_row(d, "SRD5A2", "SRD5A1", sr)
}))
fwrite(res, file.path(OUT, "promoter_contrasts.csv"))
cat(sprintf("[done] 01_promoter_contrast.R (%d patients -> %s)\n", nrow(ppw), OUT))
