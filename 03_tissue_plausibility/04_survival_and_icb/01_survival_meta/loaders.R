# Shared cohort loaders for Fig. 2e, Extended Data Fig. 10, and ST17 survival
# analyses (sourced by 01_meta_cox.R). Deduplicates CGGA microarray overlaps with
# CGGA-693/325 and drops TCGA-overlapping GLASS cases.
suppressPackageStartupMessages({
  library(here); library(dplyr); library(tidyr); library(readr)
})
source(here::here("03_tissue_plausibility", "helpers", "survival_contract.R"))

GENES <- c("SRD5A1", "AR")
AFFY_PROBES <- list(
  SRD5A1 = c("211538_s_at", "218410_s_at"),
  AR     = c("211110_s_at", "211621_at", "226197_at"))

load_tcga <- function() {
  D <- here::here("data", "bulk_rnaseq", "tcga")
  R <- here::here("03_tissue_plausibility", "outputs", "tcga")
  lt <- readRDS(file.path(R,"tcga_long_log2tpm.rds")) %>%
    filter(gene %in% GENES) %>% group_by(patient, gene) %>%
    summarise(log2tpm = mean(log2_tpm), .groups="drop") %>%
    pivot_wider(names_from=gene, values_from=log2tpm)
  # Restrict to TCGA-GBM clinical/subtype tables (TCGA-LGG is loaded via
  # load_tcga_lgg() for the LGG stratum). Keep TCGA-GBM cases with missing Grade.
  subt <- readRDS(file.path(D,"tcga_gbm_subtype.rds"))[,
    c("patient","Grade","IDH.status","MGMT.promoter.status")] %>%
    transmute(patient,
        grade = factor(Grade, c("G2","G3","G4")),
        idh  = factor(IDH.status, c("Mutant","WT")),
        mgmt = factor(MGMT.promoter.status, c("Unmethylated","Methylated")))
  clin <- readRDS(file.path(D,"tcga-gbm_clinical.rds"))[,
    c("submitter_id","age_at_diagnosis","days_to_death","days_to_last_follow_up","vital_status","gender")] %>%
    transmute(patient=submitter_id, age=as.numeric(age_at_diagnosis)/365.25,
        os_mo=coalesce(as.numeric(days_to_death),as.numeric(days_to_last_follow_up))/30.44,
        os_event=as.integer(vital_status=="Dead"),
        sex=factor(ifelse(gender=="female","Female",ifelse(gender=="male","Male",NA)),c("Female","Male")))
  lt %>% inner_join(subt,by="patient") %>% inner_join(clin,by="patient") %>%
    mutate(cohort="TCGA")
}

# TCGA-LGG loader for the lower-grade glioma specificity stratum (LGG).
# Kept separate from load_tcga() (GBM-only) so high-grade strata remain unchanged.
#
# Inputs:
#   data/reference/xena_pancan/tcga_pancan_androgen_log2tpm.tsv -> expression (log2 TPM)
#   data/reference/xena_pancan/Survival_SupplementalTable_S1_20171025_xena_sp -> grade, sex, age, OS
#   data/bulk_rnaseq/tcga/tcga_lgg_subtype.rds -> IDH status (TCGAbiolinks Ceccarelli-2016)
# MGMT is not in the Xena S1 table, so it is NA here and drops out of the
# covariate set for this cohort (fit_patient_cox handles per-cohort covariates).
load_tcga_lgg <- function() {
  X   <- here::here("data","reference","xena_pancan")
  SUB <- here::here("data","bulk_rnaseq","tcga","tcga_lgg_subtype.rds")
  IDS <- c(SRD5A1="ENSG00000145545", AR="ENSG00000169083")
  for (f in c(file.path(X, "tcga_pancan_androgen_log2tpm.tsv"), SUB))
    if (!file.exists(f)) stop("TCGA-LGG input missing: ", f, call. = FALSE)

  ex <- readr::read_tsv(file.path(X,"tcga_pancan_androgen_log2tpm.tsv"), show_col_types=FALSE)
  ex$ensg <- sub("\\..*$","", ex$sample)
  ex <- ex[ex$ensg %in% IDS, ]
  ex$symbol <- names(IDS)[match(ex$ensg, IDS)]
  mat <- ex %>% select(-sample,-ensg) %>%
    pivot_longer(-symbol, names_to="sample", values_to="v") %>%
    pivot_wider(names_from=symbol, values_from=v)

  sb <- readRDS(SUB)
  for (cl in c("patient","IDH.status"))
    if (!cl %in% names(sb))
      stop("TCGA-LGG subtype table lacks column '", cl, "'", call. = FALSE)
  sb <- sb %>%
    transmute(patient = as.character(patient),
      idh = factor(dplyr::recode(as.character(IDH.status),
                   "Mutant" = "Mutant", "WT" = "WT", .default = NA_character_),
                   c("Mutant","WT"))) %>%
    filter(!is.na(idh)) %>% distinct(patient, .keep_all = TRUE)

  cl <- readr::read_tsv(file.path(X,"Survival_SupplementalTable_S1_20171025_xena_sp"),
                        show_col_types=FALSE) %>%
    filter(`cancer type abbreviation` == "LGG") %>%
    transmute(sample, patient=substr(sample,1,12),
      age=suppressWarnings(as.numeric(age_at_initial_pathologic_diagnosis)),
      grade=factor(histological_grade, c("G2","G3","G4")),
      sex=factor(dplyr::recode(gender, MALE="Male", FEMALE="Female", .default=NA_character_),
                 c("Female","Male")),
      os_mo=suppressWarnings(as.numeric(OS.time))/30.44,
      os_event=suppressWarnings(as.integer(OS)))

  out <- cl %>% inner_join(mat, by="sample") %>% left_join(sb, by="patient") %>%
    filter(grepl("-01$", sample)) %>%
    transmute(patient, SRD5A1, AR, age, grade, idh,
      mgmt=factor(NA_character_, c("Unmethylated","Methylated")),
      sex, os_mo, os_event, cohort="TCGA_LGG") %>%
    filter(!is.na(os_mo), os_mo > 0, !is.na(os_event))
  out
}

# Read CGGA clinical files with CR-line-terminator handling
read_cgga_text <- function(path) {
  raw <- readLines(path, warn=FALSE)
  # Files use CR line terminators (old Mac); convert to LF before tabulating
  if (length(raw) <= 1) raw <- strsplit(paste(raw, collapse=""), "\r")[[1]]
  tmpf <- tempfile(); writeLines(raw, tmpf); on.exit(unlink(tmpf), add=TRUE)
  read.delim(tmpf, check.names=FALSE, stringsAsFactors=FALSE)
}

load_cgga_seq <- function(batch_id, tag) {
  D <- here::here("data","bulk_rnaseq","cgga")
  ex <- read.delim(file.path(D, sprintf("CGGA.mRNAseq_%d.RSEM-genes.20200506.txt", batch_id)),
                   check.names=FALSE, stringsAsFactors=FALSE)
  rownames(ex) <- ex[[1]]; ex[[1]] <- NULL
  g <- intersect(GENES, rownames(ex))
  e <- log2(t(as.matrix(ex[g,,drop=FALSE]))+1); colnames(e) <- g
  ed <- as.data.frame(e); ed$patient <- rownames(ed)
  cl <- read_cgga_text(file.path(D, sprintf("CGGA.mRNAseq_%d_clinical.20200506.txt", batch_id)))
  names(cl) <- sub(" .*","", names(cl))
  cl <- cl %>% transmute(patient=CGGA_ID, prs=PRS_type,
        age = suppressWarnings(as.numeric(Age)),
        grade = factor(recode(Grade,"WHO II"="G2","WHO III"="G3","WHO IV"="G4",.default=NA_character_), c("G2","G3","G4")),
        idh = factor(recode(IDH_mutation_status,"Mutant"="Mutant","Wildtype"="WT",.default=NA_character_),c("Mutant","WT")),
        mgmt = factor(recode(MGMTp_methylation_status,"methylated"="Methylated","un-methylated"="Unmethylated",.default=NA_character_),c("Unmethylated","Methylated")),
        sex = factor(Gender, c("Female","Male")),
        os_mo = suppressWarnings(as.numeric(OS))/30.44,
        os_event = suppressWarnings(as.integer(Censor)))
  inner_join(cl, ed, by="patient") %>% filter(prs=="Primary") %>%
    select(-prs) %>% mutate(cohort=tag)
}

load_cgga_micro <- function(dedupe_against = NULL) {
  D <- here::here("data","bulk_rnaseq","cgga","microarray")
  ex <- read.delim(file.path(D,"CGGA.mRNA_array_301_gene_level.20200506.txt"),
                   check.names=FALSE, stringsAsFactors=FALSE)
  rownames(ex) <- ex[[1]]; ex[[1]] <- NULL
  g <- intersect(GENES, rownames(ex))
  r <- range(ex[g,], na.rm=TRUE)
  e <- if (max(r,na.rm=TRUE) > 50) log2(t(as.matrix(ex[g,,drop=FALSE]))+1) else t(as.matrix(ex[g,,drop=FALSE]))
  colnames(e) <- g
  ed <- as.data.frame(e); ed$patient <- rownames(ed)
  cl <- read_cgga_text(file.path(D,"CGGA.mRNA_array_301_clinical.20200506.txt"))
  names(cl) <- sub(" .*","", names(cl))
  cl <- cl %>% transmute(patient=CGGA_ID, prs=PRS_type,
        age = suppressWarnings(as.numeric(Age)),
        grade = factor(recode(Grade,"WHO II"="G2","WHO III"="G3","WHO IV"="G4",.default=NA_character_), c("G2","G3","G4")),
        idh = factor(recode(IDH_mutation_status,"Mutant"="Mutant","Wildtype"="WT",.default=NA_character_),c("Mutant","WT")),
        mgmt = factor(recode(MGMTp_methylation_status,"methylated"="Methylated","un-methylated"="Unmethylated",.default=NA_character_),c("Unmethylated","Methylated")),
        sex = factor(Gender, c("Female","Male")),
        os_mo = suppressWarnings(as.numeric(OS))/30.44,
        os_event = suppressWarnings(as.integer(Censor)))
  out <- inner_join(cl, ed, by="patient") %>% filter(prs=="Primary") %>%
    select(-prs) %>% mutate(cohort="CGGA_microarray")
  # Dedupe against other cohorts (drop microarray rows whose CGGA_ID is in the
  # given comparator dataframes)
  if (!is.null(dedupe_against)) {
    others <- unique(unlist(lapply(dedupe_against, function(d) d$patient)))
    out <- out %>% filter(!patient %in% others)
  }
  out
}

load_rembrandt <- function() {
  D <- here::here("data","bulk_rnaseq","rembrandt")
  wanted_probes <- unlist(AFFY_PROBES)
  con <- gzfile(file.path(D,"GSE108474_REMBRANDT_GeneExpression.txt.gz"), "r"); on.exit(close(con))
  hdr <- strsplit(readLines(con, n=1), "\t")[[1]]
  rows <- list()
  while (length(line <- readLines(con, n=1)) > 0) {
    pid <- sub("\t.*","", line)
    if (pid %in% wanted_probes) rows[[pid]] <- as.numeric(strsplit(line, "\t")[[1]][-1])
    if (length(rows) == length(wanted_probes)) break
  }
  probe_mat <- do.call(rbind, rows); colnames(probe_mat) <- hdr
  gene_mat <- t(sapply(names(AFFY_PROBES), function(g) {
    pp <- intersect(AFFY_PROBES[[g]], rownames(probe_mat))
    if (!length(pp)) return(rep(NA_real_, ncol(probe_mat)))
    if (length(pp)==1) return(probe_mat[pp,])
    sub <- probe_mat[pp,]; sub[which.max(rowMeans(sub,na.rm=TRUE)),]
  }))
  rownames(gene_mat) <- names(AFFY_PROBES)
  ed <- as.data.frame(t(gene_mat)); ed$biospec <- rownames(ed)
  bsm <- read.delim(file.path(D,"GSE108474_REMBRANDT_biospecimen_mapping_GEO.txt.gz"),
                    check.names=FALSE, stringsAsFactors=FALSE)
  bsm$BIOSPECIMEN_ID <- sub("^X","", bsm$BIOSPECIMEN_ID)
  cl <- read.delim(file.path(D,"GSE108474_REMBRANDT_clinical.data.txt.gz"),
                   check.names=FALSE, stringsAsFactors=FALSE)
  cl <- cl %>% transmute(SUBJECT_ID,
        age = suppressWarnings(as.numeric(sub("-.*","", AGE_RANGE))),
        sex = factor(toupper(GENDER), c("FEMALE","MALE"), labels=c("Female","Male")),
        os_mo = suppressWarnings(as.numeric(OVERALL_SURVIVAL_MONTHS)),
        os_event = suppressWarnings(as.integer(EVENT_OS)),
        grade = factor(case_when(WHO_GRADE == "II" ~ "G2",
                                 WHO_GRADE == "III" ~ "G3",
                                 WHO_GRADE == "IV" ~ "G4",
                                 TRUE ~ NA_character_), c("G2","G3","G4")),
        idh = factor(NA_character_, c("Mutant","WT")),
        mgmt = factor(NA_character_, c("Unmethylated","Methylated")))
  ed %>% inner_join(bsm, by=c("biospec"="BIOSPECIMEN_ID")) %>%
    inner_join(cl, by="SUBJECT_ID") %>%
    transmute(patient=SUBJECT_ID, SRD5A1, AR,
              # REMBRANDT lacks IDH annotations, so it contributes to
              # grade-defined strata only (GBM, HGG, LGG).
              age, grade, idh, mgmt, sex, os_mo, os_event, cohort="REMBRANDT")
}

load_glass <- function() {
  D <- here::here("data","bulk_rnaseq","glass","processed")
  g <- read_csv(file.path(D,"glass_linked.csv"), show_col_types=FALSE) %>%
    filter(case_project != "TCGA", sample_type == "TP")
  g <- collapse_glass_aliquots(as.data.frame(g))

  g %>%
    transmute(patient = case_barcode,
              SRD5A1, AR,
              age = case_age_diagnosis_years,
              # GLASS grade column uses Roman numerals (II/III/IV)
              grade = factor(recode(as.character(grade),
                                    "II"="G2","III"="G3","IV"="G4",
                                    "2"="G2","3"="G3","4"="G4",
                                    .default=NA_character_), c("G2","G3","G4")),
              idh = factor(recode(idh_status,"IDHwt"="WT","IDHmut"="Mutant",
                                  "WT"="WT","Mutant"="Mutant",.default=NA_character_),
                           c("Mutant","WT")),
              mgmt = factor(recode(mgmt_methylation,
                                   "Methylated"="Methylated",
                                   "Unmethylated"="Unmethylated",
                                   .default=NA_character_),
                            c("Unmethylated","Methylated")),
              sex = factor(recode(case_sex,"male"="Male","female"="Female",
                                  .default=NA_character_), c("Female","Male")),
              os_mo = case_overall_survival_mo,
              os_event,
              cohort = "GLASS")
}

# Assemble deduplicated cohorts and apply STRATUM and SEX_FILTER restrictions:
#   GBM        : Grade == G4
#   GBM_IDH_WT : Grade == G4 and IDH == WT
#   HGG        : Grade in {G3, G4}
#   HGG_IDH_WT : Grade in {G3, G4} and IDH == WT
#   LGG        : Grade in {G2, G3} (includes TCGA_LGG)
load_all_cohorts <- function(stratum = NULL, sex_filter = NULL) {
  if (is.null(stratum))    stratum    <- Sys.getenv("STRATUM",    unset = "HGG_IDH_WT")
  if (is.null(sex_filter)) sex_filter <- Sys.getenv("SEX_FILTER", unset = "ALL")
  stopifnot(stratum %in% c("GBM", "GBM_IDH_WT", "HGG", "HGG_IDH_WT", "LGG"))
  stopifnot(sex_filter %in% c("ALL", "MALE", "FEMALE"))
  tcga  <- load_tcga()
  c693  <- load_cgga_seq(693, "CGGA_693")
  c325  <- load_cgga_seq(325, "CGGA_325")
  cmic  <- load_cgga_micro(dedupe_against = list(c693, c325))
  remb  <- load_rembrandt()
  glass <- load_glass()
  tlgg  <- if (stratum == "LGG") load_tcga_lgg() else NULL

  d <- bind_rows(tcga, c693, c325, cmic, remb, glass, tlgg) %>%
    filter(!is.na(os_mo), os_mo > 0, !is.na(os_event))

  d <- switch(stratum,
    GBM        = d %>% filter(grade == "G4"),
    GBM_IDH_WT = d %>% filter(grade == "G4", idh == "WT"),
    HGG        = d %>% filter(grade %in% c("G3", "G4")),
    HGG_IDH_WT = d %>% filter(grade %in% c("G3", "G4"), idh == "WT"),
    LGG        = d %>% filter(grade %in% c("G2", "G3")))

  if (sex_filter %in% c("MALE", "FEMALE")) {
    want <- c(MALE = "Male", FEMALE = "Female")[[sex_filter]]
    d <- d %>% filter(!is.na(sex), sex == want)
  }
  d
}
