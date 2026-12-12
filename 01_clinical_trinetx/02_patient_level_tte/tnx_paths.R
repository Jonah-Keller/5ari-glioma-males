# Shared DuckDB connection, paths, and summary-table writers for scripts 04-09.
suppressPackageStartupMessages({ library(data.table); library(duckdb); library(DBI) })

.tnx_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)[1]))
source(file.path(.tnx_dir, "analysis_helpers.R"))

VOL  <- Sys.getenv("TNX_VOLUME", unset = "")
if (!nzchar(VOL) || !dir.exists(VOL)) stop("Set TNX_VOLUME to the TriNetX workspace directory", call. = FALSE)
MART <- file.path(VOL, "marts")
RES  <- Sys.getenv("TNX_TTE_OUT", unset = file.path(VOL, "results", "target_trial"))
if (!dir.exists(MART)) stop("marts not found at ", MART, "; check TNX_VOLUME", call. = FALSE)
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

LAG <- 183L; CAP <- 5475L

.con <- dbConnect(duckdb(shared_home = FALSE), dbdir = ":memory:")
.tnx_threads <- suppressWarnings(as.integer(Sys.getenv("TNX_THREADS", unset = "10")))
if (is.na(.tnx_threads) || .tnx_threads < 1L) .tnx_threads <- 10L
.tnx_mem <- trimws(Sys.getenv("TNX_MEMORY_LIMIT", unset = "8GB"))
if (!nzchar(.tnx_mem)) .tnx_mem <- "8GB"
dbExecute(.con, sprintf("SET temp_directory='%s'", gsub("'", "''", file.path(VOL, "tmp"), fixed = TRUE)))
dbExecute(.con, sprintf("SET memory_limit='%s'", gsub("'", "''", .tnx_mem, fixed = TRUE)))
dbExecute(.con, sprintf("SET threads=%d", .tnx_threads))

tnx_query    <- function(sql, ...) as.data.table(dbGetQuery(.con, sprintf(sql, ...)))
tnx_register <- function(name, dt) { duckdb_register(.con, name, as.data.frame(dt), overwrite = TRUE); invisible(name) }
tnx_mart_sql <- function(stem) sprintf("read_parquet('%s/%s_*.parquet', union_by_name=true)", MART, stem)

report <- function(step) {
  log_path <- file.path(RES, paste0(step, ".txt"))
  cat("", file = log_path)
  function(...) {
    cat(..., "\n", sep = "")
    cat(..., "\n", file = log_path, append = TRUE, sep = "")
  }
}
