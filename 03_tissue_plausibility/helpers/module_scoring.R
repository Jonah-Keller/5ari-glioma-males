# Standardized per-spot pathway module scoring for spatial transcriptomics
# cohorts (Supplementary Tables 14-15) via Seurat::AddModuleScore.

suppressPackageStartupMessages({
  library(Seurat)
})

score_spots <- function(counts) {
  sigs <- list(
    hypoxia = c("VEGFA","CA9","NDRG1","SLC2A1","ADM","HILPDA","BNIP3","PGK1",
                "LDHA","ENO1","PGAM1","P4HA1","ALDOA","VEGFC"),
    mes     = c("CHI3L1","CD44","VIM","ANXA1","ANXA2","TIMP1","LGALS1","S100A11",
                "SERPINE1","CLIC1","TGFBI","EMP1","CASP1","CAST"),
    angio   = c("VEGFA","PECAM1","KDR","FLT1","ANGPT2","ESM1","CD34","VWF",
                "TEK","ENG","CDH5","PLVAP","COL4A1","NOTCH4"),
    prolif  = c("MKI67","TOP2A","PCNA","CCNB1","CDK1","CENPF","BIRC5",
                "UBE2C","CCNB2","AURKB","TYMS","RRM2","CDC20","NUSAP1")
  )
  cells <- colnames(counts)
  so <- Seurat::CreateSeuratObject(counts = counts)
  so <- Seurat::NormalizeData(so, verbose = FALSE)

  add_mod <- function(genes, nm) {
    g <- intersect(genes, rownames(so))
    if (length(g) < 3) return(setNames(rep(NA_real_, length(cells)), cells))
    so2 <- tryCatch(
      Seurat::AddModuleScore(so, features = list(g), name = nm,
                             ctrl = 100, nbin = 24, seed = 42),
      error = function(e) NULL)
    if (is.null(so2)) return(setNames(rep(NA_real_, length(cells)), cells))
    setNames(so2[[paste0(nm, "1")]][, 1], colnames(so2))[cells]
  }

  data.frame(
    barcode     = cells,
    mod_hypoxia = unname(add_mod(sigs$hypoxia, "hypoxia")),
    mod_mes     = unname(add_mod(sigs$mes,     "mes")),
    mod_angio   = unname(add_mod(sigs$angio,   "angio")),
    mod_prolif  = unname(add_mod(sigs$prolif,  "prolif")),
    row.names   = NULL,
    stringsAsFactors = FALSE
  )
}
