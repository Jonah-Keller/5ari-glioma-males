# Semantic color palette for tissue-plausibility figures across five hue
# families (magenta: SRD5A1/proliferation; olive: SRD5A2/hypoxia;
# green: AR/mesenchymal; indigo: SRD5A3/angiogenesis; grey: neutral).

PALETTE_MAGENTA <- c("#F3D0E1","#E799C1","#DA5BA2","#AA457E","#792F58","#471833","#1B0511")
PALETTE_OLIVE   <- c("#FAF178","#D2CA57","#AAA345","#878135","#625E25","#3D3A14","#1B1A05")
PALETTE_GREEN   <- c("#94F9BB","#58D58E","#45AA71","#348557","#235E3D","#113722","#04140A")
PALETTE_INDIGO  <- c("#B9C0E2","#8E99D0","#6974C0","#454CAA","#292E6C","#101234")
PALETTE_GREY    <- c("#EDEFF0","#E6E8F4","#C2C9CC","#9BA3A8","#7B8285","#595F61","#383B3D","#191B1C")

GENE_PALETTE_NM <- c(
  SRD5A1  = "#AA457E",
  SRD5A2  = "#AAA345",
  AR      = "#45AA71",
  SRD5A3  = "#454CAA"
)

MODULE_PALETTE_NM <- c(
  Proliferation = "#AA457E",
  Hypoxia       = "#AAA345",
  Mesenchymal   = "#45AA71",
  Angiogenesis  = "#454CAA",
  Vascular      = "#6974C0"
)

ramp_magenta <- function(n = 100) colorRampPalette(c("#FFFFFF", PALETTE_MAGENTA))(n)
ramp_olive   <- function(n = 100) colorRampPalette(c("#FFFFFF", PALETTE_OLIVE))(n)
ramp_green   <- function(n = 100) colorRampPalette(c("#FFFFFF", PALETTE_GREEN))(n)
ramp_indigo  <- function(n = 100) colorRampPalette(c("#FFFFFF", PALETTE_INDIGO))(n)

gene_ramp <- function(gene, n = 100) {
  switch(gene,
    SRD5A1 = ramp_magenta(n),
    SRD5A2 = ramp_olive(n),
    AR     = ramp_green(n),
    SRD5A3 = ramp_indigo(n),
    stop("Unknown gene for gene_ramp: ", gene, call. = FALSE))
}
