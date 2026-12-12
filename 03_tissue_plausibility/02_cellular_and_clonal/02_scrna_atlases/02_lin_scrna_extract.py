"""Extract per-cell-type SRD5A1, SRD5A2, and AR summaries from the Lin et al.
glioma scRNA-seq atlas (Extended Data Fig. 8c).

Input : $LIN2026_DIR/scRNA-seq.zip
Output: 03_tissue_plausibility/data_aggregates/scrna_atlases/lin_by_celltype.csv
"""
import os
import sys
import zipfile
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd

WORK_DIR  = Path(os.environ.get("LIN2026_DIR", "data/reference/lin2026_zenodo"))
UNZIP_DIR = WORK_DIR / "extracted"
OUT_DIR   = Path(os.environ.get("OUT_DIR", "03_tissue_plausibility/data_aggregates/scrna_atlases"))
OUT_CSV   = OUT_DIR / "lin_by_celltype.csv"

GENES_OF_INTEREST = ["SRD5A1", "SRD5A2", "AR"]
PLOT_CELLTYPES = {
    "AC-like", "OPC-like", "NPC-like", "MES-like",
    "TAM1", "TAM2", "TAM3", "TAM4", "Monocytes", "Oligodendrocyte",
}

z = WORK_DIR / "scRNA-seq.zip"
if not z.exists():
    sys.exit(f"{z} not found. Stage the Lin et al. scRNA-seq Zenodo archive first.")
sc_dir = UNZIP_DIR / "scRNA-seq"
if not (sc_dir.exists() and any(sc_dir.iterdir())):
    sc_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(z) as zf:
        zf.extractall(sc_dir)

sc_h5ads = sorted(sc_dir.rglob("*.h5ad"))
if not sc_h5ads:
    sys.exit(f"No .h5ad files found under {sc_dir}.")

rows = []
for h in sc_h5ads:
    a = ad.read_h5ad(h)
    ct_col = next(
        (c for c in ["cell_type", "celltype", "minor_cell_type", "major_cell_type", "CellType"]
         if c in a.obs.columns),
        None,
    )
    if ct_col is None:
        sys.exit(f"No cell-type column found in {h.name}.")

    var_names = a.var.index.astype(str)
    sym_col = next(
        (c for c in ["feature_name", "gene_symbol", "symbol", "gene_short_name"]
         if c in a.var.columns),
        None,
    )
    sym_lookup = a.var[sym_col].astype(str) if sym_col else var_names

    idx_for_gene = {}
    for g in GENES_OF_INTEREST:
        matches = np.where(sym_lookup == g)[0]
        if len(matches):
            idx_for_gene[g] = int(matches[0])
        else:
            matches2 = np.where(var_names == g)[0]
            if len(matches2):
                idx_for_gene[g] = int(matches2[0])

    X = a.X.tocsc() if hasattr(a.X, "tocsc") else a.X
    obs = pd.DataFrame({"cell_type": a.obs[ct_col].astype(str).values})
    keep = obs["cell_type"].isin(PLOT_CELLTYPES).to_numpy()
    obs = obs.loc[keep].reset_index(drop=True)
    for g, ix in idx_for_gene.items():
        col = X[keep, ix]
        obs[g] = np.asarray(col.todense()).ravel() if hasattr(col, "todense") else np.asarray(col).ravel()

    for ct, grp in obs.groupby("cell_type", sort=False, observed=True):
        n_cells = len(grp)
        for g in GENES_OF_INTEREST:
            if g not in grp.columns:
                continue
            vals = grp[g].to_numpy(dtype=float)
            rows.append({
                "cell_type": ct,
                "gene":      g,
                "n_cells":   int(n_cells),
                "mean_expr": float(np.mean(vals)),
                "pct_expr":  float(np.mean(vals > 0) * 100.0),
            })

OUT_DIR.mkdir(parents=True, exist_ok=True)
out_df = pd.DataFrame(rows, columns=["cell_type", "gene", "n_cells", "mean_expr", "pct_expr"])
out_df.to_csv(OUT_CSV, index=False)
print(f"[done] 02_lin_scrna_extract.py -> {OUT_CSV} ({len(out_df)} rows)")
