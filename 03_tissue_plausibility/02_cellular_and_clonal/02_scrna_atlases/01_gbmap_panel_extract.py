"""Extract SRD5A1, SRD5A2, and AR from the GBmap integrated scRNA-seq atlas
across annotation_level_3 states (Extended Data Fig. 8b).

Output: 03_tissue_plausibility/data_aggregates/scrna_atlases/gbmap_by_state.csv
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc

H5AD = Path(os.environ.get("GBMAP_H5AD", "data/scrna_seq/gbmap/gbm_atlas.h5ad"))
OUT  = Path(os.environ.get("OUT_DIR", "03_tissue_plausibility/data_aggregates/scrna_atlases")) / "gbmap_by_state.csv"

GENES = {
    "SRD5A1": "ENSG00000145545",
    "SRD5A2": "ENSG00000277893",
    "AR":     "ENSG00000169083",
}
PLOT_STATES = {
    "AC-like", "OPC-like", "NPC-like", "MES-like",
    "TAM-BDM", "TAM-MG", "Oligodendrocyte",
}

A = sc.read_h5ad(H5AD, backed="r")

gene_idx = {}
for sym, ensg in GENES.items():
    if sym in A.var_names:
        gene_idx[sym] = A.var_names.get_loc(sym)
    elif ensg in A.var_names:
        gene_idx[sym] = A.var_names.get_loc(ensg)
    else:
        raise KeyError(f"{sym} ({ensg}) not in var_names")

mask = A.obs["annotation_level_3"].isin(PLOT_STATES).to_numpy()
obs = A.obs.loc[mask, ["annotation_level_3"]].copy()
for sym, ix in gene_idx.items():
    X = A.X[mask, ix]
    obs[sym] = np.asarray(X.toarray()).ravel() if hasattr(X, "toarray") else np.asarray(X).ravel()

g = obs.groupby("annotation_level_3", observed=True)
n_per = g.size()
rows = [
    pd.DataFrame({
        "stratum":     n_per.index.astype(str),
        "gene":        sym,
        "n_cells":     n_per.values,
        "pct_expr":    g[sym].apply(lambda v: (v > 0).mean()).values * 100.0,
        "mean_expr":   g[sym].mean().values,
    })
    for sym in GENES
]
out = pd.concat(rows, ignore_index=True)
OUT.parent.mkdir(parents=True, exist_ok=True)
out.to_csv(OUT, index=False)
print(f"[done] 01_gbmap_panel_extract.py -> {OUT} ({len(out)} rows)")
