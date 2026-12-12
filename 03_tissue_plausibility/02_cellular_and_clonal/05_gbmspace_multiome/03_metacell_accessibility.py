"""Chromatin accessibility (ArchR gene scores) on scDORI metacells across 12
GBM-Space donors (E-MTAB-17183; Supplementary Table 11F).

Output: 03_tissue_plausibility/data_aggregates/emtab17183_gbmspace/metacell_accessibility.csv
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from helpers_emtab17183 import (CLASS_MAP, METACELL_GENESCORE_H5AD, MIN_METACELLS,  # noqa: E402
                                NEG_CTL, OUT, bh_fdr, paired_signed_rank)

OUT.mkdir(parents=True, exist_ok=True)
gs = ad.read_h5ad(METACELL_GENESCORE_H5AD)

ids = pd.Series(gs.obs_names).str.split("|", expand=True)
meta = pd.DataFrame({"annotation": ids[1].values, "donor": ids[3].values})
cmap = pd.read_csv(CLASS_MAP)
mmap = cmap[cmap["source"] == "metacell"].set_index("label")["state_class"]
meta["state_class"] = meta["annotation"].map(mmap)
keep = meta["annotation"] != "Undefined"
assert meta.loc[keep, "state_class"].notna().all(), "metacell label missing from class map"
meta["malignant"] = meta["state_class"].notna() & meta["state_class"].ne("non_malignant")

X = gs.X
Xd = X.toarray() if sp.issparse(X) else np.asarray(X)
rowsum = Xd.sum(1)

genes_needed = ["SRD5A1", "SRD5A2"] + NEG_CTL
var_set = set(gs.var_names)
gidx = {g: int(np.where(gs.var_names == g)[0][0]) for g in genes_needed if g in var_set}

arms = {
    "malignant":                    keep & meta["malignant"],
    "non_malignant":                keep & (meta["state_class"] == "non_malignant"),
    "malignant:dev_like":           keep & (meta["state_class"] == "dev_like"),
    "malignant:ac_gliosis_hypoxia": keep & (meta["state_class"] == "ac_gliosis_hypoxia"),
}

rows = []
for arm, mask in arms.items():
    for d, sub in meta[mask].groupby("donor"):
        ix = sub.index.to_numpy()
        den = rowsum[ix].sum()
        r = dict(arm=arm, donor=d, n_metacells=len(ix))
        for g, j in gidx.items():
            r[g] = 1e4 * Xd[ix, j].sum() / den
        r["negctl_floor"] = np.mean([r[g] for g in NEG_CTL if g in r])
        rows.append(r)
pb = pd.DataFrame(rows)

REPORTED_CONTRASTS = [
    ("malignant",     "SRD5A2", "SRD5A1",       "primary"),
    ("malignant",     "SRD5A2", "negctl_floor", "descriptive"),
    ("non_malignant", "SRD5A2", "SRD5A1",       "descriptive"),
]
res = []
for arm, a, b, tag in REPORTED_CONTRASTS:
    w = pb[(pb.arm == arm) & (pb.n_metacells >= MIN_METACELLS)].set_index("donor")
    if len(w) < 3:
        continue
    r = paired_signed_rank(w[a], w[b], "two-sided")
    res.append(dict(
        test=tag, arm=arm, contrast=f"{a}_vs_{b}",
        ratio_median_a_over_b=r["median_a"] / r["median_b"] if r["median_b"] else np.nan,
        **r,
    ))

# Family A BH adjustment spans two prespecified malignant accessibility contrasts:
# SRD5A2 vs SRD5A1 (primary) and SRD5A1 developmental vs hypoxic states.
wa = pb[pb.arm == "malignant:dev_like"].set_index("donor")
wb = pb[pb.arm == "malignant:ac_gliosis_hypoxia"].set_index("donor")
dd = [d for d in wa.index.intersection(wb.index)
      if wa.loc[d, "n_metacells"] >= MIN_METACELLS and wb.loc[d, "n_metacells"] >= MIN_METACELLS]
dev_vs_hypoxia_res = paired_signed_rank(wa.loc[dd, "SRD5A1"], wb.loc[dd, "SRD5A1"], "two-sided")

fam = pd.DataFrame(res)
fam["q_bh"] = np.nan
is_primary = fam["test"] == "primary"
if is_primary.any():
    fam.loc[is_primary, "q_bh"] = bh_fdr([float(fam.loc[is_primary, "p"].iloc[0]), dev_vs_hypoxia_res["p"]])[0]

fam.to_csv(OUT / "metacell_accessibility.csv", index=False)
print(f"[done] 03_metacell_accessibility.py ({len(fam)} rows -> {OUT})")
