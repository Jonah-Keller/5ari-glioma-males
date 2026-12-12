"""01_snrna_extract.py -- Streaming extraction of SRD5A1, SRD5A2, SRD5A3, AR
counts, UMI totals, and obs annotations from the 1.03M-nucleus GBM-Space
snRNA-seq matrix (E-MTAB-17183, de Jong et al., Nature 2026).

Output: data/interim/emtab17183_gbmspace/nucleus_level.parquet
"""
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from helpers_emtab17183 import (INT, SNRNA, TARGETS, extract_columns_csr,  # noqa: E402
                                read_index, read_obs_column, x_encoding)

INT.mkdir(parents=True, exist_ok=True)
OBS_COLS = ["donor_id", "sample", "Cell_status", "cell_status",
            "annotation_coarse", "annotation_granular"]

t0 = time.time()
with h5py.File(SNRNA, "r") as f:
    cands = ["X"] + [f"layers/{k}" for k in f.get("layers", {}).keys()] + (
        ["raw/X"] if "raw" in f else [])
    use = None
    for k in cands:
        enc, _ = x_encoding(f, k)
        if "csr" not in enc:
            continue
        dat = f[k]["data"][:2_000_000]
        if float(np.mean(np.abs(dat - np.round(dat)) > 1e-6)) == 0.0:
            use = k
            break
    if use is None:
        sys.exit("No integer CSR count matrix found in GBM_space_snRNA.h5ad.")

    var_grp = "raw/var" if use == "raw/X" else "var"
    vidx = read_index(f, var_grp)
    vsym = None
    if "SYMBOL" in f[var_grp]:
        g = f[var_grp]["SYMBOL"]
        if isinstance(g, h5py.Group):
            cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g["categories"][:]], dtype=object)
            vsym = cats[g["codes"][:]]
        else:
            vsym = np.array([x.decode() if isinstance(x, bytes) else x for x in g[:]], dtype=object)
    names = vsym if vsym is not None else vidx

    pos = {}
    for gname in TARGETS:
        hit = np.where(names == gname)[0]
        if len(hit) == 0:
            hit = np.where(vidx == gname)[0]
        pos[gname] = int(hit[0]) if len(hit) else None
    missing = [g for g, p in pos.items() if p is None]
    if missing:
        sys.exit(f"Target genes missing from var: {missing}")

    mat, rsum = extract_columns_csr(f, [pos[g] for g in TARGETS], key=use)
    obs = pd.DataFrame({c: read_obs_column(f, c) for c in OBS_COLS if c in f["obs"]})

df = obs.rename(columns={"cell_status": "Cell_status"})
df["umi"] = rsum
for j, g in enumerate(TARGETS):
    df[g] = mat[:, j]

df.to_parquet(INT / "nucleus_level.parquet", index=False)
print(f"[done] 01_snrna_extract.py ({len(df):,} nuclei x {len(TARGETS)} targets, {time.time() - t0:.0f} s)")
