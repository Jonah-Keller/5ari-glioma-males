"""helpers_emtab17183.py -- Shared paths, gene constants, h5py readers, and
donor-paired tests for the E-MTAB-17183 GBM-Space multiome arm.
"""
import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import stats

ROOT = next(p for p in Path(__file__).resolve().parents if (p / ".here").exists())
RAW  = ROOT / "data" / "scrna_seq" / "emtab17183_gbmspace"
INT  = ROOT / "data" / "interim" / "emtab17183_gbmspace"
OUT  = Path(os.environ.get("OUT_DIR", str(ROOT / "03_tissue_plausibility" / "data_aggregates" / "emtab17183_gbmspace")))
CLASS_MAP = ROOT / "03_tissue_plausibility" / "data_aggregates" / "emtab17183_gbmspace" / "state_class_map.csv"

SNRNA = RAW / "GBM_space_snRNA.h5ad"
METACELL_GENESCORE_H5AD = RAW / "genescore_metacell_scdori_11_03_24.h5ad"

SEED          = 42
TARGETS       = ["SRD5A1", "SRD5A2", "SRD5A3", "AR"]
NEG_CTL       = ["ALB", "INS", "KRT14", "CDX2", "DEFA5", "MYOD1", "HBB", "AMY2A"]
MIN_METACELLS = 3


def read_obs_column(f, col):
    """Read one obs column from an open h5py File, decoding categoricals and strings."""
    g = f["obs"][col]
    if isinstance(g, h5py.Group):
        codes = g["codes"][:]
        cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g["categories"][:]], dtype=object)
        return pd.Series(np.where(codes >= 0, cats[np.clip(codes, 0, None)], None), dtype=object)
    v = g[:]
    if v.dtype.kind in ("S", "O"):
        v = np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object)
    return pd.Series(v)


def read_index(f, group):
    g = f[group]
    key = g.attrs.get("_index", "_index")
    v = g[key][:]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object)


def x_encoding(f, key="X"):
    g = f[key]
    if isinstance(g, h5py.Dataset):
        return "dense", g.shape
    return g.attrs.get("encoding-type", "?"), tuple(g.attrs.get("shape", ()))


def extract_columns_csr(f, col_idx, key="X", chunk=50_000):
    """Row-chunked pass over a CSR matrix returning requested columns and row sums."""
    g = f[key]
    indptr = g["indptr"]
    n = len(indptr) - 1
    col_idx = np.asarray(col_idx)
    lut = -np.ones(int(g.attrs["shape"][1]), dtype=np.int64)
    lut[col_idx] = np.arange(len(col_idx))
    out = np.zeros((n, len(col_idx)), dtype=np.float32)
    rsum = np.zeros(n, dtype=np.float64)
    for s in range(0, n, chunk):
        e = min(n, s + chunk)
        p = indptr[s:e + 1]
        ind = g["indices"][p[0]:p[-1]]
        dat = g["data"][p[0]:p[-1]]
        rows = np.repeat(np.arange(s, e), np.diff(p))
        cs = np.concatenate([[0.0], np.cumsum(dat, dtype=np.float64)])
        rsum[s:e] = cs[p[1:] - p[0]] - cs[p[:-1] - p[0]]
        hit = lut[ind] >= 0
        out[rows[hit], lut[ind[hit]]] = dat[hit]
    return out, rsum


def paired_signed_rank(a, b, alternative):
    """Donor-paired Wilcoxon signed-rank matching R's wilcox.test(paired=TRUE)."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    ok = ~np.isnan(a) & ~np.isnan(b)
    a, b = a[ok], b[ok]
    d = a - b
    n = len(d)
    if alternative == "greater":
        n_pred = int(np.sum(d > 0))
    elif alternative == "less":
        n_pred = int(np.sum(d < 0))
    else:
        n_pred = int(max(np.sum(d > 0), np.sum(d < 0)))
    nz = d[d != 0]
    if len(nz) < 3:
        p = np.nan
    else:
        method = "exact" if len(np.unique(np.abs(nz))) == len(nz) else "approx"
        p = stats.wilcoxon(nz, alternative=alternative, method=method).pvalue
    return dict(
        n_donor=n,
        n_pred_direction=n_pred,
        median_a=float(np.median(a)) if n else np.nan,
        median_b=float(np.median(b)) if n else np.nan,
        median_diff=float(np.median(d)) if n else np.nan,
        p=float(p) if p == p else np.nan,
    )


def bh_fdr(p):
    """Benjamini-Hochberg FDR matching R's p.adjust(method='BH'); NaN preserved."""
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.any():
        q[ok] = stats.false_discovery_control(p[ok], method="bh")
    return q
