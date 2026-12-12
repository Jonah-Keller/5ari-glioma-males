"""02_snrna_detection.py -- Compartment-level detection and cp10k summary of
SRD5A1, SRD5A2, SRD5A3, and AR in GBM-Space snRNA-seq (E-MTAB-17183;
Supplementary Table 11, Section F).

Input : data/interim/emtab17183_gbmspace/nucleus_level.parquet
Output: 03_tissue_plausibility/data_aggregates/emtab17183_gbmspace/detection_by_compartment.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from helpers_emtab17183 import CLASS_MAP, INT, OUT, TARGETS  # noqa: E402

OUT.mkdir(parents=True, exist_ok=True)
df = pd.read_parquet(INT / "nucleus_level.parquet")
cmap = pd.read_csv(CLASS_MAP)
gmap = (cmap[(cmap["source"] == "snRNA") & (cmap["state_class"] != "non_malignant")]
        .drop_duplicates("label").set_index("label")["state_class"])

df["is_malignant"] = df["Cell_status"].astype(str).str.lower().eq("malignant")
df["state_class"] = np.where(df["is_malignant"], df["annotation_granular"].map(gmap), "non_malignant")
unmapped = df.loc[df["is_malignant"] & df["state_class"].isna(), "annotation_granular"].unique()
assert len(unmapped) == 0, f"malignant labels missing from class map: {list(unmapped)}"


def summarize_compartment(d):
    umi_sum = d["umi"].sum()
    out = {"n_nuclei": len(d)}
    for g in TARGETS:
        x = d[g].to_numpy()
        if g == "SRD5A2":
            out[f"{g}_n_det"] = int((x > 0).sum())
        out[f"{g}_det"]   = float((x > 0).mean())
        out[f"{g}_cp10k"] = float(1e4 * x.sum() / umi_sum)
    return pd.Series(out)


mal = df[df["is_malignant"]]
nonmal = df[~df["is_malignant"]]
rows = [summarize_compartment(mal).rename("malignant_all")]
for c, d in mal.groupby("state_class"):
    rows.append(summarize_compartment(d).rename(f"malignant:{c}"))
rows.append(summarize_compartment(nonmal).rename("non_malignant_all"))

comp = pd.DataFrame(rows)
comp.index.name = "compartment"
comp.to_csv(OUT / "detection_by_compartment.csv")
print(f"[done] 02_snrna_detection.py ({len(comp)} compartments x {comp.shape[1]} cols -> {OUT})")
