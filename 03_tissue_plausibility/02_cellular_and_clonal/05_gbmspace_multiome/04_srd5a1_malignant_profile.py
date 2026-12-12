"""Within-donor, 1:1 UMI-depth-matched transcriptional profiling of SRD5A1+ and
AR+ malignant GBM nuclei in GBM-Space snRNA-seq (E-MTAB-17183; ST16).

Outputs (03_tissue_plausibility/data_aggregates/emtab17183_gbmspace/):
  srd5a1_pos_neg_matching_qc.csv      ST16 Section A
  srd5a1_pos_neg_states.csv           ST16 Section B
  srd5a1_pos_neg_targeted_panel.csv   ST16 Section E
  srd5a1_pos_neg_programs.csv         ST16 Section D
  ar_and_doublepos_states.csv         ST16 Section C
"""
import csv
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import special, stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from helpers_emtab17183 import (CLASS_MAP, INT, OUT, RAW, SEED, SNRNA, bh_fdr,  # noqa: E402
                                paired_signed_rank, read_index)

CALIPER_LOG10     = 0.05   # +/- ~12% background UMI
MIN_MEAN_DET      = 0.01   # >= 1% mean detection across donors in either matched arm
PSEUDOCOUNT_CP10K = 0.1    # CP10k pseudocount for donor log2FC
CHUNK_ROWS        = 50_000

# 11 targeted glioblastoma-state & 5AR markers reported in ST16 Section E
TARGETED_PANEL = {
    "Androgen / 5AR": ["SRD5A3"],
    "GBM states / Prolif": [
        "PDGFRA", "OLIG1", "OLIG2", "SOX2", "EGFR",
        "VIM", "CD44", "SERPINE1", "VEGFA", "HILPDA",
    ],
}

# 16 curated biological programs tested with BH correction; ST16D reports ST16_D_PROGRAMS.
PROGRAMS = {
    "Neftel_OPC": ["PDGFRA", "OLIG1", "OLIG2", "SOX10", "CSPG4", "PCDH15", "PTPRZ1", "GPR17", "BCAN", "OMG", "PLP1", "LHFPL3", "TNR", "LUZP2", "VCAN", "NXPH1", "CNTN1", "DLL3", "NEU4", "NKX2-2"],
    "Neftel_NPC": ["DCX", "STMN2", "STMN1", "SOX4", "SOX11", "TUBB3", "MYT1L", "DLX5", "DLX6-AS1", "ASCL1", "DLL1", "HES6", "ELAVL4", "MAP2", "NCAM1", "DPYSL3", "CD24", "BTG2", "RND3", "PAK3"],
    "Neftel_AC": ["SLC1A3", "GFAP", "AQP4", "CLU", "S100B", "ALDOC", "CST3", "ATP1A2", "GJA1", "SPARCL1", "BCAN", "NDRG2", "MLC1", "HOPX", "EDNRB", "FGFR3", "SOX9", "ID3", "ID4", "FABP7"],
    "Neftel_MES_hypoxia": ["CD44", "VIM", "CHI3L1", "SERPINE1", "VEGFA", "HILPDA", "ADM", "LDHA", "ENO1", "PGK1", "BNIP3", "NDRG1", "NAMPT", "ANXA1", "ANXA2", "FN1", "TGFBI", "PDPN", "SOD2", "MT2A"],
    "Cell_cycle_G1S": ["MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7", "PCNA", "TYMS", "RRM1", "RRM2", "UNG", "GINS2", "CLSPN", "HELLS", "RFC3", "POLA1", "CHAF1B", "BRIP1", "E2F1", "CDC6"],
    "Cell_cycle_G2M": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "BIRC5", "UBE2C", "NUSAP1", "TPX2", "AURKA", "AURKB", "CENPF", "CENPE", "DLGAP5", "KIF11", "KIF20B", "KIF23", "HMMR", "BUB1", "NDC80"],
    "Cholesterol_biosynth": ["HMGCR", "HMGCS1", "MVK", "PMVK", "MVD", "IDI1", "FDPS", "FDFT1", "SQLE", "LSS", "CYP51A1", "MSMO1", "NSDHL", "HSD17B7", "EBP", "SC5D", "DHCR7", "DHCR24", "SREBF2", "LDLR", "INSIG1"],
    "Fatty_acid_lipid_metab": ["SREBF1", "ACACA", "FASN", "SCD", "ACSL3", "ACSL4", "ACSL1", "ELOVL2", "ELOVL5", "ELOVL6", "FADS1", "FADS2", "ACLY", "ACSS2", "CPT1A", "HADHA", "HADHB", "FABP5", "FABP7", "CD36", "PLIN2"],
    "OxPhos_mitochondrial": ["NDUFA4", "NDUFB8", "NDUFS2", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "COX6C", "COX7C", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5PO", "CYC1", "VDAC1", "CS", "IDH3A", "MDH2", "OGDH"],
    "Glycolysis": ["HK2", "GPI", "PFKP", "ALDOA", "ALDOC", "TPI1", "GAPDH", "PGK1", "PGAM1", "ENO1", "ENO2", "PKM", "LDHA", "SLC2A1", "SLC2A3", "PDK1", "PFKFB3", "PFKFB4"],
    "Interferon_antigen": ["STAT1", "IRF1", "IRF7", "ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "OAS2", "BST2", "B2M", "HLA-A", "HLA-B", "HLA-C", "HLA-DRA", "HLA-DRB1", "CD74", "TAP1", "PSMB8", "PSMB9"],
    "Androgen_responsive_canonical": ["AR", "FKBP5", "NDRG1", "KLK2", "KLK3", "TMPRSS2", "NKX3-1", "SLC45A3", "ACSL3", "ELOVL5", "FASN", "SCD", "STEAP1", "STEAP2", "BMPR1B", "ZBTB16", "SNAI2", "MAF", "PMEPA1", "ELL2"],
    "Synaptic_neuronal": ["SYT1", "SNAP25", "GRIA2", "GRIA4", "GRIN2B", "NRXN1", "NRXN3", "NLGN1", "NLGN3", "SYN1", "SYP", "DLG4", "GABRB1", "GABRG2", "KCND2", "SCN2A", "CAMK2A", "MAPT", "RBFOX3", "CNTNAP2"],
    "Myelination_oligo": ["MBP", "PLP1", "MOG", "MAG", "MOBP", "CNP", "CLDN11", "ERMN", "OPALIN", "TF", "UGT8", "FA2H", "GAL3ST1", "MYRF", "SOX10", "NKX6-2"],
    "EMT_ECM_invasion": ["FN1", "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2", "SPARC", "POSTN", "LOX", "LOXL2", "MMP2", "MMP14", "TIMP1", "ITGA5", "ITGB1", "CDH2", "SNAI2", "ZEB1", "TWIST1", "THBS1"],
    "ER_stress_UPR": ["HSPA5", "HSP90B1", "DDIT3", "ATF4", "ATF6", "XBP1", "ERN1", "EIF2AK3", "HERPUD1", "PDIA4", "PDIA6", "CALR", "CANX", "DNAJB9", "MANF", "HYOU1"],
}

# BH FDR (donor_q_ttest, gsea_q_mwu) is computed across the full 16-program
# hallmark/state panel above before tabulating the 9 programs reported in ST16D.
ST16_D_PROGRAMS = {
    "Neftel_OPC", "Neftel_MES_hypoxia", "Glycolysis", "Cell_cycle_G1S",
    "Myelination_oligo", "EMT_ECM_invasion", "ER_stress_UPR",
    "Neftel_NPC", "Synaptic_neuronal",
}


def load_donor_sex():
    sex = {}
    with open(RAW / "E-MTAB-17183.sdrf.txt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d = r.get("Characteristics[individual]", "").strip()
            s = r.get("Characteristics[sex]", "").strip().lower()
            if d and s:
                sex[d] = s
    return sex


def match_1to1_within_group(pos_idx, pos_x, neg_idx, neg_x, caliper, rng):
    """Exact 1:1 nearest-neighbor matching without replacement on 1D scalar x
    within caliper, processing positives in seeded random order."""
    if len(pos_idx) == 0 or len(neg_idx) == 0:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    order_neg = np.argsort(neg_x)
    nx = neg_x[order_neg]
    ni = neg_idx[order_neg]
    used = np.zeros(len(nx), dtype=bool)

    order_pos = rng.permutation(len(pos_idx))
    mp, mn = [], []
    n_neg = len(nx)
    for k in order_pos:
        val = pos_x[k]
        j = int(np.searchsorted(nx, val))
        best_idx = -1
        best_dist = caliper + 1e-12
        l = j - 1
        while l >= 0:
            dist = val - nx[l]
            if dist >= best_dist:
                break
            if not used[l]:
                best_dist = dist
                best_idx = l
                break
            l -= 1
        r = j
        while r < n_neg:
            dist = nx[r] - val
            if dist >= best_dist:
                break
            if not used[r]:
                best_dist = dist
                best_idx = r
                break
            r += 1
        if best_idx >= 0:
            used[best_idx] = True
            mp.append(pos_idx[k])
            mn.append(ni[best_idx])
    return np.asarray(mp, dtype=np.int64), np.asarray(mn, dtype=np.int64)


def smd(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    sd = np.sqrt(0.5 * (np.var(a, ddof=1) + np.var(b, ddof=1)))
    return float((np.mean(a) - np.mean(b)) / sd) if sd > 0 else 0.0


def squeeze_var_limma(s2, df):
    """Smyth (2004) empirical-Bayes variance moderation (exact limma squeezeVar
    for constant residual df across genes, via trigamma inversion)."""
    s2 = np.asarray(s2, float)
    ok = np.isfinite(s2) & (s2 > 0)
    z = np.log(s2[ok])
    e = z - special.digamma(df / 2.0) + np.log(df / 2.0)
    emean = np.mean(e)
    evar = np.var(e, ddof=1)
    target = evar - special.polygamma(1, df / 2.0)
    if target <= 1e-6:
        d0 = 1e6
        s02 = float(np.exp(emean))
    else:
        lo, hi = -6.0, 14.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if special.polygamma(1, 0.5 * np.exp(mid)) > target:
                lo = mid
            else:
                hi = mid
        d0 = float(np.exp(0.5 * (lo + hi)))
        s02 = float(np.exp(emean + special.digamma(d0 / 2.0) - np.log(d0 / 2.0)))
    s2_post = (d0 * s02 + df * s2) / (d0 + df)
    return s2_post, d0, s02


def main():
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    donor_sex = load_donor_sex()

    df = pd.read_parquet(INT / "nucleus_level.parquet")
    cmap = pd.read_csv(CLASS_MAP)
    gmap = (cmap[(cmap["source"] == "snRNA") & (cmap["state_class"] != "non_malignant")]
            .drop_duplicates("label").set_index("label")["state_class"])
    df["row_idx"] = np.arange(len(df), dtype=np.int64)
    df["is_malignant"] = df["Cell_status"].astype(str).str.lower().eq("malignant")
    df["state_class"] = np.where(df["is_malignant"], df["annotation_granular"].map(gmap), "non_malignant")
    df["donor_id"] = df["donor_id"].astype(str)
    df["sample"] = df["sample"].astype(str)

    mal = df[df["is_malignant"]].copy()
    mal["srd5a1_pos"] = mal["SRD5A1"] > 0
    mal["umi_bg"] = np.maximum(mal["umi"].astype(float) - mal["SRD5A1"].astype(float), 1.0)
    mal["log10_umi_bg"] = np.log10(mal["umi_bg"])

    # Step 1: 1:1 matching within (donor_id, sample) on log10(umi_bg).
    matched_pos_rows, matched_neg_rows = [], []
    for (_, _), g in mal.groupby(["donor_id", "sample"], sort=True):
        p = g[g["srd5a1_pos"]]
        n = g[~g["srd5a1_pos"]]
        mp, mn = match_1to1_within_group(
            p["row_idx"].to_numpy(), p["log10_umi_bg"].to_numpy(),
            n["row_idx"].to_numpy(), n["log10_umi_bg"].to_numpy(),
            CALIPER_LOG10, rng,
        )
        if len(mp):
            matched_pos_rows.append(mp)
            matched_neg_rows.append(mn)
    matched_pos = np.concatenate(matched_pos_rows)
    matched_neg = np.concatenate(matched_neg_rows)

    pos_set = set(matched_pos.tolist())
    neg_set = set(matched_neg.tolist())
    mal["arm"] = np.where(mal["row_idx"].isin(pos_set), "pos_matched",
                          np.where(mal["row_idx"].isin(neg_set), "neg_matched", "unmatched"))

    donors = sorted(mal["donor_id"].unique())
    qc_rows = []
    for d in donors:
        gd = mal[mal["donor_id"] == d]
        rp = gd[gd["srd5a1_pos"]]
        rn = gd[~gd["srd5a1_pos"]]
        mp = gd[gd["arm"] == "pos_matched"]
        mn = gd[gd["arm"] == "neg_matched"]
        qc_rows.append(dict(
            donor_id=d, sex=donor_sex.get(d, "unknown"),
            n_malig=len(gd), n_pos_raw=len(rp),
            pct_pos_raw=100.0 * len(rp) / len(gd),
            n_matched_pairs=len(mp),
            raw_pos_med_umi=float(rp["umi_bg"].median()),
            raw_neg_med_umi=float(rn["umi_bg"].median()),
            smd_log_umi_raw=smd(rp["log10_umi_bg"], rn["log10_umi_bg"]),
            smd_log_umi_matched=smd(mp["log10_umi_bg"], mn["log10_umi_bg"]),
        ))
    pd.DataFrame(qc_rows).to_csv(OUT / "srd5a1_pos_neg_matching_qc.csv", index=False)

    # Step 2: Malignant state classes (ST16 Section B).
    st_rows = []
    for v in sorted(mal["state_class"].dropna().unique()):
        p_m, n_m = [], []
        for d in donors:
            gd = mal[mal["donor_id"] == d]
            p_m.append((gd.loc[gd["arm"] == "pos_matched", "state_class"] == v).mean())
            n_m.append((gd.loc[gd["arm"] == "neg_matched", "state_class"] == v).mean())
        p_m, n_m = np.asarray(p_m), np.asarray(n_m)
        r_m = paired_signed_rank(p_m, n_m, "two-sided")
        _, p_t_m = stats.ttest_rel(p_m, n_m)
        st_rows.append(dict(
            feature=v,
            matched_pos_pct=100.0 * p_m.mean(),
            matched_neg_pct=100.0 * n_m.mean(),
            matched_diff_pp=100.0 * (p_m - n_m).mean(),
            matched_med_diff_pp=100.0 * r_m["median_diff"],
            matched_fold=(p_m.mean() + 1e-4) / (n_m.mean() + 1e-4),
            matched_n_donors_pos=int(np.sum((p_m - n_m) > 0)),
            matched_p_ttest=float(p_t_m),
            matched_p_wilcox=r_m["p"],
        ))
    st_df = pd.DataFrame(st_rows)
    st_df["matched_q_ttest"]  = bh_fdr(st_df["matched_p_ttest"])
    st_df["matched_q_wilcox"] = bh_fdr(st_df["matched_p_wilcox"])
    st_df.to_csv(OUT / "srd5a1_pos_neg_states.csv", index=False)

    # Step 3: Streaming full-transcriptome pass for empirical-Bayes moderation.
    n_obs = len(df)
    donor_map = {d: i for i, d in enumerate(donors)}
    n_don = len(donors)

    arm_code = np.zeros(n_obs, dtype=np.int8)
    arm_code[matched_pos] = 1
    arm_code[matched_neg] = 2
    row_donor = df["donor_id"].map(donor_map).fillna(-1).to_numpy(dtype=np.int16)

    with h5py.File(SNRNA, "r") as f:
        vidx = read_index(f, "var")
        vsym = None
        if "SYMBOL" in f["var"]:
            g = f["var"]["SYMBOL"]
            if isinstance(g, h5py.Group):
                cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g["categories"][:]], dtype=object)
                vsym = cats[g["codes"][:]]
            else:
                vsym = np.array([x.decode() if isinstance(x, bytes) else x for x in g[:]], dtype=object)
        gene_names = vsym if vsym is not None else vidx
        n_var = len(gene_names)
        srd5a1_col = int(np.where(gene_names == "SRD5A1")[0][0])

        pos_counts = np.zeros((n_don, n_var), dtype=np.float64)
        neg_counts = np.zeros((n_don, n_var), dtype=np.float64)
        pos_det    = np.zeros((n_don, n_var), dtype=np.int64)
        neg_det    = np.zeros((n_don, n_var), dtype=np.int64)
        pos_n      = np.zeros(n_don, dtype=np.int64)
        neg_n      = np.zeros(n_don, dtype=np.int64)

        gX = f["X"]
        indptr, indices, data = gX["indptr"], gX["indices"], gX["data"]
        for s in range(0, n_obs, CHUNK_ROWS):
            e = min(n_obs, s + CHUNK_ROWS)
            ac = arm_code[s:e]
            if not np.any(ac):
                continue
            p = indptr[s:e + 1]
            ind = indices[p[0]:p[-1]]
            dat = data[p[0]:p[-1]]
            loc_rows = np.repeat(np.arange(e - s, dtype=np.int32), np.diff(p))
            r_arm = ac[loc_rows]
            keep = r_arm > 0
            if not np.any(keep):
                continue
            loc_d = row_donor[s:e]
            for d_i in range(n_don):
                m_d = loc_d == d_i
                pos_n[d_i] += int(np.sum(m_d & (ac == 1)))
                neg_n[d_i] += int(np.sum(m_d & (ac == 2)))

            d_nz = loc_d[loc_rows[keep]]
            a_nz = r_arm[keep]
            c_nz = ind[keep]
            v_nz = dat[keep]
            m1 = a_nz == 1
            if np.any(m1):
                np.add.at(pos_counts, (d_nz[m1], c_nz[m1]), v_nz[m1])
                np.add.at(pos_det,    (d_nz[m1], c_nz[m1]), 1)
            m2 = a_nz == 2
            if np.any(m2):
                np.add.at(neg_counts, (d_nz[m2], c_nz[m2]), v_nz[m2])
                np.add.at(neg_det,    (d_nz[m2], c_nz[m2]), 1)

    assert np.all(pos_n == neg_n) and pos_n.sum() == len(matched_pos)
    pos_umi_bg = pos_counts.sum(axis=1) - pos_counts[:, srd5a1_col]
    neg_umi_bg = neg_counts.sum(axis=1) - neg_counts[:, srd5a1_col]
    assert np.all(neg_counts[:, srd5a1_col] == 0)

    cp10k_pos = 1e4 * pos_counts / pos_umi_bg[:, None]
    cp10k_neg = 1e4 * neg_counts / neg_umi_bg[:, None]
    det_pos   = pos_det / pos_n[:, None]
    det_neg   = neg_det / neg_n[:, None]
    lfc       = np.log2((cp10k_pos + PSEUDOCOUNT_CP10K) / (cp10k_neg + PSEUDOCOUNT_CP10K))

    mean_det_pos = det_pos.mean(axis=0)
    mean_det_neg = det_neg.mean(axis=0)
    test_g = (mean_det_pos >= MIN_MEAN_DET) | (mean_det_neg >= MIN_MEAN_DET)
    test_g[srd5a1_col] = False
    idx_test = np.where(test_g)[0]

    # Empirical-Bayes moderated t-test across expressed genes (required for ST16 D & E)
    L = lfc[:, idx_test]
    mean_lfc = L.mean(axis=0)
    s2 = L.var(axis=0, ddof=1)
    df_ord = n_don - 1
    s2_post, d0, _ = squeeze_var_limma(s2, df_ord)
    t_mod = mean_lfc / np.sqrt(s2_post / n_don)
    p_mod = 2.0 * stats.t.sf(np.abs(t_mod), df=d0 + df_ord)
    q_mod = bh_fdr(p_mod)

    de = pd.DataFrame(dict(
        gene=gene_names[idx_test],
        mean_det_pos=mean_det_pos[idx_test],
        mean_det_neg=mean_det_neg[idx_test],
        mean_log2FC=mean_lfc,
        n_donors_up=np.sum(L > 0, axis=0),
        t_mod=t_mod,
        p_mod=p_mod,
        q_mod=q_mod,
    ))
    de_lookup = de.set_index("gene")

    is_male = np.array([donor_sex.get(d) == "male" for d in donors])
    name_to_col = {}
    for ci, g in enumerate(gene_names):
        if g not in name_to_col:
            name_to_col[g] = ci

    # Step 4: Targeted marker panel (11 markers; ST16 Section E).
    targ_rows = []
    for grp, glist in TARGETED_PANEL.items():
        for g in glist:
            assert g in de_lookup.index, f"Targeted marker {g} failed MIN_MEAN_DET filter"
            ci = name_to_col[g]
            vec = lfc[:, ci]
            nz = vec[vec != 0]
            method = "exact" if len(np.unique(np.abs(nz))) == len(nz) else "approx"
            p_wil = float(stats.wilcoxon(nz, alternative="two-sided", method=method).pvalue) if len(nz) >= 3 else np.nan
            r = de_lookup.loc[g]
            targ_rows.append(dict(
                panel_group=grp,
                gene=g,
                mean_det_pos=float(r["mean_det_pos"]),
                mean_det_neg=float(r["mean_det_neg"]),
                mean_log2FC=float(r["mean_log2FC"]),
                n_donors_up=int(r["n_donors_up"]),
                p_mod=float(r["p_mod"]),
                q_mod=float(r["q_mod"]),
                p_wilcox=p_wil,
                mean_log2FC_male=float(vec[is_male].mean()),
                mean_log2FC_female=float(vec[~is_male].mean()),
            ))
    pd.DataFrame(targ_rows).to_csv(OUT / "srd5a1_pos_neg_targeted_panel.csv", index=False)

    # Step 5: Curated biological program enrichment (ST16 Section D).
    gene_to_t = dict(zip(de["gene"], de["t_mod"]))
    prog_rows = []
    for pname, plist in PROGRAMS.items():
        cols = [name_to_col[g] for g in plist if g in name_to_col and g != "SRD5A1"]
        in_de = [g for g in plist if g in gene_to_t]
        if len(cols) < 3 or len(in_de) < 3:
            continue
        m_pos = cp10k_pos[:, cols].sum(axis=1)
        m_neg = cp10k_neg[:, cols].sum(axis=1)
        m_lfc = np.log2((m_pos + PSEUDOCOUNT_CP10K) / (m_neg + PSEUDOCOUNT_CP10K))
        r_w = paired_signed_rank(m_pos, m_neg, "two-sided")
        _, p_t = stats.ttest_rel(m_lfc, np.zeros_like(m_lfc))
        t_in = np.array([gene_to_t[g] for g in in_de])
        t_out = de.loc[~de["gene"].isin(in_de), "t_mod"].to_numpy()
        u_stat, p_gsea = stats.mannwhitneyu(t_in, t_out, alternative="two-sided")
        prog_rows.append(dict(
            program=pname,
            n_genes_matched=len(cols),
            donor_mean_log2FC=float(m_lfc.mean()),
            donor_med_log2FC=float(np.median(m_lfc)),
            donor_n_up=int(np.sum(m_lfc > 0)),
            donor_p_ttest=float(p_t),
            donor_p_wilcox=r_w["p"],
            donor_mean_log2FC_male=float(m_lfc[is_male].mean()),
            donor_mean_log2FC_female=float(m_lfc[~is_male].mean()),
            gsea_auc=float(u_stat / (len(t_in) * len(t_out))),
            gsea_p_mwu=float(p_gsea),
        ))
    prog_df = pd.DataFrame(prog_rows)
    prog_df["donor_q_ttest"] = bh_fdr(prog_df["donor_p_ttest"])
    prog_df["gsea_q_mwu"]    = bh_fdr(prog_df["gsea_p_mwu"])
    prog_cols = [
        "program", "n_genes_matched", "donor_mean_log2FC", "donor_med_log2FC",
        "donor_n_up", "donor_p_ttest", "donor_q_ttest", "donor_p_wilcox",
        "donor_mean_log2FC_male", "donor_mean_log2FC_female",
        "gsea_auc", "gsea_p_mwu", "gsea_q_mwu",
    ]
    prog_df = (prog_df[prog_df["program"].isin(ST16_D_PROGRAMS)]
               .sort_values("gsea_p_mwu")[prog_cols]
               .reset_index(drop=True))
    prog_df.to_csv(OUT / "srd5a1_pos_neg_programs.csv", index=False)

    # Step 6: Depth-matched AR+ vs AR- and SRD5A1+AR+ vs rest (ST16 Section C).
    mal["ar_pos"] = mal["AR"] > 0
    mal["both_pos"] = mal["srd5a1_pos"] & mal["ar_pos"]
    comp_rows = []
    for contrast_name, col_flag, excl_cols in [
        ("AR_pos_vs_neg", "ar_pos", ["AR"]),
        ("SRD5A1_AR_doublepos_vs_rest", "both_pos", ["SRD5A1", "AR"]),
    ]:
        rng_c = np.random.default_rng(SEED)
        excl_sum = sum(mal[c].astype(float) for c in excl_cols)
        mal["_log_bg_tmp"] = np.log10(np.maximum(mal["umi"].astype(float) - excl_sum, 1.0))
        mp_list, mn_list = [], []
        for (_, _), g in mal.groupby(["donor_id", "sample"], sort=True):
            p = g[g[col_flag]]
            n = g[~g[col_flag]]
            mp_g, mn_g = match_1to1_within_group(
                p["row_idx"].to_numpy(), p["_log_bg_tmp"].to_numpy(),
                n["row_idx"].to_numpy(), n["_log_bg_tmp"].to_numpy(),
                CALIPER_LOG10, rng_c,
            )
            if len(mp_g):
                mp_list.append(mp_g)
                mn_list.append(mn_g)
        mp_c = np.concatenate(mp_list)
        mn_c = np.concatenate(mn_list)
        arm_c = np.where(mal["row_idx"].isin(set(mp_c.tolist())), "P",
                         np.where(mal["row_idx"].isin(set(mn_c.tolist())), "N", "U"))
        n_pairs_c = len(mp_c)

        sc_rows = []
        for sc in ["dev_like", "ac_prog", "ac_gliosis_hypoxia", "proliferative"]:
            vp, vn = [], []
            for d in donors:
                m_d = mal["donor_id"] == d
                gd = mal[m_d]
                ad = arm_c[m_d]
                vp.append((gd.loc[ad == "P", "state_class"] == sc).mean())
                vn.append((gd.loc[ad == "N", "state_class"] == sc).mean())
            vp, vn = np.asarray(vp), np.asarray(vn)
            rw = paired_signed_rank(vp, vn, "two-sided")
            _, pt = stats.ttest_rel(vp, vn)
            sc_rows.append(dict(
                contrast=contrast_name, feature=sc,
                n_matched_pairs=n_pairs_c,
                pos_mean=100.0 * vp.mean(), neg_mean=100.0 * vn.mean(),
                diff=100.0 * (vp - vn).mean(), n_donors_pos=int(np.sum((vp - vn) > 0)),
                p_ttest=float(pt), p_wilcox=rw["p"],
            ))
        sc_df = pd.DataFrame(sc_rows)
        sc_df["q_ttest"]  = bh_fdr(sc_df["p_ttest"])
        sc_df["q_wilcox"] = bh_fdr(sc_df["p_wilcox"])
        comp_rows.append(sc_df)
    pd.concat(comp_rows, ignore_index=True).to_csv(OUT / "ar_and_doublepos_states.csv", index=False)
    print(f"[done] 04_srd5a1_malignant_profile.py ({time.time() - t0:.1f} s -> {OUT})")


if __name__ == "__main__":
    main()
