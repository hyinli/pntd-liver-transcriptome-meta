# -*- coding: utf-8 -*-
"""T7 robustness: gene-level consensus and signature Meta under pre-specified sensitivity scenarios."""
import os
import json
import numpy as np
import pandas as pd
from scipy import stats

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
DE = os.path.join(S1, "de")
DE7 = os.path.join(S1, "de_t7")
INF = ["GSE101656", "GSE25713", "GSE59276", "GSE24376", "GSE184297"]
CENTERED = ["GSE25713", "GSE59276"]


def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)


def load_de(gse, scen="primary"):
    fn = "%s__overall.tsv" % gse if scen == "primary" else "%s__overall_%s.tsv" % (gse, scen)
    folder = DE if scen == "primary" else DE7
    p = os.path.join(folder, fn)
    if not os.path.exists(p):
        return None
    d = pd.read_csv(p, sep="\t").dropna(subset=["logFC", "se", "P.Value"])
    d = d[np.isfinite(d.se) & (d.se > 0)]
    return d.set_index("gene")[["logFC", "se"]]


def gene_meta(tabs):
    """tabs: dict gse -> DataFrame[logFC, se]; returns random-effects DL Meta table."""
    M = pd.concat([v.add_suffix("_" + g) for g, v in tabs.items()], axis=1).dropna()
    lfc = M[[c for c in M.columns if c.startswith("logFC_")]].values
    se = M[[c for c in M.columns if c.startswith("se_")]].values
    w = 1 / se**2
    k = lfc.shape[1]
    mu_f = np.sum(w * lfc, axis=1) / np.sum(w, axis=1)
    Q = np.sum(w * (lfc - mu_f[:, None]) ** 2, axis=1)
    C = np.sum(w, axis=1) - np.sum(w**2, axis=1) / np.sum(w, axis=1)
    tau2 = np.maximum(0.0, (Q - (k - 1)) / np.maximum(C, 1e-12))
    wr = 1 / (se**2 + tau2[:, None])
    mu = np.sum(wr * lfc, axis=1) / np.sum(wr, axis=1)
    se_mu = np.sqrt(1 / np.sum(wr, axis=1))
    p = 2 * (1 - stats.norm.cdf(np.abs(mu / se_mu)))
    q = bh(p)
    n_cons = np.sum(np.sign(lfc) == np.sign(mu)[:, None], axis=1)
    I2 = np.maximum(0, (Q - (k - 1)) / np.maximum(Q, 1e-12)) * 100
    out = pd.DataFrame({"gene": M.index, "k": k, "logFC": mu, "se": se_mu,
                        "p": p, "q_BH": q, "n_consistent": n_cons, "I2": I2})
    return out.set_index("gene"), M


def scen_tabs(scen):
    if scen == "primary":
        return {g: load_de(g, "primary") for g in INF}
    if scen == "drop_GSE24376":
        return {g: load_de(g, "primary") for g in INF if g != "GSE24376"}
    if scen == "drop_centered":
        return {g: load_de(g, "primary") for g in INF if g not in CENTERED}
    if scen == "high_quality":
        return {g: load_de(g, "primary") for g in ["GSE101656", "GSE184297"]}
    if scen == "rna_only":
        return {"GSE101656": load_de("GSE101656", "primary")}
    if scen == "no_outlier":
        return {g: load_de(g, "no_outlier") for g in INF if load_de(g, "no_outlier") is not None}
    if scen == "welch":
        return {g: load_de(g, "welch") for g in INF if load_de(g, "welch") is not None}
    if scen == "deseq2_GSE101656":
        d = {g: load_de(g, "primary") for g in INF}
        alt = load_de("GSE101656", "deseq2")
        if alt is not None:
            d["GSE101656"] = alt
        return d
    raise ValueError(scen)


def sig_meta(eff, datasets, sigs):
    """Random-effects DL Meta on signature Hedges g for selected datasets."""
    rows = []
    e = eff[(eff.comparison == "overall") & (eff.dataset.isin(datasets))]
    for sig in sigs:
        d = e[e.signature == sig].dropna(subset=["g", "se"])
        d = d[np.isfinite(d.se) & (d.se > 0)]
        if len(d) < 2:
            rows.append({"signature": sig, "k": len(d), "g": np.nan, "ci_lo": np.nan, "ci_hi": np.nan,
                         "p": np.nan, "I2": np.nan})
            continue
        g = d.g.values; se = d.se.values; w = 1 / se**2
        mu_f = np.sum(w * g) / np.sum(w)
        Q = np.sum(w * (g - mu_f) ** 2)
        df_ = len(d) - 1
        C = np.sum(w) - np.sum(w**2) / np.sum(w)
        tau2 = max(0.0, (Q - df_) / max(C, 1e-12))
        wr = 1 / (se**2 + tau2)
        mu = np.sum(wr * g) / np.sum(wr); se_mu = np.sqrt(1 / np.sum(wr))
        p = 2 * (1 - stats.norm.cdf(abs(mu / se_mu)))
        rows.append({"signature": sig, "k": len(d), "g": round(mu, 4),
                     "ci_lo": round(mu - 1.96 * se_mu, 4), "ci_hi": round(mu + 1.96 * se_mu, 4),
                     "p": round(p, 5), "I2": round(max(0, (Q - df_) / max(Q, 1e-12)) * 100, 1)})
    return pd.DataFrame(rows)


def main():
    base_tabs = scen_tabs("primary")
    base_meta, _ = gene_meta(base_tabs)
    base484 = set(base_meta[(base_meta.q_BH < 0.05) & (base_meta.n_consistent == 5)].index)
    print("baseline 484-set:", len(base484), flush=True)

    scens = ["primary", "drop_GSE24376", "drop_centered", "high_quality", "rna_only",
             "no_outlier", "welch", "deseq2_GSE101656"]
    rows = []
    for scen in scens:
        tabs = scen_tabs(scen)
        tabs = {g: d for g, d in tabs.items() if d is not None}
        k = len(tabs)
        if k < 2:
            g0 = next(iter(tabs.values()))
            common = set(g0.index)
            sub = g0.reindex(sorted(base484)).dropna()
            base_sign = np.sign(base_meta.loc[sub.index, "logFC"])
            dir_agree = float((np.sign(sub.logFC) == base_sign).mean())
            rows.append({"scenario": scen, "k": k, "datasets": ",".join(tabs),
                         "genes_tested": len(common), "q_BH_lt_0.05": np.nan,
                         "n_cons_all": np.nan, "primary484_overlap": np.nan,
                         "primary484_retained_pct": np.nan, "primary484_dir_agree": round(dir_agree, 4),
                         "primary484_median_logFC": round(float(sub.logFC.median()), 4),
                         "median_I2": np.nan, "note": "single dataset: no Meta"})
            continue
        meta, M = gene_meta(tabs)
        sig = meta[(meta.q_BH < 0.05) & (meta.n_consistent == k)]
        overlap = len(set(sig.index) & base484)
        sub = meta.reindex(sorted(base484)).dropna()
        dir_agree = float((np.sign(sub.logFC) == np.sign(sub.logFC)).mean())  # placeholder, replaced below
        # direction agreement of baseline 484 genes with baseline pooled logFC sign
        base_sign = np.sign(base_meta.loc[sub.index, "logFC"])
        dir_agree = float((np.sign(sub.logFC) == base_sign).mean())
        rows.append({"scenario": scen, "k": k, "datasets": ",".join(tabs),
                     "genes_tested": len(meta), "q_BH_lt_0.05": int((meta.q_BH < 0.05).sum()),
                     "n_cons_all": len(sig), "primary484_overlap": overlap,
                     "primary484_retained_pct": round(100 * overlap / len(base484), 1),
                     "primary484_dir_agree": round(dir_agree, 4),
                     "primary484_median_logFC": round(float(sub.logFC.median()), 4),
                     "median_I2": round(float(meta.I2.median()), 1), "note": ""})
        meta.to_csv(os.path.join(S1, "t7_gene_meta_%s.tsv" % scen), sep="\t", index=False)
    rob = pd.DataFrame(rows)
    rob.to_csv(os.path.join(S1, "robustness.csv"), sep="\t", index=False)
    print(rob.to_string(index=False), flush=True)

    # Signature-level data-subset sensitivity (from existing ssGSEA effects)
    eff = pd.read_csv(os.path.join(S1, "score", "signature_effects.tsv"), sep="\t")
    sigs = ["PHx_early", "PHx_late", "Fibrosis", "Cancer"]
    srows = []
    for name, ds in [("primary", INF), ("drop_GSE24376", [g for g in INF if g != "GSE24376"]),
                     ("drop_centered", [g for g in INF if g not in CENTERED]),
                     ("high_quality", ["GSE101656", "GSE184297"]),
                     ("no_outlier", [g for g in INF if load_de(g, "no_outlier") is not None])]:
        t = sig_meta(eff, ds, sigs)
        t.insert(0, "scenario", name)
        srows.append(t)
    for top_n in (100, 300):
        fp = os.path.join(S1, "score", "signature_effects_t7_%d.tsv" % top_n)
        if not os.path.exists(fp):
            continue
        t = sig_meta(pd.read_csv(fp, sep="\t"), INF, sigs)
        t.insert(0, "scenario", "sig_top%d" % top_n)
        srows.append(t)
    srob = pd.concat(srows, ignore_index=True)
    srob.to_csv(os.path.join(S1, "robustness_signatures.tsv"), sep="\t", index=False)
    print("--- signature subset Meta ---", flush=True)
    print(srob.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
