# -*- coding: utf-8 -*-
"""T4 gene-level random-effects meta-analysis and direction-consistency counts."""
import os, json
import numpy as np
import pandas as pd
from scipy import stats

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
DE = os.path.join(S1, "de")
INFECT = ["GSE101656", "GSE25713", "GSE59276", "GSE24376", "GSE184297"]

def bh(p):
    p = np.asarray(p, dtype=float); n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)

def main():
    tabs = []
    for g in INFECT:
        d = pd.read_csv(os.path.join(DE, "%s__overall.tsv" % g), sep="\t")
        d = d.dropna(subset=["logFC", "se", "P.Value"])
        d = d[np.isfinite(d.se) & (d.se > 0)]
        tabs.append(d.set_index("gene")[["logFC", "se"]].add_suffix("_" + g))
    M = pd.concat(tabs, axis=1).dropna()
    lfc = M[[c for c in M.columns if c.startswith("logFC_")]].values
    se = M[[c for c in M.columns if c.startswith("se_")]].values
    w = 1 / se**2
    mu_f = np.sum(w * lfc, axis=1) / np.sum(w, axis=1)
    Q = np.sum(w * (lfc - mu_f[:, None])**2, axis=1)
    k = lfc.shape[1]
    C = np.sum(w, axis=1) - np.sum(w**2, axis=1) / np.sum(w, axis=1)
    tau2 = np.maximum(0.0, (Q - (k - 1)) / np.maximum(C, 1e-12))
    wr = 1 / (se**2 + tau2[:, None])
    mu = np.sum(wr * lfc, axis=1) / np.sum(wr, axis=1)
    se_mu = np.sqrt(1 / np.sum(wr, axis=1))
    z = mu / se_mu
    p = 2 * (1 - stats.norm.cdf(np.abs(z)))
    q = bh(p)
    sign_dir = np.sign(mu)[:, None]
    n_cons = np.sum(np.sign(lfc) == sign_dir, axis=1)
    out = pd.DataFrame({"gene": M.index, "k": k, "logFC": np.round(mu, 4), "se": np.round(se_mu, 4),
                        "ci_lo": np.round(mu - 1.96 * se_mu, 4), "ci_hi": np.round(mu + 1.96 * se_mu, 4),
                        "z": np.round(z, 3), "p": p, "q_BH": q, "n_consistent": n_cons,
                        "I2": np.round(np.maximum(0, (Q - (k - 1)) / np.maximum(Q, 1e-12)) * 100, 1),
                        "tau2": np.round(tau2, 4)})
    out = out.sort_values("q_BH")
    out.to_csv(os.path.join(S1, "gene_meta.tsv"), sep="\t", index=False)
    summ = {"genes_tested": len(out), "q_BH_lt_0.05": int((out.q_BH < 0.05).sum()),
            "q_BH_lt_0.05_and_cons_5": int(((out.q_BH < 0.05) & (out.n_consistent == 5)).sum()),
            "q_BH_lt_0.05_and_cons_ge4": int(((out.q_BH < 0.05) & (out.n_consistent >= 4)).sum()),
            "cons_5_any": int((out.n_consistent == 5).sum()),
            "cons_ge4_any": int((out.n_consistent >= 4).sum()),
            "median_I2": float(out.I2.median())}
    with open(os.path.join(S1, "gene_meta_summary.json"), "w", encoding="utf8") as f:
        json.dump(summ, f, indent=1)
    print(summ, flush=True)
    print(out.head(12).to_string(index=False), flush=True)

if __name__ == "__main__":
    main()
