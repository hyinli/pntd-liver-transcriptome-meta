# -*- coding: utf-8 -*-
"""T4: random-effects meta-analysis of ssGSEA signature effect sizes (DerSimonian-Laird)."""
import json, os
import numpy as np
import pandas as pd
from scipy import stats

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
SC = os.path.join(S1, "score")
INFECT = {"GSE101656": "Schistosoma", "GSE25713": "Schistosoma", "GSE59276": "Schistosoma",
          "GSE24376": "Echinococcus", "GSE184297": "Echinococcus"}
SIGS = ["PHx_early", "PHx_late", "Fibrosis", "Cancer"]

def meta_dl(g, se, label=""):
    g = np.asarray(g, dtype=float); se = np.asarray(se, dtype=float)
    ok = np.isfinite(g) & np.isfinite(se) & (se > 0)
    g, se = g[ok], se[ok]
    k = len(g)
    if k < 2:
        return None
    w = 1 / se**2
    mu = float(np.sum(w * g) / np.sum(w))
    Q = float(np.sum(w * (g - mu)**2))
    C = float(np.sum(w) - np.sum(w**2) / np.sum(w))
    tau2 = max(0.0, (Q - (k - 1)) / C) if C > 0 else 0.0
    wr = 1 / (se**2 + tau2)
    mu_r = float(np.sum(wr * g) / np.sum(wr))
    se_r = float(np.sqrt(1 / np.sum(wr)))
    ci_lo, ci_hi = mu_r - 1.96 * se_r, mu_r + 1.96 * se_r
    I2 = max(0.0, (Q - (k - 1)) / Q) * 100 if Q > 0 else 0.0
    p_Q = float(1 - stats.chi2.cdf(Q, k - 1))
    tcrit = float(stats.t.ppf(0.975, k - 2)) if k > 2 else 1.96
    pi_lo, pi_hi = mu_r - tcrit * np.sqrt(tau2 + se_r**2), mu_r + tcrit * np.sqrt(tau2 + se_r**2)
    return {"label": label, "k": k, "g": round(mu_r, 4), "se": round(se_r, 4),
            "ci_lo": round(ci_lo, 4), "ci_hi": round(ci_hi, 4),
            "Q": round(Q, 3), "p_Q": round(p_Q, 5), "I2": round(I2, 1),
            "tau2": round(tau2, 4), "pi_lo": round(pi_lo, 4), "pi_hi": round(pi_hi, 4)}

def main():
    eff = pd.read_csv(os.path.join(SC, "signature_effects.tsv"), sep="\t")
    nul = pd.read_csv(os.path.join(SC, "null_effects.tsv"), sep="\t")
    eff_i = eff[eff.dataset.isin(INFECT)].copy()
    nul_i = nul[nul.dataset.isin(INFECT)].copy()
    eff_i["species"] = eff_i.dataset.map(INFECT)
    nul_i["species"] = nul_i.dataset.map(INFECT)

    rows = []
    # Primary: overall comparison per dataset, pooled overall and by species
    base = eff_i[eff_i.comparison == "overall"]
    for sig in SIGS:
        d = base[base.signature == sig].sort_values("dataset")
        for lab, dd in [("ALL", d)] + [(sp, d[d.species == sp]) for sp in ["Schistosoma", "Echinococcus"]]:
            r = meta_dl(dd.g, dd.se, lab)
            if r: r.update(signature=sig, analysis="primary_overall"); rows.append(r)
    # All comparisons (timepoint sensitivity, non-independent)
    for (sig, cn), dd in eff_i.groupby(["signature", "comparison"]):
        r = meta_dl(dd.g, dd.se, cn)
        if r: r.update(signature=sig, analysis="all_comparisons"); rows.append(r)
    pd.DataFrame(rows).to_csv(os.path.join(S1, "meta_primary.tsv"), sep="\t", index=False)

    # Leave-one-dataset-out (overall)
    loo = []
    for sig in SIGS:
        d = base[base.signature == sig]
        for drop in sorted(INFECT):
            dd = d[d.dataset != drop]
            r = meta_dl(dd.g, dd.se, drop)
            if r: r.update(signature=sig); loo.append(r)
    pd.DataFrame(loo).to_csv(os.path.join(S1, "meta_leaveone.tsv"), sep="\t", index=False)

    # Expression-matched null distribution (1000 sets, same 5 datasets overall)
    nrows = []
    for sig in SIGS:
        d = base[base.signature == sig].sort_values("dataset")
        piv_g = d.pivot(index="dataset", columns="signature", values="g") if False else None
        obs = meta_dl(d.g, d.se, sig)
        nn = nul_i[nul_i.comparison == "overall"]
        null_vals = []
        for nid, dd in nn.groupby("null_id"):
            dd = dd.set_index("dataset").reindex(d.dataset)
            r = meta_dl(dd.g.values, dd.se.values, nid)
            if r: null_vals.append(r["g"])
        null_vals = np.asarray(null_vals)
        emp_p = float((np.abs(null_vals) >= abs(obs["g"])).mean()) if len(null_vals) else float("nan")
        z_null = (obs["g"] - null_vals.mean()) / (null_vals.std(ddof=1) + 1e-12) if len(null_vals) > 1 else float("nan")
        rec = {"signature": sig, "obs_g": obs["g"], "obs_ci_lo": obs["ci_lo"], "obs_ci_hi": obs["ci_hi"],
               "null_n": len(null_vals), "null_mean": round(float(null_vals.mean()), 4),
               "null_sd": round(float(null_vals.std(ddof=1)), 4),
               "null_p95_abs": round(float(np.percentile(np.abs(null_vals), 95)), 4),
               "emp_p": round(emp_p, 4), "z_vs_null": round(float(z_null), 3)}
        nrows.append(rec)
        print(sig, "meta g=%.3f [%.3f,%.3f] null_mean=%.3f null_sd=%.3f emp_p=%.4f z=%.2f" %
              (obs["g"], obs["ci_lo"], obs["ci_hi"], rec["null_mean"], rec["null_sd"], emp_p, z_null), flush=True)
    pd.DataFrame(nrows).to_csv(os.path.join(S1, "meta_null.tsv"), sep="\t", index=False)

    # H2: dataset-level Spearman rho between g_imbal and g_fibrosis / g_cancer
    piv = base.pivot_table(index="dataset", columns="signature", values="g")
    # imbalance index approximated by difference of z-scored effects across datasets (n=5)
    z = (piv - piv.mean()) / piv.std(ddof=1)
    piv["g_imbal"] = z["PHx_early"] - z["PHx_late"]
    h2 = {}
    for target in ["Fibrosis", "Cancer"]:
        rho, p = stats.spearmanr(piv["g_imbal"], piv[target])
        h2[target] = {"rho": round(float(rho), 4), "p": round(float(p), 4),
                      "sign_consistency": float((np.sign(piv["g_imbal"]) == np.sign(piv[target])).mean())}
    piv.to_csv(os.path.join(S1, "meta_dataset_effects.tsv"), sep="\t")
    with open(os.path.join(S1, "meta_summary.json"), "w", encoding="utf8") as f:
        json.dump({"h2": h2, "null": nrows}, f, ensure_ascii=False, indent=1)
    print("H2", h2, flush=True)

if __name__ == "__main__":
    main()
