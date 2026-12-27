# -*- coding: utf-8 -*-
"""Sample-level imbalance index (z(early)-z(late)) and preregistered H1/H2/H3 judgment."""
import os, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from t4_meta import meta_dl, S1, SC, SIGS, INFECT

def hedges_g(v, case, ctrl):
    a, b = v[case], v[ctrl]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2: return np.nan, np.nan
    s = np.sqrt(((n1 - 1) * np.var(a, ddof=1) + (n2 - 1) * np.var(b, ddof=1)) / (n1 + n2 - 2))
    if not np.isfinite(s) or s <= 1e-12: return np.nan, np.nan
    J = 1 - 3 / (4 * (n1 + n2) - 9)
    g = (np.mean(a) - np.mean(b)) / s * J
    se = np.sqrt((n1 + n2) / (n1 * n2) + g**2 / (2 * (n1 + n2)))
    return float(g), float(se)

def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p); order = np.argsort(p); q = np.empty(n)
    q[order] = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)

def main():
    sc = pd.read_csv(os.path.join(SC, "signature_scores.tsv"), sep="\t")
    sc = sc[sc.dataset.isin(INFECT)]
    sc = sc[sc.signature.isin(["PHx_early", "PHx_late"])]
    rows = []
    for (gse, sig), dd in sc.groupby(["dataset", "signature"]):
        dd = dd.sort_values("sample")
        ctrl = dd.group.values == "control"; inf = dd.group.values == "infected"
        v = dd.score.values
        mu, sd = np.mean(v[ctrl]), np.std(v[ctrl], ddof=1)
        z = (v - mu) / (sd + 1e-12)
        tmp = pd.DataFrame({"dataset": gse, "sample": dd["sample"].values,
                            "group": dd["group"].values, "signature": sig, "z_ctrl": z})
        rows.append(tmp)
    zdf = pd.concat(rows, ignore_index=True)
    piv = zdf.pivot_table(index=["dataset", "sample", "group"], columns="signature", values="z_ctrl").reset_index()
    piv["imbal"] = piv["PHx_early"] - piv["PHx_late"]
    zdf.to_csv(os.path.join(S1, "signature_z_ctrl.tsv"), sep="\t", index=False)
    eff = []
    for gse, dd in piv.groupby("dataset"):
        case = (dd.group.values == "infected"); ctrl = (dd.group.values == "control")
        g, se = hedges_g(dd.imbal.values, case, ctrl)
        eff.append({"dataset": gse, "species": INFECT[gse], "g_imbal": round(g, 4), "se": round(se, 4)})
    effd = pd.DataFrame(eff).sort_values("dataset")
    effd.to_csv(os.path.join(S1, "imbalance_effects.tsv"), sep="\t", index=False)
    m = meta_dl(effd.g_imbal, effd.se, "g_imbal")
    print("g_imbal", m, flush=True)

    prim = pd.read_csv(os.path.join(S1, "meta_primary.tsv"), sep="\t")
    prim = prim[(prim.analysis == "primary_overall") & (prim.label == "ALL")]
    tests = []
    for sig, name in [("PHx_early", "g_early"), ("PHx_late", "g_late"), ("Fibrosis", "g_fibrosis"), ("Cancer", "g_cancer")]:
        r = prim[prim.signature == sig].iloc[0]
        tests.append({"endpoint": name, "g": r.g, "ci_lo": r.ci_lo, "ci_hi": r.ci_hi, "I2": r.I2})
    tests.append({"endpoint": "g_imbal", "g": m["g"], "ci_lo": m["ci_lo"], "ci_hi": m["ci_hi"], "I2": m["I2"]})
    tdf = pd.DataFrame(tests)
    # normal-approx two-sided p from pooled g / se
    from scipy.stats import norm
    prim_se = dict(zip(prim.signature, prim.se))
    tdf["p"] = [2 * (1 - norm.cdf(abs(r.g) / (m["se"] if r.endpoint == "g_imbal" else prim_se[
        {"g_early": "PHx_early", "g_late": "PHx_late", "g_fibrosis": "Fibrosis", "g_cancer": "Cancer"}[r.endpoint]])))
        for _, r in tdf.iterrows()]
    tdf["q_BH5"] = np.round(bh(tdf.p.values), 5)
    tdf.to_csv(os.path.join(S1, "hypothesis_tests.tsv"), sep="\t", index=False)
    print(tdf.to_string(index=False), flush=True)

    # H2 dataset-level correlation with g_imbal
    de = pd.read_csv(os.path.join(SC, "signature_effects.tsv"), sep="\t")
    de = de[de.dataset.isin(INFECT) & (de.comparison == "overall")]
    piv2 = de.pivot_table(index="dataset", columns="signature", values="g")
    piv2["g_imbal"] = effd.set_index("dataset").g_imbal
    h2 = {}
    for target in ["Fibrosis", "Cancer"]:
        rho, p = spearmanr(piv2.g_imbal, piv2[target])
        h2[target] = {"rho": round(float(rho), 4), "p": round(float(p), 4)}
    print("H2", h2, flush=True)
    with open(os.path.join(S1, "meta_summary.json"), "w", encoding="utf8") as f:
        json.dump({"h2": h2, "g_imbal_meta": m, "tests": tests}, f, ensure_ascii=False, indent=1)

if __name__ == "__main__":
    main()
