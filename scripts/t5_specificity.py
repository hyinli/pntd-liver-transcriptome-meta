# -*- coding: utf-8 -*-
"""T5: infection vs general liver injury (CCl4/BDL) specificity Delta-g, plus cell-type proxy effects."""
import os, json
import numpy as np
import pandas as pd
from scipy.stats import norm
from t4_meta import meta_dl, S1, SC, SIGS, INFECT

INJURY = {"GSE222576": "ccl4_10w", "GSE29776": "bdl", "GSE130123": "ccl4"}

def main():
    eff = pd.read_csv(os.path.join(SC, "signature_effects.tsv"), sep="\t")
    ei = eff[eff.dataset.isin(INFECT) & (eff.comparison == "overall")]
    ej = eff[eff.apply(lambda r: r.dataset in INJURY and r.comparison == INJURY[r.dataset], axis=1)]
    rows = []
    for sig in SIGS:
        mi = meta_dl(ei[ei.signature == sig].g, ei[ei.signature == sig].se, sig)
        mj = meta_dl(ej[ej.signature == sig].g, ej[ej.signature == sig].se, sig)
        if not mi or not mj: continue
        dg = mi["g"] - mj["g"]
        se = np.sqrt(mi["se"]**2 + mj["se"]**2)
        rows.append({"signature": sig, "g_infection": mi["g"], "ci_inf": "[%.3f,%.3f]" % (mi["ci_lo"], mi["ci_hi"]),
                     "g_injury": mj["g"], "ci_inj": "[%.3f,%.3f]" % (mj["ci_lo"], mj["ci_hi"]),
                     "delta_g": round(dg, 4), "se": round(se, 4),
                     "ci_lo": round(dg - 1.96 * se, 4), "ci_hi": round(dg + 1.96 * se, 4),
                     "p": round(float(2 * (1 - norm.cdf(abs(dg) / se))), 5)})
        print(sig, "inf=%.3f inj=%.3f delta=%.3f [%.3f,%.3f]" %
              (mi["g"], mj["g"], dg, dg - 1.96 * se, dg + 1.96 * se), flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(S1, "specificity_delta.tsv"), sep="\t", index=False)

    # Cell-type marker proxy effects in infection datasets (descriptive, not deconvolution)
    ct = pd.read_csv(os.path.join(SC, "celltype_scores.tsv"), sep="\t")
    cti = ct[ct.dataset.isin(INFECT)]
    ct_rows = []
    for (gse, celltype), dd in cti.groupby(["dataset", "celltype"]):
        v = dd.score.values
        ci = dd.group.values == "infected"; bi = dd.group.values == "control"
        n1, n2 = int(ci.sum()), int(bi.sum())
        if n1 < 2 or n2 < 2: continue
        s = np.sqrt(((n1 - 1) * np.var(v[ci], ddof=1) + (n2 - 1) * np.var(v[bi], ddof=1)) / (n1 + n2 - 2))
        if s <= 1e-12: continue
        J = 1 - 3 / (4 * (n1 + n2) - 9)
        g = (np.mean(v[ci]) - np.mean(v[bi])) / s * J
        se = np.sqrt((n1 + n2) / (n1 * n2) + g**2 / (2 * (n1 + n2)))
        ct_rows.append({"dataset": gse, "species": INFECT[gse], "celltype": celltype,
                        "g": round(float(g), 4), "se": round(float(se), 4)})
    ctd = pd.DataFrame(ct_rows)
    ctd.to_csv(os.path.join(S1, "celltype_effects.tsv"), sep="\t", index=False)
    pooled = []
    for celltype, dd in ctd.groupby("celltype"):
        r = meta_dl(dd.g, dd.se, celltype)
        if r: r.update(celltype=celltype); pooled.append(r)
    pd.DataFrame(pooled).to_csv(os.path.join(S1, "celltype_meta.tsv"), sep="\t", index=False)
    print("celltype meta", [(r["celltype"], r["g"], r["ci_lo"], r["ci_hi"]) for r in pooled], flush=True)

if __name__ == "__main__":
    main()
