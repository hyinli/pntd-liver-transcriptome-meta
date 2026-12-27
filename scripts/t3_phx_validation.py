# -*- coding: utf-8 -*-
"""Held-out validation of PHx_early / PHx_late signatures (prereg §6)."""
import json, os
import pandas as pd
import numpy as np
from scipy.stats import spearmanr

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
DE = os.path.join(S1, "de")
sets = json.load(open(os.path.join(S1, "signature_sets.json"), encoding="utf8"))

DEF_WINDOWS = {
    "PHx_early": ["phx_6h", "phx_12h", "phx_18h", "phx_24h"],
    "PHx_late": ["phx_72h", "phx_96h", "phx_168h", "phx_336h"],
}
HELDOUT = {
    "GSE55434": {"PHx_early": ["phx_6h", "phx_12h", "phx_24h"],
                 "PHx_late": ["phx_72h", "phx_120h", "phx_168h"]},
    "GSE70593": {"PHx_early": ["phx_4h", "phx_12h"],
                 "PHx_late": ["phx_36h", "phx_72h"]},
}

def mean_lfc(gse, tps):
    out = []
    for t in tps:
        p = os.path.join(DE, "%s__%s.tsv" % (gse, t))
        if os.path.exists(p):
            d = pd.read_csv(p, sep="\t").dropna(subset=["logFC"]).set_index("gene")
            out.append(d["logFC"])
    if not out: return pd.Series(dtype=float)
    return pd.concat(out, axis=1).mean(axis=1)

def main():
    rows = []
    for sig in ["PHx_early", "PHx_late"]:
        genes = sets[sig]
        ref = mean_lfc("GSE278618", DEF_WINDOWS[sig])
        for gse, wins in HELDOUT.items():
            ho = mean_lfc(gse, wins[sig])
            common = [g for g in genes if g in ho.index and g in ref.index]
            a = ho.reindex(common); b = ref.reindex(common)
            rho, p = spearmanr(a, b)
            dir_up = float((a > 0).mean())
            # all-gene genome-wide rho across the same window
            allc = ho.index.intersection(ref.index)
            rho_all, p_all = spearmanr(ho.reindex(allc), ref.reindex(allc))
            rows.append({"signature": sig, "heldout": gse, "n_genes": len(common),
                         "dir_up_rate": round(dir_up, 4), "rho_signature": round(float(rho), 4),
                         "p_signature": float(p), "rho_all_genes": round(float(rho_all), 4),
                         "n_all_genes": len(allc),
                         "pass_prereg": bool(dir_up >= 0.70 and rho >= 0.5)})
            print(sig, gse, "n=%d dir_up=%.3f rho_sig=%.3f rho_all=%.3f pass=%s" %
                  (len(common), dir_up, rho, rho_all, str(dir_up >= 0.70 and rho >= 0.5)), flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(S1, "phx_validation.tsv"), sep="\t", index=False)

if __name__ == "__main__":
    main()
