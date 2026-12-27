# -*- coding: utf-8 -*-
"""T7: regenerate the four control-defined signatures with top_n=100 and top_n=300."""
import os, json
import pandas as pd
import t3_signatures as T

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))


def build(top_n):
    sigs = {}
    early_tps = ["phx_6h", "phx_12h", "phx_18h", "phx_24h"]
    late_tps = ["phx_72h", "phx_96h", "phx_168h", "phx_336h"]
    for name, tps in (("PHx_early", early_tps), ("PHx_late", late_tps)):
        best = {}
        for t in tps:
            fp = os.path.join(T.DE, "GSE278618__%s.tsv" % t)
            if not os.path.exists(fp):
                continue
            d = T.load("GSE278618", t)
            sel = d[(d["adj.P.Val"] < 0.05) & (d["logFC"] >= 1)]
            for g, v in sel["logFC"].items():
                if g not in best or v > best[g]:
                    best[g] = v
            sigs[name] = list(pd.Series(best).sort_values(ascending=False).head(top_n).index)
    for name, cohorts in (("Fibrosis", T.FIB_COHORTS), ("Cancer", T.CAN_COHORTS)):
        s_frozen, _ = T.frozen_pick(cohorts, name)
        if len(s_frozen) >= top_n:
            sigs[name] = list(s_frozen.head(top_n).index)
        else:
            s_fb, _ = T.fallback_pick(cohorts, name)
            sigs[name] = list(s_fb.head(top_n).index)
    out = os.path.join(S1, "signature_sets_t7_%d.json" % top_n)
    with open(out, "w", encoding="utf8") as f:
        json.dump(sigs, f, ensure_ascii=False, indent=1)
    print("top_n", top_n, "sizes", {k: len(v) for k, v in sigs.items()}, flush=True)


if __name__ == "__main__":
    build(100)
    build(300)
