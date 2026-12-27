# -*- coding: utf-8 -*-
"""Define the four gene signatures strictly from control datasets (no infection data).

Frozen rule (prereg.md §6): FDR<0.05 & log2FC>=1 in both cohorts, top 200 by mean log2FC.
Documented fallback (prereg.md §9 deviation 2026-12-26): if the frozen intersection has <200 genes,
use a single fixed rule across all pre-registered control cohorts of that program:
  gene passes if P.Value<0.05 & log2FC>=0.5 in >=2 cohorts; rank by (n_pass desc, mean log2FC desc),
  take top 200. No infection dataset is ever used.
"""
import json, os
import pandas as pd

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
DE = os.path.join(S1, "de")

FIB_COHORTS = [("GSE222576", "ccl4_10w"), ("GSE29776", "bdl"), ("GSE130123", "ccl4")]
CAN_COHORTS = [("TCGA_LIHC", "tumor_vs_normal"), ("GSE14520", "tumor_vs_normal"),
               ("GSE36376", "tumor_vs_normal"), ("GSE76427", "tumor_vs_normal")]

def load(gse, label):
    p = os.path.join(DE, "%s__%s.tsv" % (gse, label))
    if not os.path.exists(p):
        raise FileNotFoundError(p)
    d = pd.read_csv(p, sep="\t")
    d = d.dropna(subset=["logFC", "adj.P.Val", "P.Value"])
    return d.set_index("gene")

def frozen_pick(cohorts, desc):
    ds = [load(g, l) for g, l in cohorts]
    c = set.intersection(*[set(d.index) for d in ds])
    keep = [g for g in c if all((d.loc[g, "adj.P.Val"] < 0.05) and (d.loc[g, "logFC"] >= 1) for d in ds)]
    s = pd.Series({g: sum(d.loc[g, "logFC"] for d in ds) / len(ds) for g in keep}).sort_values(ascending=False).head(200)
    print(desc, "FROZEN common_up", len(keep), "top200 range",
          round(s.min(), 3) if len(s) else float("nan"), "-", round(s.max(), 3) if len(s) else float("nan"), flush=True)
    return s, len(keep)

def fallback_pick(cohorts, desc):
    ds = [load(g, l) for g, l in cohorts]
    c = sorted(set.intersection(*[set(d.index) for d in ds]))
    n_pass = {}
    mean_lfc = {}
    passing = {}
    for g in c:
        ok = [f"{co[0]}__{co[1]}" for co, d in zip(cohorts, ds)
              if (d.loc[g, "P.Value"] < 0.05) and (d.loc[g, "logFC"] >= 0.5)]
        if len(ok) >= 2:
            ml = sum(d.loc[g, "logFC"] for d in ds) / len(ds)
            if ml > 0:  # require positive mean logFC across all cohorts (upregulated signature)
                n_pass[g] = len(ok)
                mean_lfc[g] = ml
                passing[g] = ";".join(ok)
    if not n_pass:
        return pd.Series(dtype=float), pd.DataFrame()
    df = pd.DataFrame({"gene": list(n_pass), "n_pass": list(n_pass.values()),
                       "mean_logFC": list(mean_lfc.values()), "passing_cohorts": list(passing.values())})
    df = df.sort_values(["n_pass", "mean_logFC"], ascending=[False, False]).head(200).reset_index(drop=True)
    print(desc, "FALLBACK eligible", len(df), "n>=3", int((df.n_pass >= 3).sum()),
          "mean_logFC range", round(df.mean_logFC.min(), 3), "-", round(df.mean_logFC.max(), 3), flush=True)
    return df.set_index("gene")["mean_logFC"], df

def pick_early_late():
    early_tps = ["phx_6h", "phx_12h", "phx_18h", "phx_24h"]
    late_tps = ["phx_72h", "phx_96h", "phx_168h", "phx_336h"]
    out = {}
    for name, tps in (("PHx_early", early_tps), ("PHx_late", late_tps)):
        best = {}
        for t in tps:
            fp = os.path.join(DE, "GSE278618__%s.tsv" % t)
            if not os.path.exists(fp): continue
            d = load("GSE278618", t)
            sel = d[(d["adj.P.Val"] < 0.05) & (d["logFC"] >= 1)]
            for g, v in sel["logFC"].items():
                if g not in best or v > best[g]: best[g] = v
        s = pd.Series(best).sort_values(ascending=False).head(200)
        out[name] = s
        print(name, "FROZEN candidates", len(best), "top200 range", round(s.min(), 2), "-", round(s.max(), 2), flush=True)
    return out

def main():
    sigs = pick_early_late()
    audit = {}
    provenance = []
    for name, k, cohorts in (("PHx_early", "PHx_early", None), ("PHx_late", "PHx_late", None)):
        audit[name] = {"rule": "frozen", "n_genes": len(sigs[k])}
        for g, v in sigs[k].items():
            provenance.append({"signature": name, "gene": g, "mean_logFC": round(float(v), 4),
                               "rule": "frozen", "n_pass": 1, "passing_cohorts": "GSE278618"})
    for name, cohorts in (("Fibrosis", FIB_COHORTS), ("Cancer", CAN_COHORTS)):
        s_frozen, n_frozen = frozen_pick(cohorts, name)
        if len(s_frozen) >= 200:
            sigs[name] = s_frozen
            audit[name] = {"rule": "frozen", "n_genes": len(s_frozen), "frozen_intersection": n_frozen}
            for g, v in s_frozen.items():
                provenance.append({"signature": name, "gene": g, "mean_logFC": round(float(v), 4),
                                   "rule": "frozen", "n_pass": len(cohorts), "passing_cohorts": "ALL"})
        else:
            s_fb, df_fb = fallback_pick(cohorts, name)
            sigs[name] = s_fb
            audit[name] = {"rule": "fallback (>=2 cohorts p<0.05 & logFC>=0.5)",
                           "n_genes": len(s_fb), "frozen_intersection": n_frozen,
                           "cohorts": ["%s__%s" % c for c in cohorts]}
            for g, row in df_fb.iterrows():
                provenance.append({"signature": name, "gene": g, "mean_logFC": round(float(row["mean_logFC"]), 4),
                                   "rule": "fallback", "n_pass": int(row["n_pass"]),
                                   "passing_cohorts": row["passing_cohorts"]})
    rows = []
    sets = {}
    for k, s in sigs.items():
        sets[k] = list(s.index)
        for g, v in s.items(): rows.append({"signature": k, "gene": g, "mean_logFC": round(float(v), 4)})
    pd.DataFrame(rows).to_csv(os.path.join(S1, "signatures.tsv"), sep="\t", index=False, encoding="utf-8-sig")
    pd.DataFrame(provenance).to_csv(os.path.join(S1, "signature_provenance.csv"), sep="\t", index=False, encoding="utf-8-sig")
    with open(os.path.join(S1, "signature_sets.json"), "w", encoding="utf8") as f:
        json.dump(sets, f, ensure_ascii=False, indent=1)
    with open(os.path.join(S1, "signature_audit.json"), "w", encoding="utf8") as f:
        json.dump(audit, f, ensure_ascii=False, indent=1)
    print("sizes", {k: len(v) for k, v in sets.items()}, flush=True)

if __name__ == "__main__":
    main()
