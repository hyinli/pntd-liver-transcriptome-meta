# -*- coding: utf-8 -*-
"""Build unified per-sample group table for all datasets entering T3 (keyed by matrix column index)."""
import os, sys
import pandas as pd

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
GD = os.path.join(S1, "geo_data")
sys.path.insert(0, os.path.join(S1, "scripts"))
from group_rules import RULES as INF_RULES
from control_group_rules import RULES as CTL_RULES

ALL = list(INF_RULES.keys()) + list(CTL_RULES.keys()) + ["TCGA_LIHC"]

def main():
    rows = []
    for g in ALL:
        p = os.path.join(GD, g, "sample_metadata.tsv")
        if not os.path.exists(p):
            print("MISSING", g); continue
        m = pd.read_csv(p, sep="\t", dtype=str).fillna("")
        fn = INF_RULES[g][1] if g in INF_RULES else (CTL_RULES[g] if g in CTL_RULES else None)
        for _, r in m.iterrows():
            if fn is None:
                grp, tp, batch = r["characteristics"], "", ""
            else:
                grp, tp, batch = fn(r["title"], r["characteristics"])
            rows.append({"GSE": g, "col_index": int(r["sample_index"]), "title": r["title"],
                         "group": grp, "timepoint": tp, "batch": batch,
                         "set": "infection" if g in INF_RULES else "control"})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(S1, "sample_groups.tsv"), sep="\t", index=False, encoding="utf-8")
    print("rows", len(df), "UNKNOWN", (df.group == "UNKNOWN").sum(), "EXCLUDE", (df.group == "EXCLUDE").sum())
    print(df.groupby(["GSE", "group"]).size().to_string())

if __name__ == "__main__":
    main()
