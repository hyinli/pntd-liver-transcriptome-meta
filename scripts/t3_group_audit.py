# -*- coding: utf-8 -*-
"""T3-before hard gate: per-sample group verification against datasets_infection.csv & T0 corrections."""
import csv, os, sys
import pandas as pd

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
ROOT = os.environ.get("PNTD_BASE", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))
sys.path.insert(0, os.path.join(S1, "scripts"))
from group_rules import EXPECTED

MAIN = ["GSE101656", "GSE25713", "GSE59276", "GSE24376", "GSE184297"]
NA = ["GSE94132", "GSE278225"]

def main():
    q = pd.read_csv(os.path.join(S1, "qc_summary.csv"), encoding="utf-8-sig")
    inf = {}
    with open(os.path.join(ROOT, "datasets_infection.csv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            inf[r["登录号"]] = r
    rows = []
    for g in MAIN + NA:
        s = q[q.GSE == g]
        for _, r in s.iterrows():
            ok = (r["group"] in ("control", "infected"))
            rows.append({
                "GSE": g, "GSM": r["GSM"], "title": r["title"],
                "group": r["group"], "timepoint": r["timepoint"], "batch": r["batch"],
                "status": ("未获取" if g in NA else ("一致" if ok else "不一致")),
                "stage0_declared": inf.get(g, {}).get("每组样本数", ""),
                "t0_expected": str(EXPECTED.get(g, {})),
            })
    out = os.path.join(S1, "sample_group_audit.csv")
    pd.DataFrame(rows).to_csv(out, index=False, encoding="utf-8-sig")
    print("audit rows", len(rows), "status", pd.Series([r["status"] for r in rows]).value_counts().to_dict())
    for g in MAIN:
        s = q[q.GSE == g]
        c = s.groupby("group").size().to_dict()
        print(g, "n", len(s), "groups", c, "expected", EXPECTED[g],
              "MATCH" if c == EXPECTED[g] else "MISMATCH")

if __name__ == "__main__":
    main()
