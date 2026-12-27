# -*- coding: utf-8 -*-
"""Rebuild GSE14520 sample_metadata.tsv from both platform series matrices (488 GSM)."""
import gzip, os, pandas as pd
GD = os.path.join(os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))), "geo_data")
d = os.path.join(GD, "GSE14520")
rows = {}
for gpl in ("GPL3921", "GPL571"):
    p = os.path.join(d, "GSE14520-%s_series_matrix.txt.gz" % gpl)
    with gzip.open(p, "rt", encoding="utf8", errors="replace") as f:
        acc = tit = ch = None
        for l in f:
            if l.startswith("!Sample_geo_accession"): acc = [x.strip('"') for x in l.rstrip("\n").split("\t")[1:]]
            elif l.startswith("!Sample_title"): tit = [x.strip('"') for x in l.rstrip("\n").split("\t")[1:]]
            elif l.startswith("!Sample_characteristics_ch1") and ch is None: ch = [x.strip('"') for x in l.rstrip("\n").split("\t")[1:]]
            if acc and tit and ch: break
    print(gpl, "samples", len(acc), flush=True)
    for i, a in enumerate(acc):
        rows[a] = (tit[i], ch[i], gpl)
raw = pd.read_csv(os.path.join(d, "matrix_raw.tsv"), sep="\t", index_col=0, nrows=1)
cols = list(raw.columns)
print("matrix cols", len(cols), "meta rows", len(rows), "missing", len([c for c in cols if c not in rows]), flush=True)
with open(os.path.join(d, "sample_metadata.tsv"), "w", encoding="utf8") as f:
    f.write("sample_index\ttitle\tcharacteristics\tsupplementary_urls\n")
    for i, c in enumerate(cols):
        t, ch, gpl = rows.get(c, ("", "", ""))
        f.write("%d\t%s\t%s\t%s\n" % (i, t, ch, gpl))
print("written", len(cols), flush=True)
