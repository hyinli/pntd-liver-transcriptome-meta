# -*- coding: utf-8 -*-
"""Fetch TCGA-CHOL expression (UCSC Xena HiSeqV2) and clinical matrix."""
import os, gzip, urllib.request
import pandas as pd

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
OUT = os.path.join(S1, "geo_data", "TCGA_CHOL")
os.makedirs(OUT, exist_ok=True)
UA = {"User-Agent": "Mozilla/5.0"}

def fetch(url, path):
    if not os.path.exists(path):
        b = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=180).read()
        open(path, "wb").write(b)
    return path

expr_p = fetch("https://tcga.xenahubs.net/download/TCGA.CHOL.sampleMap/HiSeqV2.gz", os.path.join(OUT, "HiSeqV2.gz"))
clin_p = fetch("https://tcga.xenahubs.net/download/TCGA.CHOL.sampleMap/CHOL_clinicalMatrix", os.path.join(OUT, "CHOL_clinicalMatrix.tsv"))
expr = pd.read_csv(expr_p, sep="\t", index_col=0)
clin = pd.read_csv(clin_p, sep="\t")
expr = expr.loc[:, [c for c in expr.columns if c in set(clin.sampleID)]]
expr.to_csv(os.path.join(OUT, "matrix_gene.tsv"), sep="\t")
groups = pd.DataFrame({"sample_index": range(len(expr.columns)), "title": expr.columns,
                       "characteristics": ["tumor" if str(c).split("-")[3][:2] == "01" else "normal" for c in expr.columns],
                       "supplementary_urls": "UCSC_Xena_TCGA_CHOL_HiSeqV2"})
groups.to_csv(os.path.join(OUT, "sample_metadata.tsv"), sep="\t", index=False)
print("TCGA_CHOL expr", expr.shape, "groups", groups.characteristics.value_counts().to_dict())
print("clinical", clin.shape, "cols", [c for c in clin.columns if any(k in c.lower() for k in ["stage","grade","day","status","age","gender"])][:30])
