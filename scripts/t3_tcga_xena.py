# -*- coding: utf-8 -*-
"""Parse UCSC Xena TCGA-LIHC HiSeqV2 (log2 FPKM) into gene x sample matrix + group labels."""
import gzip, os, pandas as pd

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
D = os.path.join(S1, "geo_data", "TCGA_LIHC")
p = os.path.join(D, "HiSeqV2.gz")
with gzip.open(p, "rt", encoding="utf8", errors="replace") as f:
    df = pd.read_csv(f, sep="\t", index_col=0)
df.index = df.index.astype(str)
df = df[~df.index.duplicated(keep="first")]
df.to_csv(os.path.join(D, "matrix_gene.tsv"), sep="\t", encoding="utf8", float_format="%.5f")
codes = [str(c)[13:15] for c in df.columns]
groups = ["tumor" if c == "01" else ("normal" if c == "11" else "EXCLUDE") for c in codes]
with open(os.path.join(D, "sample_metadata.tsv"), "w", encoding="utf8") as f:
    f.write("sample_index\ttitle\tcharacteristics\tsupplementary_urls\n")
    for i, (c, g) in enumerate(zip(df.columns, groups)):
        f.write("%d\t%s\t%s\t%s\n" % (i, c, g, "UCSC_Xena_TCGA_LIHC_HiSeqV2"))
print("TCGA-LIHC", df.shape, pd.Series(groups).value_counts().to_dict(), flush=True)
