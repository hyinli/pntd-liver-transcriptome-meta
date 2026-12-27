# -*- coding: utf-8 -*-
"""Map probe/transcript-level expression matrices to gene symbols (mouse space where 1:1 possible)."""
import gzip, os, re, sys
import numpy as np
import pandas as pd

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
GD = os.path.join(S1, "geo_data")
PD = os.path.join(GD, "_platforms")

SINGLE_GPL = {
    "GSE25713": "GPL6887", "GSE59276": "GPL6885", "GSE184297": "GPL25663",
    "GSE278618": "GPL1261", "GSE222576": "GPL22598", "GSE29776": "GPL81",
    "GSE6998": "GPL1261", "GSE20425": "GPL81", "GSE20426": "GPL1261",
    "GSE70593": "GPL20668", "GSE130123": "GPL13912",
    "GSE14520": "GPL3921", "GSE36376": "GPL10558", "GSE76427": "GPL10558",
    "GSE55434": "GPL1355",
}
ENTREZ_SYMBOL = None

def load_map(gpl):
    p = os.path.join(PD, "probe2symbol_%s.tsv" % gpl)
    if not os.path.exists(p):
        return {}
    d = pd.read_csv(p, sep="\t", dtype=str).fillna("")
    return dict(zip(d["probe"], d["symbol"]))

def load_entrez_mouse():
    global ENTREZ_SYMBOL
    if ENTREZ_SYMBOL is None:
        d = pd.read_csv(os.path.join(PD, "entrez2symbol_mouse.tsv"), sep="\t", dtype=str).fillna("")
        ENTREZ_SYMBOL = dict(zip(d["ENTREZID"], d["SYMBOL"]))
    return ENTREZ_SYMBOL

def to_log(df, is_count):
    x = df.apply(pd.to_numeric, errors="coerce")
    if is_count:
        return np.log2(np.maximum(x, 0) + 1)
    # already log2 or log-ratio intensity; if values look like raw intensity (>50 median), log2
    med = np.nanmedian(x.values)
    if med > 50 and np.nanmax(x.values) > 200:
        return np.log2(np.maximum(x, 1))
    return x

def aggregate(df, sym_series, min_frac=0.5):
    """Average log2 values per symbol; drop unmapped and symbols with <min_frac non-NaN."""
    s = pd.Series(np.asarray(sym_series, dtype=str), index=df.index).fillna("")
    keep = (s != "").values
    out = df.loc[keep].copy()
    out["__sym"] = s.values[keep]
    out = out.groupby("__sym", sort=True).mean()
    out = out.dropna(thresh=max(1, int(out.shape[1] * min_frac)))
    return out

def build_gse101656():
    d = os.path.join(GD, "GSE101656")
    meta = pd.read_csv(os.path.join(d, "sample_metadata.tsv"), sep="\t", dtype=str).fillna("")
    gsm2file = {}
    for _, r in meta.iterrows():
        for u in r["supplementary_urls"].split(" | "):
            m = re.search(r"(GSM\d{6,})", u)
            if m:
                gsm2file[m.group(1)] = os.path.basename(u)
    uc = load_map("UCSC_mm9")
    cols = {}; gid2sym = {}
    for gsm, fn in gsm2file.items():
        p = os.path.join(d, fn)
        if not os.path.exists(p):
            print("  MISSING", fn, flush=True); continue
        vals = {}
        with gzip.open(p, "rt", encoding="utf8", errors="replace") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            gi = hdr.index("gene_id"); ti = hdr.index("transcript_id(s)"); ci = hdr.index("expected_count")
            for l in f:
                a = l.rstrip("\n").split("\t")
                if len(a) <= max(gi, ti, ci): continue
                t0 = a[ti].split(",")[0].strip()
                gid = a[gi]
                if gid not in gid2sym:
                    gid2sym[gid] = uc.get(t0, "")
                try:
                    vals[gid] = float(a[ci])
                except Exception:
                    vals[gid] = np.nan
        cols[gsm] = vals
    raw = pd.DataFrame(cols)
    sym = pd.Series(gid2sym).reindex(raw.index).fillna("")
    cnt_out = aggregate(raw, sym)
    cnt_out.to_csv(os.path.join(d, "matrix_count_gene.tsv"), sep="\t", encoding="utf8", float_format="%.2f")
    out = aggregate(to_log(raw, True), sym)
    return out, "UCSC_mm9(kgXref)", raw.shape, int((sym != "").sum())

def platform_of_columns(gse, cols):
    if gse in SINGLE_GPL:
        return {c: SINGLE_GPL[gse] for c in cols}
    if gse == "GSE24376":
        q = pd.read_csv(os.path.join(S1, "qc_summary.csv"), encoding="utf-8-sig")
        b = dict(zip(q["GSM"], q["batch"]))
        return {c: b.get(c, "GPL10984") for c in cols}
    if gse == "GSE14520":
        m = {}
        for gpl in ("GPL3921", "GPL571"):
            p = os.path.join(GD, gse, "%s-%s_series_matrix.txt.gz" % (gse, gpl))
            with gzip.open(p, "rt", encoding="utf8", errors="replace") as f:
                for l in f:
                    if l.startswith("!Sample_geo_accession"):
                        for g in l.rstrip("\n").split("\t")[1:]:
                            m[g.strip('"')] = gpl
                        break
        return {c: m.get(c, "GPL3921") for c in cols}
    return {}

def main(gse_list):
    rows = []
    for gse in gse_list:
        d = os.path.join(GD, gse)
        p = os.path.join(d, "matrix_raw.tsv")
        if gse == "GSE101656":
            out, src, raw_shape, nm = build_gse101656()
        else:
            if not os.path.exists(p):
                print("SKIP", gse, "no matrix", flush=True); continue
            raw = pd.read_csv(p, sep="\t", index_col=0, dtype=str)
            raw.index = raw.index.astype(str)
            raw = raw.loc[:, [c for c in raw.columns if not str(c).startswith("Unnamed")]]
            is_count = gse.startswith("TCGA")
            log = to_log(raw, is_count)
            pmap = platform_of_columns(gse, list(log.columns))
            syms = {}
            used = {}
            for gpl in sorted(set(pmap.values())):
                mp = load_map(gpl)
                if gpl == "GPL25663":
                    ez = load_entrez_mouse()
                    mp = {k: ez.get(v, "") for k, v in mp.items()}
                used[gpl] = len(mp)
                for c in [c for c, v in pmap.items() if v == gpl]:
                    syms[c] = log.index.map(lambda x: mp.get(x, ""))
            sym_df = pd.DataFrame(syms)
            # for multi-platform: aggregate each platform separately then combine by symbol
            if len(set(pmap.values())) > 1:
                parts = []
                for gpl in sorted(set(pmap.values())):
                    cs = [c for c, v in pmap.items() if v == gpl]
                    mp = load_map(gpl)
                    if gpl == "GPL25663":
                        ez = load_entrez_mouse(); mp = {k: ez.get(v, "") for k, v in mp.items()}
                    parts.append(aggregate(log[cs], log.index.map(lambda x: mp.get(x, ""))))
                out = pd.concat(parts, axis=1)
                out = out.groupby(level=0).mean()
            else:
                out = aggregate(log, sym_df.iloc[:, 0])
            src = "+".join(sorted(set(pmap.values())))
            raw_shape = raw.shape
            nm = sum(1 for _, s in syms.items() for v in s if v)
        out.to_csv(os.path.join(d, "matrix_gene.tsv"), sep="\t", encoding="utf8", float_format="%.5f")
        rows.append({"GSE": gse, "raw_rows": raw_shape[0], "raw_cols": raw_shape[1],
                     "mapped_features": nm, "gene_rows": out.shape[0], "platforms": src})
        print("OK", gse, "raw", raw_shape, "-> genes", out.shape,
              "loss %.1f%%" % (100 * (1 - nm / max(1, raw_shape[0]))), flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(S1, "gene_mapping_stats.csv"), index=False, encoding="utf-8-sig")

if __name__ == "__main__":
    main(sys.argv[1:])
