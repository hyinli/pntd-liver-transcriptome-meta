# -*- coding: utf-8 -*-
"""T2: assemble per-GSE expression matrices from downloaded GEO supplementary files,
verify sample-level groups, and compute QC metrics -> qc_summary.csv."""
import gzip, os, re, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from group_rules import RULES, EXPECTED

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
ROOT = os.path.join(S1, "geo_data")
QC_PATH = os.path.join(S1, "qc_summary.csv")

def open_text(path):
    op = gzip.open if path.endswith(".gz") else open
    return op(path, "rt", encoding="utf8", errors="replace")

def series_sample_meta(path):
    """Return dict GSM -> (title, characteristics) from series matrix header."""
    txt = open_text(path).read()
    def field(prefix):
        for l in txt.splitlines():
            if l.startswith(prefix + "\t"):
                return [x.strip().strip('"') for x in l.split("\t")[1:]]
        return []
    acc = field("!Sample_geo_accession")
    tit = field("!Sample_title")
    ch = [l.split("\t")[1:] for l in txt.splitlines() if l.startswith("!Sample_characteristics_ch1\t")]
    out = {}
    for i, a in enumerate(acc):
        out[a] = (tit[i] if i < len(tit) else "",
                  "; ".join(c[i].strip().strip('"') for c in ch if i < len(c)))
    return out

def parse_series_matrix_table(path):
    """Return DataFrame (rows=features, cols=GSM) or None."""
    txt = open_text(path).read()
    m = re.search(r"!series_matrix_table_begin\n(.*?)\n!series_matrix_table_end", txt, re.S)
    if not m: return None
    from io import StringIO
    df = pd.read_csv(StringIO(m.group(1)), sep="\t", index_col=0)
    df = df.apply(pd.to_numeric, errors="coerce")
    return df.dropna(axis=1, how="all")

def parse_per_sample(path):
    """Return (Series, matrix_type) for one GSM supplementary file."""
    header = open_text(path).readline().rstrip("\n").split("\t")
    from io import StringIO
    txt = open_text(path).read()
    df = pd.read_csv(StringIO(txt), sep="\t", index_col=0, low_memory=False)
    df = df.apply(pd.to_numeric, errors="coerce")
    if "expected_count" in df.columns:
        return df["expected_count"].dropna(), "rsem_expected_count"
    cols = [c for c in df.columns if c.lower() in ("count", "counts", "raw_count", "read_count")]
    if cols:
        return df[cols[0]].dropna(), "count_matrix"
    num = df.select_dtypes(include=[np.number])
    if num.shape[1] == 1:
        return num.iloc[:, 0].dropna(), "single_value"
    # multi-column (e.g. expression matrix): handled at GSE level, not per-sample
    return None, "multi_column"

def build_matrix(gse, meta):
    """Return (DataFrame, matrix_type, source_desc)."""
    d = os.path.join(ROOT, gse)
    files = {f: os.path.join(d, f) for f in os.listdir(d)
             if f not in ("sample_metadata.tsv", "matrix_raw.tsv", "dataset_summary.csv")
             and not f.endswith("_series_matrix.txt.gz")}

    # Case 0: series matrix expression table(s) (may be split by platform)
    mats = [parse_series_matrix_table(os.path.join(d, f))
            for f in sorted(os.listdir(d))
            if f.endswith("_series_matrix.txt.gz") and f.startswith(gse)]
    mats = [m for m in mats if m is not None and m.shape[0] >= 10 and m.shape[1] >= 3]
    if mats:
        df = mats[0] if len(mats) == 1 else mats[0].combine_first(mats[1])
        for m in mats[1:]:
            df = df.combine_first(m)
        df = df.dropna(axis=0, how="all")
        med = df.median(axis=0).abs().median()
        if med < 0.5 and df.min().min() > -20 and df.max().max() < 20:
            return df, "log_ratio_centered", "GEO_series_matrix_table(centered_log_ratio,%d platform)" % len(mats)
        return df, "series_matrix_intensity", "GEO_series_matrix_table(intensity,%d platform)" % len(mats)

    gsm_of = {}
    for _, row in meta.iterrows():
        for u in str(row["supplementary_urls"]).split(" | "):
            m = re.search(r"(GSM\d{6,})", u)
            if m: gsm_of[os.path.basename(u)] = m.group(1)

    # Case 1: per-sample files keyed by GSM
    per_sample = {}
    mtype = None
    for fn, p in files.items():
        gsm = gsm_of.get(fn) or (re.search(r"(GSM\d{6,})", fn).group(1) if re.search(r"(GSM\d{6,})", fn) else None)
        if not gsm: continue
        s, mt = parse_per_sample(p)
        if s is not None:
            per_sample[gsm] = s
            mtype = mt
    if per_sample and len(per_sample) >= 2:
        df = pd.DataFrame(per_sample)
        df = df[~df.index.duplicated(keep="first")]
        return df, mtype, "GEO_per_sample_supp:%d files" % len(per_sample)

    # Case 2: single packaged matrix file
    for fn, p in files.items():
        if "matrix" in fn.lower() or "count" in fn.lower() or "expr" in fn.lower():
            try:
                from io import StringIO
                head = open_text(p).readline().rstrip("\n").split("\t")
                if len(head) >= 3:
                    df = pd.read_csv(StringIO(open_text(p).read()), sep="\t", index_col=0, low_memory=False)
                    df = df.apply(pd.to_numeric, errors="coerce")
                    df = df.select_dtypes(include=[np.number])
                    if df.shape[1] >= 3:
                        return df, "packaged_matrix", "GEO_supp_matrix:" + fn
            except Exception as e:
                print("  parse err", fn, repr(e)[:70], flush=True)

    # Case 3: series matrix expression table
    mp = os.path.join(d, gse + "_series_matrix.txt.gz")
    if os.path.exists(mp):
        df = parse_series_matrix_table(mp)
        if df is not None and df.shape[1] >= 3:
            med = df.median(axis=0).abs().median()
            if med < 0.5 and df.min().min() > -20 and df.max().max() < 20:
                return df, "log_ratio_centered", "GEO_series_matrix_table(centered_log_ratio)"
            return df, "series_matrix_intensity", "GEO_series_matrix_table(intensity)"
    return None, "NONE", "unavailable"

def qc_metrics(df, groups, is_counts, is_centered=False):
    """Compute QC per sample; return DataFrame."""
    n = df.shape[1]
    if is_centered:
        lib = df.median(axis=0)
        det = (df.abs() > 0.5).sum(axis=0)
        log = df.copy()
    elif is_counts:
        lib = df.sum(axis=0)
        det = (df > 0).sum(axis=0)
        cpm = df.div(lib.replace(0, np.nan), axis=1) * 1e6
        log = np.log2(cpm + 1)
    else:
        lib = df.median(axis=0)
        det = (df > np.nanpercentile(df.values, 25)).sum(axis=0)
        K = 1000
        ref = np.nanpercentile(df.values[~np.isnan(df.values)], np.linspace(0, 100, K))
        log = pd.DataFrame(index=df.index, columns=df.columns, dtype=float)
        for c in df.columns:
            v = np.sort(df[c].dropna().values)
            if len(v):
                pos = (np.arange(len(v)) + 0.5) / len(v) * (K - 1)
                mapped = np.interp(pos, np.arange(K), ref)
                log[c] = np.interp(np.searchsorted(v, df[c].values), np.arange(len(v)), mapped)
        log = np.log2(np.maximum(log, 0) + 1)
    # top variable genes for PCA and correlation; row-mean impute NaNs (platform merge)
    var = log.var(axis=1).sort_values(ascending=False)
    top = log.loc[var.index[:min(2000, len(var))]].copy()
    top = top.apply(lambda r: r.fillna(r.mean()), axis=1) if top.isna().any().any() else top
    corr_src = log.apply(lambda r: r.fillna(r.mean()), axis=1) if not is_counts else top
    X = top.sub(top.mean(axis=1), axis=0).values.T if top.shape[1] >= 3 else np.zeros((n, 2))
    if X.shape[1] >= 2 and n >= 3:
        U, S, Vt = np.linalg.svd(X, full_matrices=False)
        pc = U[:, :2] * S[:2]
        ev = (S ** 2 / max((X ** 2).sum(), 1e-9))[:2]
    else:
        pc = np.zeros((n, 2)); ev = np.array([np.nan, np.nan])
    if corr_src.shape[1] >= 3 and corr_src.shape[0] >= 10:
        corr = corr_src.corr()
    else:
        corr = pd.DataFrame(np.eye(n), index=df.columns, columns=df.columns)

    rows = []
    for i, c in enumerate(df.columns):
        grp = groups.get(c, ("UNKNOWN", "", ""))
        plat_only = grp[2].startswith("GPL")
        same = [o for o in df.columns if o != c and groups.get(o, ("", "", ""))[0] == grp[0]
                and groups.get(o, ("", "", ""))[1] == grp[1]
                and (not plat_only or groups.get(o, ("", "", ""))[2] == grp[2])
                and grp[0] != "UNKNOWN"]
        if len(same) < 2:
            same = [o for o in df.columns if o != c and groups.get(o, ("", "", ""))[0] == grp[0]
                    and (not plat_only or groups.get(o, ("", "", ""))[2] == grp[2])
                    and grp[0] != "UNKNOWN"]
        same = [o for o in same if o in top.columns]
        same = [o for o in same if o in corr_src.columns]
        cc, dist = np.nan, np.nan
        if same and c in corr_src.columns:
            centroid = corr_src[same].mean(axis=1)
            if is_centered:
                dist = float(np.sqrt(np.mean((corr_src[c].values - centroid.values) ** 2)))
            else:
                cc = np.corrcoef(corr_src[c].values, centroid.values)[0, 1]
        rows.append({"GSM": c, "group": grp[0], "timepoint": grp[1], "batch": grp[2],
                     "library_size_or_median": round(float(lib.get(c, np.nan)), 2),
                     "detected_features": int(det.get(c, 0)),
                     "PC1": round(float(pc[i, 0]), 3), "PC2": round(float(pc[i, 1]), 3),
                     "PC1_var": round(float(ev[0]), 4), "PC2_var": round(float(ev[1]), 4),
                     "corr_to_group_centroid": round(float(cc), 4) if cc == cc else np.nan,
                     "rmsd_to_group_centroid": round(dist, 4) if dist == dist else np.nan})
    q = pd.DataFrame(rows)
    # outlier rule (prereg §5.5; centered matrices use RMSD rule, documented as deviation)
    flags, reasons = [], []
    for _, r in q.iterrows():
        out, why = False, ""
        for col in ("PC1", "PC2"):
            v = q[col].dropna().values
            if len(v) >= 4:
                med = np.median(v); mad = np.median(np.abs(v - med))
                if mad > 0 and abs(r[col] - med) > 3 * 1.4826 * mad:
                    out = True; why += col + "_MAD3;"
        if is_centered:
            v = q["rmsd_to_group_centroid"].dropna().values
            if len(v) >= 4:
                med = np.median(v); mad = np.median(np.abs(v - med))
                if mad > 0 and r["rmsd_to_group_centroid"] > med + 3 * 1.4826 * mad:
                    out = True; why += "RMSD_MAD3;"
        elif r["corr_to_group_centroid"] == r["corr_to_group_centroid"] and r["corr_to_group_centroid"] < 0.8:
            out = True; why += "corr<0.8;"
        flags.append(out); reasons.append(why)
    q["outlier"] = flags; q["outlier_reason"] = reasons
    return q

def main():
    gses = sys.argv[1:] or list(RULES.keys())
    qc_all, prov = [], []
    for gse in gses:
        d = os.path.join(ROOT, gse)
        mp = os.path.join(d, "sample_metadata.tsv")
        if not os.path.exists(mp):
            print("SKIP", gse, "no metadata", flush=True); continue
        meta = pd.read_csv(mp, sep="\t", dtype=str).fillna("")
        smeta = {}
        for f in sorted(os.listdir(d)):
            if f.endswith("_series_matrix.txt.gz") and f.startswith(gse):
                smeta.update(series_sample_meta(os.path.join(d, f)))
        rule = RULES.get(gse)
        if rule:
            exp_n, fn = rule
            groups = {}
            for _, r in meta.iterrows():
                gsm = None
                for u in r["supplementary_urls"].split(" | "):
                    m = re.search(r"(GSM\d{6,})", u)
                    if m: gsm = m.group(1); break
                key = gsm or r["title"]
                groups[key] = fn(r["title"], r["characteristics"])
            for gsm, (t, c) in smeta.items():
                if gsm not in groups:
                    groups[gsm] = fn(t, c)
        else:
            groups = {}
        title_of = {g: t for g, (t, c) in smeta.items()}
        for _, r in meta.iterrows():
            for u in r["supplementary_urls"].split(" | "):
                m = re.search(r"(GSM\d{6,})", u)
                if m: title_of[m.group(1)] = r["title"]
        df, mtype, src = build_matrix(gse, meta)
        if df is None:
            print("UNAVAILABLE", gse, flush=True); continue
        # align column names to GSM where possible
        df.to_csv(os.path.join(d, "matrix_raw.tsv"), sep="\t", float_format="%.4g")
        is_counts = mtype in ("rsem_expected_count", "count_matrix", "single_value")
        q = qc_metrics(df, groups, is_counts, is_centered=(mtype == "log_ratio_centered"))
        q.insert(0, "GSE", gse)
        q.insert(1, "title", [title_of.get(g, g) for g in q["GSM"]])
        q["matrix_type"] = mtype
        q["source"] = src
        qc_all.append(q)
        grp_counts = q.groupby("group").size().to_dict()
        print("OK", gse, "matrix", df.shape, mtype, "groups", grp_counts, "outliers", int(q["outlier"].sum()), flush=True)
        if gse in EXPECTED:
            exp = EXPECTED[gse]
            if grp_counts != exp:
                print("  !! GROUP MISMATCH vs expected", exp, flush=True)
        pd.DataFrame([{"GSE": gse, "matrix_type": mtype, "source": src,
                       "n_features": df.shape[0], "n_samples": df.shape[1],
                       "groups": str(grp_counts), "outliers": int(q["outlier"].sum())} for _ in [0]]).to_csv(
            os.path.join(d, "dataset_summary.csv"), index=False)
    if qc_all:
        out = pd.concat(qc_all, ignore_index=True)
        out.to_csv(QC_PATH, index=False, encoding="utf-8-sig")
        print("WROTE", QC_PATH, out.shape, flush=True)

if __name__ == "__main__":
    main()
