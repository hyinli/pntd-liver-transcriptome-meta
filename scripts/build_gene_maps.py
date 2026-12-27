# -*- coding: utf-8 -*-
"""Build probe/transcript -> gene symbol maps for every GEO platform used."""
import gzip, io, os, sys, urllib.request
import pandas as pd

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
PDIR = os.path.join(S1, "geo_data", "_platforms")
os.makedirs(PDIR, exist_ok=True)
UA = {"User-Agent": "Mozilla/5.0 (academic-metadata/1.0)"}

# gpl -> (source_type, pref, symbol_candidates)
PLATFORMS = {
    "GPL1261":  ("annot", "GPL1nnn",  ["Gene symbol"]),
    "GPL6887":  ("annot", "GPL6nnn",  ["Gene symbol"]),
    "GPL6885":  ("annot", "GPL6nnn",  ["Gene symbol"]),
    "GPL1355":  ("annot", "GPL1nnn",  ["Gene symbol"]),
    "GPL3921":  ("annot", "GPL3nnn",  ["Gene symbol"]),
    "GPL571":   ("annot", "GPLnnn",   ["Gene symbol"]),
    "GPL10558": ("annot", "GPL10nnn", ["Gene symbol"]),
    "GPL81":    ("annot", "GPLnnn",   ["Gene symbol"]),
    "GPL10984": ("soft",  "GPL10nnn", ["gene_symbol_Ensembl*", "Name", "Gene symbol"]),
    "GPL10985": ("soft",  "GPL10nnn", ["gene_symbol_Ensembl*", "Name", "Gene symbol"]),
    "GPL22598": ("soft",  "GPL22nnn", ["GeneSymbol", "Gene symbol"]),
    "GPL20668": ("soft",  "GPL20nnn", ["Gene Name", "Gene symbol"]),
    "GPL25663": ("soft",  "GPL25nnn", ["GeneID", "GeneSymbol", "Gene symbol"]),
    "GPL13912": ("soft",  "GPL13nnn", ["GENE_SYMBOL", "GeneSymbol", "Gene symbol", "GENE_NAME"]),
}

def clean_sym(s):
    s = str(s).strip()
    if not s or s.lower() in ("nan", "null", "none", "--"):
        return ""
    # take first symbol in "A///B" or "A; B"
    s = s.replace("///", "///").split("///")[0].split(";")[0].strip()
    return s

def parse_lines(lines, cands):
    hdr = None; rows = []
    for l in lines:
        s = l.rstrip("\n").rstrip("\r")
        if hdr is None:
            if "!platform_table_begin" in s:
                continue
            if s.startswith("ID\t") or s.startswith("ID "):
                hdr = s.strip("\t").split("\t")
                continue
            continue
        if s.startswith("!platform_table_end") or not s:
            break
        p = s.split("\t")
        if p:
            rows.append(p)
    if hdr is None:
        return None, 0
    ci = next((hdr.index(c) for c in cands if c in hdr), None)
    if ci is None:
        low = [h.lower() for h in hdr]
        ci = next((i for i, h in enumerate(low) if any(c.lower() == h for c in cands)), None)
    if ci is None:
        print("  NO SYMBOL COL", hdr[:12], flush=True)
        return None, 0
    d = {}
    for p in rows:
        if len(p) > max(0, ci):
            sym = clean_sym(p[ci])
            if sym:
                d[p[0]] = sym
    return d, len(rows)

def load_map(gpl, kind, pref, cands):
    out = os.path.join(PDIR, "probe2symbol_%s.tsv" % gpl)
    if os.path.exists(out):
        return pd.read_csv(out, sep="\t", dtype=str).fillna("")
    if kind == "annot":
        p = os.path.join(PDIR, "%s.annot.gz" % gpl)
        if os.path.exists(p):
            with gzip.open(p, "rt", encoding="utf8", errors="replace") as f:
                d, n = parse_lines(f, cands)
        else:
            d, n = None, 0
    else:
        u = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/%s/%s/soft/%s_family.soft.gz" % (pref, gpl, gpl)
        try:
            r = urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=60)
            with gzip.GzipFile(fileobj=r) as g:
                d, n = parse_lines((x.decode("utf8", "replace") for x in g), cands)
            r.close()
        except Exception as e:
            print("  SOFT ERR", gpl, repr(e)[:100], flush=True)
            d, n = None, 0
    if not d:
        print("FAIL", gpl, kind, flush=True)
        return pd.DataFrame(columns=["probe", "symbol"])
    df = pd.DataFrame({"probe": list(d.keys()), "symbol": list(d.values())})
    df.to_csv(out, sep="\t", index=False, encoding="utf8")
    print("OK", gpl, kind, "probes", n, "mapped", len(df), flush=True)
    return df

def main():
    for gpl, (kind, pref, cands) in PLATFORMS.items():
        load_map(gpl, kind, pref, cands)
    # GSE101656: RSEM transcript_id(s) -> mm9 kgXref geneSymbol
    p = os.path.join(PDIR, "mm9_kgXref.txt.gz")
    d = {}
    with gzip.open(p, "rt", encoding="utf8", errors="replace") as f:
        for l in f:
            a = l.rstrip("\n").split("\t")
            if len(a) >= 5 and a[4].strip():
                d[a[0]] = clean_sym(a[4])
    out = os.path.join(PDIR, "probe2symbol_UCSC_mm9.tsv")
    pd.DataFrame({"probe": list(d.keys()), "symbol": list(d.values())}).to_csv(out, sep="\t", index=False, encoding="utf8")
    print("OK UCSC_mm9", len(d), flush=True)

if __name__ == "__main__":
    main()
