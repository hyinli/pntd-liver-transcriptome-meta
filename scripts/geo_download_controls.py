# -*- coding: utf-8 -*-
"""Download series matrix files (metadata + processed expression tables) for control GSEs.
Skips CEL/raw image supplementary files to stay within the layered acquisition strategy."""
import ftplib, gzip, os, re, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geo_download as G

S1 = G.S1
CONTROLS = ["GSE278618", "GSE55434", "GSE70593", "GSE222576", "GSE29776",
            "GSE14520", "GSE130123", "GSE6998", "GSE20425", "GSE20426",
            "GSE76427", "GSE36376", "GSE350183"]

def matrix_urls(gse):
    pref = "GSE" + gse[3:-3] + "nnn"
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/" % (pref, gse)
    try:
        with ftplib.FTP("ftp.ncbi.nlm.nih.gov", timeout=20) as f:
            f.login()
            names = [os.path.basename(x) for x in f.nlst("/geo/series/%s/%s/matrix" % (pref, gse))
                     if x.endswith("_series_matrix.txt.gz")]
        return [base + n for n in names]
    except Exception:
        return [base + gse + "_series_matrix.txt.gz"]

def main(accs):
    rows = []
    for gse in accs:
        d = os.path.join(G.OUT, gse)
        os.makedirs(d, exist_ok=True)
        urls = matrix_urls(gse)
        ok_any = False
        for u in urls:
            fn = os.path.basename(u)
            p = os.path.join(d, fn)
            ok, msg = G.download_file(u, p, tries=30)
            has_table = False
            if ok:
                try:
                    t = gzip.open(p, "rt", encoding="utf8", errors="replace").read()
                    m = re.search(r"!series_matrix_table_begin\n(.*?)\n!series_matrix_table_end", t, re.S)
                    has_table = bool(m and len(m.group(1).splitlines()) > 3)
                    sm = G.parse_matrix(t)
                    with open(os.path.join(d, "sample_metadata.tsv"), "w", encoding="utf8") as f:
                        f.write("sample_index\ttitle\tcharacteristics\tsupplementary_urls\n")
                        for i, s in enumerate(sm):
                            f.write("%d\t%s\t%s\t%s\n" % (i, s["title"], s["chars"], " | ".join(s["urls"])))
                except Exception as e:
                    msg += ";read_err:" + repr(e)[:40]
                ok_any = True
            print("MATRIX", gse, fn, ok, msg, "expr_table", has_table, flush=True)
            rows.append({"GSE": gse, "file": fn, "url": u,
                         "status": "OK" if ok else msg,
                         "bytes": os.path.getsize(p) if os.path.exists(p) else 0,
                         "expr_table": has_table})
        time.sleep(2)
    # append to provenance
    import csv
    p = G.PROV
    old = list(csv.DictReader(open(p, encoding="utf-8-sig"))) if os.path.exists(p) else []
    keys = {(r["GSE"], r["file"]) for r in old}
    for r in rows:
        if (r["GSE"], r["file"]) not in keys:
            old.append(r)
    with open(p, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["GSE", "file", "url", "status", "bytes"])
        w.writeheader()
        for r in old:
            w.writerow({k: r.get(k, "") for k in ["GSE", "file", "url", "status", "bytes"]})

if __name__ == "__main__":
    main(sys.argv[1:] or CONTROLS)
