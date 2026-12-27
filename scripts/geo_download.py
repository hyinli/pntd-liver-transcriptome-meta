# -*- coding: utf-8 -*-
"""Polite GEO supplementary downloader with Range resume and NCBI rate-limit backoff."""
import csv, ftplib, gzip, io, os, re, sys, time, urllib.request, urllib.error

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
OUT = os.path.join(S1, "geo_data")
os.makedirs(OUT, exist_ok=True)
UA = {"User-Agent": "Mozilla/5.0 (compatible; academic-metadata/1.0)"}
PROV = os.path.join(S1, "data_provenance.csv")

def https_url(u):
    u = u.strip().strip('"')
    if u.startswith("ftp://ftp.ncbi.nlm.nih.gov/"):
        return "https://ftp.ncbi.nlm.nih.gov/" + u[len("ftp://ftp.ncbi.nlm.nih.gov/"):]
    return u

def is_blocked(b):
    s = b[:400].decode("utf8", "replace")
    return ("Access Denied" in s) or ("reCAPTCHA" in s) or ("<!DOCTYPE html" in s and b[:2] != b"\x1f\x8b")

def fetch(url, timeout=40, tries=8):
    """GET full content with backoff on NCBI block."""
    for i in range(tries):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout)
            b = r.read()
            if is_blocked(b):
                wait = min(15 * (i + 1), 90)
                print("  BLOCKED, wait %ds (%s)" % (wait, url.split("/")[-1][:45]), flush=True)
                time.sleep(wait); continue
            return b
        except Exception as e:
            wait = min(10 * (i + 1), 60)
            print("  ERR %s, wait %ds" % (repr(e)[:80], wait), flush=True)
            time.sleep(wait)
    return None

def head_size(url, tries=10):
    for i in range(tries):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, headers=UA, method="HEAD"), timeout=30)
            n = int(r.headers.get("Content-Length", "0"))
            if n > 0:
                return n
            print("  HEAD blocked/no-length, wait 45s", flush=True)
            time.sleep(45)
        except Exception as e:
            time.sleep(min(20 * (i + 1), 60))
    return 0

def ftp_file_sizes(gse, subdir="suppl", tries=5):
    """One small FTP request to obtain exact file sizes from filelist.txt."""
    pref = "GSE" + gse[3:-3] + "nnn"
    for i in range(tries):
        try:
            with ftplib.FTP("ftp.ncbi.nlm.nih.gov", timeout=25) as f:
                f.login()
                f.cwd("/geo/series/%s/%s/%s" % (pref, gse, subdir))
                b = []
                f.retrbinary("RETR filelist.txt", lambda x: b.append(x))
                out = {}
                for l in b"".join(b).decode("utf8", "replace").splitlines()[1:]:
                    p = l.split("\t")
                    if len(p) > 3 and p[3].isdigit():
                        out[p[1]] = int(p[3])
                return out
        except Exception as e:
            print("  FTP filelist ERR %s, wait 20s" % repr(e)[:60], flush=True)
            time.sleep(20)
    return {}

def download_file(url, path, total_hint=0, tries=60):
    """Range-resume download until exact size reached; polite backoff on NCBI blocks."""
    total = total_hint or head_size(url, tries=3)
    if total <= 0:
        return False, "size unknown"
    if os.path.exists(path) and os.path.getsize(path) == total:
        return True, "cached"
    for i in range(tries):
        cur = os.path.getsize(path) if os.path.exists(path) else 0
        if cur >= total:
            break
        try:
            req = urllib.request.Request(url, headers={**UA, "Range": "bytes=%d-" % cur})
            r = urllib.request.urlopen(req, timeout=45)
            if r.status == 200 and cur > 0:  # range not honored, restart
                os.remove(path); cur = 0
                req = urllib.request.Request(url, headers=UA)
                r = urllib.request.urlopen(req, timeout=45)
            chunk = r.read(262144)
            if is_blocked(chunk):
                time.sleep(min(20 * (i + 1), 90)); continue
            with open(path, "ab") as f:
                f.write(chunk)
                while True:
                    try:
                        c = r.read(262144)
                        if not c: break
                        f.write(c)
                    except Exception:
                        break
        except urllib.error.HTTPError as e:
            if e.code == 416: break
            time.sleep(min(15 * (i + 1), 75)); continue
        except Exception:
            time.sleep(min(12 * (i + 1), 60)); continue
        cur2 = os.path.getsize(path)
        if cur2 == cur:
            time.sleep(min(25 * (i + 1), 90))
        time.sleep(2.0)
    final = os.path.getsize(path) if os.path.exists(path) else 0
    if final == total:
        if path.endswith(".gz"):
            try:
                with gzip.open(path, "rb") as f: f.read(1024)
            except Exception as e:
                return False, "gzip_integrity:" + repr(e)[:60]
        return True, "ok"
    return False, "incomplete %d/%d" % (final, total)

def get_matrix(gse):
    pref = "GSE" + gse[3:-3] + "nnn"
    u = "https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/%s_series_matrix.txt.gz" % (pref, gse, gse)
    b = fetch(u)
    if not b or not b.startswith(b"\x1f\x8b"):
        return None
    return gzip.decompress(b).decode("utf8", "replace")

def parse_matrix(t):
    """Return list of dicts with title, characteristics, supplementary URLs."""
    lines = t.splitlines()
    def field(prefix):
        for l in lines:
            if l.startswith(prefix + "\t"):
                return [x.strip().strip('"') for x in l.split("\t")[1:]]
        return []
    titles = field("!Sample_title")
    chars = [l.split("\t")[1:] for l in lines if l.startswith("!Sample_characteristics_ch1\t")]
    supp = []
    for l in lines:
        if l.startswith("!Sample_supplementary_file_") or l.startswith("!Sample_supplementary_file\t"):
            supp.append([https_url(x) for x in l.split("\t")[1:]])
    n = len(titles)
    out = []
    for i in range(n):
        out.append({
            "title": titles[i],
            "chars": "; ".join(c[i].strip().strip('"') for c in chars if i < len(c)),
            "urls": [s[i] for s in supp if i < len(s) and s[i] not in ("", "None", "ftp://ftp.ncbi.nlm.nih.gov/geo/samples/NONE")],
        })
    return out

def main(accs):
    prov_rows = []
    # rebuild provenance for already-downloaded files (resume-safe)
    for gse in accs:
        d = os.path.join(OUT, gse)
        if not os.path.isdir(d): continue
        meta = os.path.join(d, "sample_metadata.tsv")
        if not os.path.exists(meta): continue
        known = {}
        for line in open(meta, encoding="utf8").read().splitlines()[1:]:
            p = line.split("\t")
            if len(p) >= 4:
                for u in p[3].split(" | "):
                    if u.startswith("https://ftp.ncbi.nlm.nih.gov/"):
                        known[os.path.basename(u)] = u
        for fn, u in known.items():
            p = os.path.join(d, fn)
            if os.path.exists(p) and os.path.getsize(p) > 0:
                prov_rows.append({"GSE": gse, "file": fn, "url": u, "status": "OK", "bytes": os.path.getsize(p)})
    for gse in accs:
        d = os.path.join(OUT, gse)
        os.makedirs(d, exist_ok=True)
        mpath = os.path.join(d, gse + "_series_matrix.txt.gz")
        pref = "GSE" + gse[3:-3] + "nnn"
        mu = "https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/%s_series_matrix.txt.gz" % (pref, gse, gse)
        msizes = ftp_file_sizes(gse, "matrix")
        ok, msg = download_file(mu, mpath, total_hint=msizes.get(gse + "_series_matrix.txt.gz", 0))
        print("MATRIX", gse, ok, msg, flush=True)
        if not ok:
            continue
        time.sleep(3)
        try:
            t = gzip.open(mpath, "rt", encoding="utf8", errors="replace").read()
        except Exception as e:
            print("MATRIX READ ERR", gse, repr(e)[:80], flush=True); continue
        samples = parse_matrix(t)
        with open(os.path.join(d, "sample_metadata.tsv"), "w", encoding="utf8") as f:
            f.write("sample_index\ttitle\tcharacteristics\tsupplementary_urls\n")
            for i, s in enumerate(samples):
                f.write("%d\t%s\t%s\t%s\n" % (i, s["title"], s["chars"], " | ".join(s["urls"])))
        urls = sorted({u for s in samples for u in s["urls"] if u.startswith("https://ftp.ncbi.nlm.nih.gov/")})
        print("GSE", gse, "samples", len(samples), "supp files", len(urls), flush=True)
        ssizes = ftp_file_sizes(gse, "suppl")
        for u in urls:
            fn = os.path.basename(u)
            p = os.path.join(d, fn)
            ok, msg = download_file(u, p, total_hint=ssizes.get(fn, 0))
            print("  ", fn[:60], ok, msg, flush=True)
            if not any(r["GSE"] == gse and r["file"] == fn for r in prov_rows):
                prov_rows.append({"GSE": gse, "file": fn, "url": u, "status": "OK" if ok else msg,
                                  "bytes": os.path.getsize(p) if os.path.exists(p) else 0})
        # write provenance incrementally
        with open(PROV, "w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["GSE", "file", "url", "status", "bytes"])
            w.writeheader(); w.writerows(prov_rows)
        time.sleep(3)

if __name__ == "__main__":
    main(sys.argv[1:])
