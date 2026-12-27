# -*- coding: utf-8 -*-
"""Download GEO platform annotation tables (annot.gz preferred; miniml xml.tgz fallback)."""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geo_download as G

OUT = os.path.join(G.OUT, "_platforms")
os.makedirs(OUT, exist_ok=True)

# gpl -> (subdir, filename, size_bytes)
TARGETS = [
    ("GPL1261", "annot", "GPL1261.annot.gz", 8389179),
    ("GPL6887", "annot", "GPL6887.annot.gz", 6880000),
    ("GPL6885", "annot", "GPL6885.annot.gz", 4940000),
    ("GPL1355", "annot", "GPL1355.annot.gz", 5710000),
    ("GPL3921", "annot", "GPL3921.annot.gz", 4550000),
    ("GPL10558", "annot", "GPL10558.annot.gz", 7290000),
    ("GPL21273", "miniml", "GPL21273_family.xml.tgz", 5680000),
    ("GPL10984", "miniml", "GPL10984_family.xml.tgz", 2820000),
    ("GPL10985", "miniml", "GPL10985_family.xml.tgz", 2000000),
    ("GPL20668", "miniml", "GPL20668_family.xml.tgz", 8390000),
    ("GPL22598", "miniml", "GPL22598_family.xml.tgz", 19290000),
    ("GPL25663", "miniml", "GPL25663_family.xml.tgz", 190820000),
    ("GPL13912", "miniml", "GPL13912_family.xml.tgz", 652980000),
]

def main():
    for gpl, sub, fn, sz in TARGETS:
        p = os.path.join(OUT, fn)
        if os.path.exists(p) and os.path.getsize(p) == sz:
            print("CACHED", gpl, fn, flush=True)
            continue
        n = int(gpl[3:]); pref = "GPL" + str(n // 1000) + "nnn"
        u = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/%s/%s/%s/%s" % (pref, gpl, sub, fn)
        t0 = time.time()
        exact = G.head_size(u, tries=3) or sz
        ok, msg = G.download_file(u, p, total_hint=exact)
        print("DL", gpl, ok, msg, os.path.getsize(p) if os.path.exists(p) else 0,
              "sec", round(time.time() - t0, 1), flush=True)

if __name__ == "__main__":
    main()
