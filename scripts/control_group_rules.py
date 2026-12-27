# -*- coding: utf-8 -*-
"""Per-sample annotation rules for control datasets (PHx, fibrosis, HCC)."""
import re

def _gse278618(t, c):
    m = re.match(r"(\d+(?:\.\d+)?)d", t)
    if not m: return ("UNKNOWN", "", "")
    h = float(m.group(1)) * 24
    return ("control", "0h", "") if h == 0 else ("phx", ("%g" % h) + "h", "")

def _gse55434(t, c):
    m = re.search(r"at\s+(\d+)h after (sham operation|PH)", t)
    if not m: return ("UNKNOWN", "", "")
    return ("control" if m.group(2) == "sham operation" else "phx", m.group(1) + "h", "")

def _gse6998(t, c):
    if "baseline sample at T0" in t: return ("control", "0h", "")
    m = re.search(r"regeneration sample at T(\d+)", t)
    if m: return ("phx", m.group(1) + "h", "")
    return ("EXCLUDE", "", "")

def _gse20425(t, c):
    m = re.match(r"(\d+(?:\.\d+)?)hr (control|partial hepatectomy|sham partial hepatectomy)", t)
    if not m: return ("UNKNOWN", "", "")
    grp = {"control": "control", "partial hepatectomy": "phx", "sham partial hepatectomy": "sham"}[m.group(2)]
    return (grp, m.group(1) + "h", "")

def _gse20426(t, c):
    m = re.match(r"(\d+(?:\.\d+)?)h(?:r)? (control|partial hepatectomy|sham partial hepatectomy)", t)
    if not m: return ("UNKNOWN", "", "")
    grp = {"control": "control", "partial hepatectomy": "phx", "sham partial hepatectomy": "sham"}[m.group(2)]
    return (grp, m.group(1) + "h", "")

def _gse70593(t, c):
    if t.startswith("Sham_"): return ("control", "0h", "")
    m = re.match(r"PHx (\d+) Hrs", t)
    if m: return ("phx", m.group(1) + "h", "")
    return ("UNKNOWN", "", "")

def _gse222576(t, c):
    if t.startswith("Control"): return ("control", "0w", "")
    m = re.search(r"fibrosis for (\d+) weeks", t)
    if m: return ("ccl4", m.group(1) + "w", "")
    return ("UNKNOWN", "", "")

def _gse29776(t, c):
    if "sham" in t.lower(): return ("control", "1d", "")
    if "bdl" in t.lower(): return ("bdl", "1d", "")
    return ("UNKNOWN", "", "")

def _gse130123(t, c):
    if t.startswith("Lcn2"): return ("EXCLUDE", "", "")
    if "control" in t.lower(): return ("control", "0", "")
    if "CCl4" in t: return ("ccl4", "ccl4", "")
    return ("UNKNOWN", "", "")

def _gse14520(t, c):
    s = (c + " " + t).lower()
    if "non-tumor" in s or "healthy donor" in s: return ("normal", "", "")
    if "tumor tissue" in s: return ("tumor", "", "")
    return ("UNKNOWN", "", "")

def _gse36376(t, c):
    if "liver tumor" in c.lower() and "non-tumor" not in c.lower(): return ("tumor", "", "")
    if "adjacent non-tumor" in c.lower(): return ("normal", "", "")
    return ("UNKNOWN", "", "")

def _gse76427(t, c):
    if "tumor tissue" in t.lower() and "non-tumor" not in t.lower(): return ("tumor", "", "")
    if "non-tumor tissue" in t.lower(): return ("normal", "", "")
    return ("UNKNOWN", "", "")

RULES = {
    "GSE278618": _gse278618, "GSE55434": _gse55434, "GSE6998": _gse6998,
    "GSE20425": _gse20425, "GSE20426": _gse20426, "GSE70593": _gse70593,
    "GSE222576": _gse222576, "GSE29776": _gse29776, "GSE130123": _gse130123,
    "GSE14520": _gse14520, "GSE36376": _gse36376, "GSE76427": _gse76427,
}
