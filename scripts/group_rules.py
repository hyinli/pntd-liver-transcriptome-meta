# -*- coding: utf-8 -*-
"""Per-sample group annotation rules, derived from GEO sample titles/characteristics.
Used for the T3-before sample-level verification (hard gate)."""
import re

# rules: gse -> (expected_n, function(title, chars) -> (group, timepoint, batch))
def _gse101656(t, c):
    m = re.search(r"_(\d+)d$", t)
    day = int(m.group(1)) if m else None
    batch = re.search(r"BM(\d)", t).group(1) if re.search(r"BM(\d)", t) else ""
    return ("control" if day == 0 else "infected", str(day) + "d", batch)

def _gse25713(t, c):
    m = re.search(r"(uninfected_control|infected_(\d+)weeks)", t)
    if not m: return ("UNKNOWN", "", "")
    return ("control" if m.group(1) == "uninfected_control" else "infected",
            "0w" if m.group(1) == "uninfected_control" else m.group(2) + "w", "")

def _gse59276(t, c):
    m = re.match(r"(Infected|Uninfected)_(?:Non PZQ|PZQ)?_?(\d+)weeks", t)
    m0 = re.match(r"Uninfected_0week", t)
    if m0: return ("control", "0w", "")
    if not m: return ("UNKNOWN", "", "")
    grp = "control" if m.group(1) == "Uninfected" else "infected"
    return (grp, m.group(2) + "w", "")

def _gse94132(t, c):
    m = re.match(r"(Sm_Vh|Sm_PZQ|ui_Vh)_(\d+)_(\d)$", t)
    if not m: return ("UNKNOWN", "", "")
    grp = "control" if m.group(1) == "ui_Vh" else "infected"
    return (grp, m.group(2) + "w", m.group(3))

def _gse24376(t, c):
    m = re.search(r"(Alveolar echinococcosis|Control) mice at (\d+) month time point replicate (\d) (\d+K array)", t)
    if not m: return ("UNKNOWN", "", "")
    grp = "infected" if m.group(1) == "Alveolar echinococcosis" else "control"
    plat = "GPL10984" if "32K" in m.group(4) else "GPL10985"
    return (grp, m.group(2) + "m", plat)

def _gse184297(t, c):
    m = re.match(r"mouseliver_(\d+)dpi_(CA|Con)_rep(\d)", t)
    if not m: return ("UNKNOWN", "", "")
    return ("infected" if m.group(2) == "CA" else "control", m.group(1) + "dpi", m.group(3))

def _gse278225(t, c):
    grp = "control" if t.startswith("Not infected") else ("infected" if "Echinococcus" in t else "UNKNOWN")
    m = re.search(r"rep(\d)", t)
    return (grp, "", m.group(1) if m else "")

def _gse278618(t, c):
    # PHx time series, verify from actual titles later
    return ("UNKNOWN", "", "")

RULES = {
    "GSE101656": (18, _gse101656),
    "GSE25713": (24, _gse25713),
    "GSE59276": (32, _gse59276),
    "GSE94132": (36, _gse94132),
    "GSE24376": (24, _gse24376),
    "GSE184297": (64, _gse184297),
    "GSE278225": (6, _gse278225),
}

# Expected counts from datasets_infection.csv / T0 verification
EXPECTED = {
    "GSE101656": {"control": 3, "infected": 15},
    "GSE25713": {"control": 6, "infected": 18},
    "GSE59276": {"control": 11, "infected": 21},  # 逐样本核实：Uninfected_PZQ 10/13/14w 各3 + Uninfected_0week 2
    "GSE94132": {"control": 12, "infected": 24},
    "GSE24376": {"control": 12, "infected": 12},
    "GSE184297": {"control": 32, "infected": 32},
    "GSE278225": {"control": 3, "infected": 3},
}
