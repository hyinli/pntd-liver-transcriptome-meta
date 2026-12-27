# -*- coding: utf-8 -*-
"""T6 prep: map 484 consistent genes to human 1:1 orthologs and harmonize clinical tables."""
import os, json, re
import pandas as pd
import numpy as np

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
GD = os.path.join(S1, "geo_data")
PL = os.path.join(GD, "_platforms")
CL = os.path.join(S1, "t6_clinical")
os.makedirs(CL, exist_ok=True)

def map_mouse_to_human(genes):
    m2e = pd.read_csv(os.path.join(PL, "entrez2symbol_mouse.tsv"), sep="\t")
    m2e.columns = ["entrez", "symbol"]
    sym2me = dict(zip(m2e.symbol.astype(str), m2e.entrez.astype(str)))
    h2e = pd.read_csv(os.path.join(PL, "symbol2entrez_human.tsv"), sep="\t")
    h2e.columns = ["symbol", "entrez"]
    he2s = dict(zip(h2e.entrez.astype(str), h2e.symbol.astype(str)))
    ortho = pd.read_csv(os.path.join(PL, "ortholog_1to1_mouse_human.tsv"), sep="\t")
    me2he = dict(zip(ortho.mouse_entrez.astype(str), ortho.other_entrez.astype(str)))
    out = {}
    for g in genes:
        me = sym2me.get(g)
        if me and me in me2he:
            hs = he2s.get(me2he[me])
            if hs: out[g] = hs
    return out

def parse_kv(s):
    return dict((k.strip().lower(), v.strip()) for k, v in
                (p.split(":", 1) for p in str(s).split(";") if ":" in p))

def tcga_clinical(study):
    p = os.path.join(GD, study, "%s_clinicalMatrix.tsv" % study.split("_")[1])
    c = pd.read_csv(p, sep="\t").set_index("sampleID")
    def os_time(r):
        if str(r.get("vital_status", "")).upper() == "DECEASED":
            return pd.to_numeric(r.get("days_to_death"), errors="coerce"), 1
        return pd.to_numeric(r.get("days_to_last_followup"), errors="coerce"), 0
    rows = []
    for sid, r in c.iterrows():
        t, ev = os_time(r)
        st = str(r.get("pathologic_stage", ""))
        early = 1 if st in ("Stage I", "Stage II") else (0 if st.startswith("Stage III") or st.startswith("Stage IV") else np.nan)
        gr = str(r.get("neoplasm_histologic_grade", ""))
        gnum = pd.to_numeric(gr.replace("G", ""), errors="coerce")
        rows.append({"sample": sid, "os_days": t, "os_event": ev,
                     "stage": st, "stage_early": early, "grade": gr,
                     "grade_num": gnum, "age": pd.to_numeric(r.get("age_at_initial_pathologic_diagnosis"), errors="coerce"),
                     "gender": str(r.get("gender", "")), "stage_src": "pathologic_stage"})
    return pd.DataFrame(rows)

def gse76427_clinical():
    m = pd.read_csv(os.path.join(GD, "GSE76427", "sample_metadata.tsv"), sep="\t")
    rows = []
    for _, r in m.iterrows():
        kv = parse_kv(r.characteristics)
        tnm = kv.get("tnm_staging_clinical", "")
        bclc = kv.get("bclc_staging", "")
        early = 1 if tnm in ("I", "II") else (0 if tnm in ("III", "IV", "IIIA", "IIIB", "IIIC", "IVA", "IVB") else np.nan)
        rows.append({"sample": r.title, "os_days": pd.to_numeric(kv.get("duryears_os"), errors="coerce") * 365.25,
                     "os_event": pd.to_numeric(kv.get("event_os"), errors="coerce"),
                     "stage": tnm, "stage_early": early, "grade": bclc, "grade_num": np.nan,
                     "age": pd.to_numeric(kv.get("age (years)"), errors="coerce"),
                     "gender": kv.get("gender (1=m, 2=f)", ""), "bclc": bclc})
    return pd.DataFrame(rows)

def gse36376_clinical():
    m = pd.read_csv(os.path.join(GD, "GSE36376", "sample_metadata.tsv"), sep="\t")
    rows = []
    for _, r in m.iterrows():
        kv = parse_kv(r.characteristics)
        st = kv.get("ajcc stage", "")
        early = 1 if st in ("1", "2") else (0 if st.startswith("3") or st.startswith("4") else np.nan)
        rows.append({"sample": r.title, "stage": st, "stage_early": early,
                     "tissue": kv.get("tissue", "")})
    return pd.DataFrame(rows)

def main():
    gm = pd.read_csv(os.path.join(S1, "gene_meta.tsv"), sep="\t")
    sel = gm[(gm.q_BH < 0.05) & (gm.n_consistent == 5)].copy()
    hmap = map_mouse_to_human(sel.gene)
    sel["human_symbol"] = sel.gene.map(hmap)
    sel.to_csv(os.path.join(S1, "t6_484_orthologs.tsv"), sep="\t", index=False)
    up = sorted(set(sel[sel.logFC > 0].human_symbol.dropna()))
    dn = sorted(set(sel[sel.logFC < 0].human_symbol.dropna()))
    print("484 mouse -> human 1:1", len(hmap), "up", len(up), "down", len(dn), flush=True)
    with open(os.path.join(S1, "t6_human_sig.json"), "w", encoding="utf8") as f:
        json.dump({"up": up, "down": dn, "all": up + dn}, f, indent=1)
    tcga_clinical("TCGA_LIHC").to_csv(os.path.join(CL, "TCGA_LIHC.tsv"), sep="\t", index=False)
    tcga_clinical("TCGA_CHOL").to_csv(os.path.join(CL, "TCGA_CHOL.tsv"), sep="\t", index=False)
    gse76427_clinical().to_csv(os.path.join(CL, "GSE76427.tsv"), sep="\t", index=False)
    gse36376_clinical().to_csv(os.path.join(CL, "GSE36376.tsv"), sep="\t", index=False)
    print("clinical written", flush=True)

if __name__ == "__main__":
    main()
