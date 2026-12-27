# -*- coding: utf-8 -*-
"""Build 1:1 ortholog maps (mouse<->rat, mouse<->human) from NCBI gene_orthologs.gz
and project rat/human expression matrices into mouse symbol space."""
import gzip, os, shutil
import numpy as np
import pandas as pd

S1 = os.environ.get("PNTD_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
GD = os.path.join(S1, "geo_data")
PD = os.path.join(GD, "_platforms")
MOUSE = "10090"; RAT = "10116"; HUMAN = "9606"

def build_1to1():
    p = os.path.join(PD, "gene_orthologs.gz")
    mr = {MOUSE: {}, RAT: {}}
    mh = {MOUSE: {}, HUMAN: {}}
    with gzip.open(p, "rt", encoding="utf8", errors="replace") as f:
        next(f)
        for l in f:
            a = l.rstrip("\n").split("\t")
            if len(a) < 5 or a[2] != "Ortholog": continue
            t1, g1, t2, g2 = a[0], a[1], a[3], a[4]
            if t1 == MOUSE and t2 == RAT:
                mr[MOUSE].setdefault(g1, set()).add(g2)
                mr[RAT].setdefault(g2, set()).add(g1)
            elif t1 == RAT and t2 == MOUSE:
                mr[MOUSE].setdefault(g2, set()).add(g1)
                mr[RAT].setdefault(g1, set()).add(g2)
            elif t1 == MOUSE and t2 == HUMAN:
                mh[MOUSE].setdefault(g1, set()).add(g2)
                mh[HUMAN].setdefault(g2, set()).add(g1)
            elif t1 == HUMAN and t2 == MOUSE:
                mh[MOUSE].setdefault(g2, set()).add(g1)
                mh[HUMAN].setdefault(g1, set()).add(g2)
    out = {}
    for name, d, other in (("mouse_rat", mr, RAT), ("mouse_human", mh, HUMAN)):
        pairs = [(m, list(v)[0]) for m, v in d[MOUSE].items()
                 if len(v) == 1 and len(d[other].get(list(v)[0], ())) == 1]
        m2o = dict(pairs); o2m = {o: m for m, o in pairs}
        pd.DataFrame({"mouse_entrez": list(m2o.keys()), "other_entrez": list(m2o.values())}) \
          .to_csv(os.path.join(PD, "ortholog_1to1_%s.tsv" % name), sep="\t", index=False, encoding="utf8")
        print("ortholog", name, "1:1 pairs", len(pairs), flush=True)
        out[name] = (m2o, o2m)
    return out

def ann_entrez(gpl):
    p = os.path.join(PD, "%s.annot.gz" % gpl)
    d = {}
    with gzip.open(p, "rt", encoding="utf8", errors="replace") as f:
        hdr = None
        for l in f:
            s = l.rstrip("\n").rstrip("\r")
            if hdr is None:
                if "!platform_table_begin" in s: continue
                if s.startswith("ID\t"):
                    hdr = s.split("\t"); break
                continue
        ci = hdr.index("Gene ID") if "Gene ID" in hdr else None
        if ci is None: return d
        for l in f:
            s = l.rstrip("\n").rstrip("\r")
            if s.startswith("!platform_table_end") or not s: break
            a = s.split("\t")
            if len(a) > ci:
                e = a[ci].split("///")[0].strip()
                if e.isdigit(): d[a[0]] = e
    return d

def main():
    ortho = build_1to1()
    e2s = pd.read_csv(os.path.join(PD, "entrez2symbol_mouse.tsv"), sep="\t", dtype=str).fillna("")
    e2s = dict(zip(e2s["ENTREZID"], e2s["SYMBOL"]))
    s2e = pd.read_csv(os.path.join(PD, "symbol2entrez_human.tsv"), sep="\t", dtype=str).fillna("")
    s2e = dict(zip(s2e["SYMBOL"], s2e["ENTREZID"]))
    stats = []
    # cross-species GSEs: gse -> (target_ortholog, platform_map_fn)
    cross = {
        "GSE55434": ("mouse_rat", {"GPL1355": "GPL1355"}),
        "GSE14520": ("mouse_human", {"GPL3921": "GPL3921", "GPL571": "GPL571"}),
        "GSE36376": ("mouse_human", {"GPL10558": "GPL10558"}),
        "GSE76427": ("mouse_human", {"GPL10558": "GPL10558"}),
    }
    mouse_syms = set(v for v in e2s.values() if v)
    for gse, (oname, plats) in cross.items():
        if gse == "GSE55434":
            # NCBI gene_orthologs has only 60 mouse<->rat 1:1 pairs; use conserved-symbol projection (deviation logged)
            p = os.path.join(PD, "GPL1355.annot.gz")
            d = {}
            with gzip.open(p, "rt", encoding="utf8", errors="replace") as f:
                hdr = None
                for l in f:
                    s0 = l.rstrip("\n").rstrip("\r")
                    if hdr is None:
                        if "!platform_table_begin" in s0: continue
                        if s0.startswith("ID\t"):
                            hdr = s0.split("\t")
                            si = hdr.index("Gene symbol")
                        continue
                    if s0.startswith("!platform_table_end") or not s0: break
                    a = s0.split("\t")
                    if len(a) > si:
                        sym = a[si].split("///")[0].strip()
                        if sym: d[a[0]] = sym[0].upper() + sym[1:].lower()
            raw = pd.read_csv(os.path.join(GD, gse, "matrix_raw.tsv"), sep="\t", index_col=0, dtype=str)
            raw.index = raw.index.astype(str)
            log = raw.apply(pd.to_numeric, errors="coerce")
            s = pd.Series({k: (v if v in mouse_syms else "") for k, v in d.items()})
            s = pd.Series(np.asarray(s.reindex(log.index).fillna(""), dtype=str), index=log.index)
            sub = log.loc[(s != "").values].copy()
            sub["__sym"] = s.values[(s != "").values]
            out = sub.groupby("__sym", sort=True).mean()
            out.to_csv(os.path.join(GD, gse, "matrix_mouse.tsv"), sep="\t", encoding="utf8", float_format="%.5f")
            stats.append({"GSE": gse, "species": "rat", "raw_features": log.shape[0],
                          "ortholog_mapped": int((s != "").sum()), "mouse_genes": out.shape[0]})
            print("OK", gse, "-> mouse (symbol conservation)", out.shape, "mapped", int((s != "").sum()), flush=True)
            continue
        _, o2m = ortho[oname]
        raw = pd.read_csv(os.path.join(GD, gse, "matrix_raw.tsv"), sep="\t", index_col=0, dtype=str)
        raw.index = raw.index.astype(str)
        log = raw.apply(pd.to_numeric, errors="coerce")
        if gse in ("GSE14520", "GSE36376", "GSE76427"):
            med = np.nanmedian(log.values)
            if med > 50 and np.nanmax(log.values) > 200:
                log = np.log2(np.maximum(log, 1))
        # platform per column
        if gse == "GSE14520":
            pmap = {}
            for gpl in ("GPL3921", "GPL571"):
                with gzip.open(os.path.join(GD, gse, "GSE14520-%s_series_matrix.txt.gz" % gpl), "rt",
                               encoding="utf8", errors="replace") as f:
                    for l in f:
                        if l.startswith("!Sample_geo_accession"):
                            for g in l.rstrip("\n").split("\t")[1:]: pmap[g.strip('"')] = gpl
                            break
        else:
            pmap = {c: list(plats.values())[0] for c in log.columns}
        parts = []
        mapped = 0
        for gpl in sorted(set(pmap.values())):
            cs = [c for c, v in pmap.items() if v == gpl]
            ae = ann_entrez(gpl)
            sym = pd.Series({k: e2s.get(o2m.get(v, ""), "") for k, v in ae.items()})
            s = pd.Series(np.asarray(sym.reindex(log.index).fillna(""), dtype=str), index=log.index)
            mapped += int((s != "").sum())
            sub = log[cs].loc[(s != "").values].copy()
            sub["__sym"] = s.values[(s != "").values]
            parts.append(sub.groupby("__sym", sort=True).mean())
        out = pd.concat(parts, axis=1).groupby(level=0).mean()
        out.to_csv(os.path.join(GD, gse, "matrix_mouse.tsv"), sep="\t", encoding="utf8", float_format="%.5f")
        stats.append({"GSE": gse, "species": "rat" if oname == "mouse_rat" else "human",
                      "raw_features": log.shape[0], "ortholog_mapped": mapped, "mouse_genes": out.shape[0]})
        print("OK", gse, "-> mouse", out.shape, "mapped", mapped, flush=True)
    # TCGA-LIHC (human symbol -> Entrez -> mouse)
    m2h, h2m = ortho["mouse_human"]
    d = os.path.join(GD, "TCGA_LIHC")
    df = pd.read_csv(os.path.join(d, "matrix_gene.tsv"), sep="\t", index_col=0)
    s = pd.Series({g: e2s.get(h2m.get(s2e.get(g, ""), ""), "") for g in df.index})
    keep = (s != "").values
    out = df.loc[keep].copy(); out.index = s.values[keep]
    out = out.groupby(level=0).mean()
    out.to_csv(os.path.join(d, "matrix_mouse.tsv"), sep="\t", encoding="utf8", float_format="%.5f")
    stats.append({"GSE": "TCGA_LIHC", "species": "human", "raw_features": df.shape[0],
                  "ortholog_mapped": int(keep.sum()), "mouse_genes": out.shape[0]})
    print("OK TCGA_LIHC -> mouse", out.shape, flush=True)
    # mouse datasets: copy matrix_gene.tsv
    others = ["GSE101656", "GSE25713", "GSE59276", "GSE24376", "GSE184297", "GSE278618",
              "GSE222576", "GSE29776", "GSE6998", "GSE20425", "GSE20426", "GSE70593", "GSE130123"]
    for g in others:
        shutil.copyfile(os.path.join(GD, g, "matrix_gene.tsv"), os.path.join(GD, g, "matrix_mouse.tsv"))
    pd.DataFrame(stats).to_csv(os.path.join(S1, "ortholog_mapping_stats.csv"), index=False, encoding="utf-8-sig")

if __name__ == "__main__":
    main()
