# -*- coding: utf-8 -*-
"""T0 verification: fetch fresh NCBI eutils / Europe PMC metadata, no fabrication."""
import csv, json, os, re, time, urllib.request, urllib.parse, urllib.error

BASE = os.environ.get("PNTD_BASE", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))
S1 = os.path.join(BASE, "stage1")
RAW = os.path.join(S1, "raw")
os.makedirs(RAW, exist_ok=True)

def get(url, timeout=40, retries=4):
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Stage0-Verify/1.0 (metadata only)"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504) and i < retries - 1:
                time.sleep(2.0 * (i + 1)); continue
            raise
        except Exception:
            if i < retries - 1:
                time.sleep(2.0 * (i + 1)); continue
            raise

def esummary(db, ids):
    out = {}
    for i in range(0, len(ids), 100):
        chunk = ids[i:i+100]
        u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode(
            {"db": db, "id": ",".join(chunk), "retmode": "json"})
        out.update(json.loads(get(u).decode("utf8"))["result"])
        time.sleep(0.4)
    return out

def esearch(db, term, retmax=100):
    u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(
        {"db": db, "term": term, "retmode": "json", "retmax": retmax})
    return json.loads(get(u).decode("utf8"))["esearchresult"]

def read_csv(name):
    with open(os.path.join(BASE, name), encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

inf = read_csv("datasets_infection.csv")
ctl = read_csv("datasets_controls.csv")
all_rows = [("infection", r) for r in inf] + [("control", r) for r in ctl]

gse_accs = sorted({r["登录号"] for _, r in all_rows if r["登录号"].startswith("GSE")})
uids = [str(200000000 + int(a[3:])) for a in gse_accs]
print("GSE accessions:", len(gse_accs))
gse_sum = esummary("gds", uids)
json.dump(gse_sum, open(os.path.join(RAW, "t0_gds_esummary.json"), "w", encoding="utf8"), ensure_ascii=False, indent=1)
by_acc = {v.get("accession"): v for k, v in gse_sum.items() if isinstance(v, dict) and v.get("accession")}

# SRA BioProject PRJNA789062
sra_ids = esearch("sra", "PRJNA789062")["idlist"]
sra_sum = esummary("sra", sra_ids)
json.dump(sra_sum, open(os.path.join(RAW, "t0_sra_esummary.json"), "w", encoding="utf8"), ensure_ascii=False, indent=1)
sra_exps = []
for k, v in sra_sum.items():
    if k == "uids": continue
    x = v.get("expxml", "")
    m = re.search(r'<Experiment acc="([^"]+)"', x)
    t = re.search(r'<Title>(.*?)</Title>', x)
    s = re.search(r'<Sample acc="([^"]+)"', x)
    sra_exps.append({"exp": m.group(1) if m else "", "title": t.group(1) if t else "", "sample": s.group(1) if s else ""})
json.dump(sra_exps, open(os.path.join(RAW, "t0_sra_experiments.json"), "w", encoding="utf8"), ensure_ascii=False, indent=1)

# GDC API for TCGA
gdc = {}
for proj in ["TCGA-LIHC", "TCGA-CHOL"]:
    try:
        f = json.dumps({"project.project_id": proj})
        u = "https://api.gdc.cancer.gov/cases?" + urllib.parse.urlencode({"filters": f, "size": 1, "fields": "sample_type"})
        d = json.loads(get(u, timeout=30).decode("utf8"))
        gdc[proj] = {"total_cases": d["pagination"]["total"]}
        f2 = json.dumps({"project.project_id": proj, "samples.sample_type": "Solid Tissue Normal"})
        u2 = "https://api.gdc.cancer.gov/cases?" + urllib.parse.urlencode({"filters": f2, "size": 1})
        gdc[proj]["solid_tissue_normal_cases"] = json.loads(get(u2, timeout=30).decode("utf8"))["pagination"]["total"]
    except Exception as e:
        gdc[proj] = {"error": repr(e)[:200]}
json.dump(gdc, open(os.path.join(RAW, "t0_gdc.json"), "w", encoding="utf8"), ensure_ascii=False, indent=1)

# PMIDs
pmids = ["39985260", "39590301", "35542180", "30679666", "41754379"]
pm = {}
for p in pmids:
    u = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
        {"query": "EXT_ID:" + p + " AND SRC:MED", "format": "json", "resultType": "core", "pageSize": 1})
    r = json.loads(get(u).decode("utf8"))["resultList"]["result"]
    pm[p] = r[0] if r else {}
json.dump(pm, open(os.path.join(RAW, "t0_pmid_verify.json"), "w", encoding="utf8"), ensure_ascii=False, indent=1)

print("GSE found:", len(by_acc), "/", len(gse_accs))
print("SRA experiments:", len(sra_exps))
print("GDC:", gdc)
print("PMIDs found:", sum(1 for v in pm.values() if v.get("title")), "/", len(pmids))
