## 61a_geo_search_ln_kidney_sc.py
## 检索：带对照的 LN 肾脏单细胞/单核数据（unsorted 或 CD45- 组分，含小管）
import urllib.request, urllib.parse, json, time, os, re, sys

UA = {"User-Agent": "Mozilla/5.0 (academic research)"}
CACHE = "geo_soft_cache"
os.makedirs(CACHE, exist_ok=True)

def get(u, timeout=90):
    return urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=timeout).read().decode("utf-8", "replace")

def esearch(term, retmax=60):
    u = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&retmode=json"
         f"&retmax={retmax}&term=" + urllib.parse.quote(term))
    d = json.loads(get(u))
    return d["esearchresult"].get("idlist", [])

def esummary(ids):
    if not ids: return []
    u = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&retmode=json&id="
         + ",".join(ids))
    d = json.loads(get(u))
    out = []
    for k, v in d.get("result", {}).items():
        if k == "uids": continue
        out.append(v)
    return out

QUERIES = {
 "Q1_LN_singlecell_kidney": '("lupus nephritis"[All Fields]) AND (("single cell"[All Fields]) OR ("single-cell"[All Fields]) OR ("single nucleus"[All Fields]) OR ("snRNA"[All Fields]) OR ("scRNA"[All Fields])) AND (kidney[All Fields] OR renal[All Fields])',
 "Q2_LN_biopsy_RNAseq": '("lupus nephritis"[All Fields]) AND (biopsy[All Fields]) AND (("RNA-seq"[All Fields]) OR ("transcriptom"[All Fields]))',
 "Q3_LN_tubular_cells": '("lupus nephritis"[All Fields]) AND (tubular[All Fields] OR tubulointerstitial[All Fields]) AND (("single cell"[All Fields]) OR ("single-cell"[All Fields]) OR ("single nucleus"[All Fields]))',
 "Q4_kidney_healthy_singlecell_ref": '("healthy"[All Fields]) AND (("human kidney"[All Fields]) OR ("kidney biopsy"[All Fields])) AND (("single cell"[All Fields]) OR ("single nucleus"[All Fields])) AND ("GSE"[All Fields])',
}

report = {}
for tag, term in QUERIES.items():
    try:
        ids = esearch(term)
        sums = esummary(ids)
        items = []
        for s in sums:
            st = (s.get("studytype") or "")
            if "Expression" not in st and "high throughput" not in st:
                continue
            items.append({
                "gse": s.get("accession", ""),
                "n_samples": s.get("n_samples"),
                "pdat": s.get("pdat", ""),
                "title": (s.get("title") or "").replace("\n", " ")[:130],
                "taxon": s.get("taxon", ""),
                "gdsType": (s.get("gdsType") or "")[:40],
            })
        items = [i for i in items if i["gse"].startswith("GSE")]
        items.sort(key=lambda x: str(x["pdat"]), reverse=True)
        report[tag] = {"term": term, "total": len(items), "items": items[:40]}
        print("=" * 100)
        print(tag, "| retained =", len(items))
        for it in items[:40]:
            print(f'  {it["gse"]:11s} n={str(it["n_samples"]):5s} {it["pdat"]:11s} {it["title"][:96]}')
        time.sleep(0.6)
    except Exception as e:
        print("ERR", tag, e)

json.dump(report, open("61a_ln_kidney_sc_hits.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("\nsaved 61a_ln_kidney_sc_hits.json")
