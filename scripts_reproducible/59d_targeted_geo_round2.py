# -*- coding: utf-8 -*-
"""
59d_targeted_geo_round2.py
第二轮定向检索：
 (1) 追查 Xenium/GeoMx 各 LN 空间数据集的归属与可得性
 (2) 追查「带纤维化/慢性化注释」的人肾活检转录组队列（含 NEPTUNE、C-PROBE、ERCB）
 (3) 追查 GEO 上是否另有「人 LN 治疗前后配对活检 mRNA」队列
输出：59d_*.json + 控制台
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ACC = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
UA = {"User-Agent": "Mozilla/5.0 (research; geo-round2)"}
SCRIPTDIR = os.path.dirname(os.path.abspath(__file__))


def get(url, retries=3):
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(2 + 2 * i)
    raise RuntimeError(str(last))


def esearch(term, retmax=40, db="gds"):
    p = {"db": db, "term": term, "retmax": str(retmax), "retmode": "json", "sort": "relevance"}
    return json.loads(get(EUTILS + "/esearch.fcgi?" + urllib.parse.urlencode(p))).get("esearchresult", {})


def esummary(ids, db="gds"):
    if not ids:
        return {}
    p = {"db": db, "id": ",".join(ids), "retmode": "json"}
    return json.loads(get(EUTILS + "/esummary.fcgi?" + urllib.parse.urlencode(p))).get("result", {})


def q(tag, term, retmax=30):
    print("\n" + "=" * 96)
    print(f"[{tag}] {term}")
    print("=" * 96)
    r = esearch(term, retmax)
    ids = r.get("idlist", [])
    print(f"  count={r.get('count')} returned={len(ids)}")
    s = esummary(ids)
    out = []
    for i in ids:
        d = s.get(i, {})
        if not d:
            continue
        rec = {
            "gse": d.get("accession", ""),
            "title": d.get("title", ""),
            "n": d.get("n_samples", ""),
            "type": d.get("gdsType", ""),
            "pdat": d.get("PDAT", ""),
        }
        if rec["gse"].startswith("GSE"):
            out.append(rec)
            print(f"  {rec['gse']:<11} n={str(rec['n']):<5} {rec['pdat']:<11} {rec['title'][:92]}")
    return {"tag": tag, "term": term, "count": int(r.get("count", 0)), "items": out}


def gsm_series(gsm):
    t = get(f"{ACC}?acc={gsm}&targ=self&form=text&view=brief")
    sid = re.search(r"^!Sample_series_id = (GSE\d+)", t, re.M)
    ttl = re.search(r"^!Sample_title = (.*)$", t, re.M)
    chars = re.findall(r"^!Sample_characteristics_ch1 = (.*)$", t, re.M)
    return {
        "gsm": gsm,
        "series": sid.group(1) if sid else "",
        "title": ttl.group(1) if ttl else "",
        "chars": chars,
    }


QUERIES = [
    ("R2_LN_visium_xenium_human",
     '(("lupus nephritis"[All Fields]) AND ("Visium"[All Fields] OR "Xenium"[All Fields] OR "CosMx"[All Fields] OR "spatial transcriptomics"[All Fields])) AND "Homo sapiens"[Organism]',
     30),
    ("R2_LN_tubulointerstitial_fibrosis",
     '("lupus nephritis"[All Fields]) AND ("tubulointerstitial fibrosis"[All Fields] OR "interstitial fibrosis"[All Fields] OR "chronicity"[All Fields] OR "chronicity index"[All Fields]) AND (biopsy[All Fields])',
     30),
    ("R2_NEPTUNE_cohort",
     'NEPTUNE[All Fields] AND (kidney[All Fields] OR nephrotic[All Fields])',
     30),
    ("R2_kidney_fibrosis_scored_expr",
     '(kidney[All Fields] OR renal[All Fields]) AND ("interstitial fibrosis"[All Fields] OR "fibrosis score"[All Fields] OR "chronicity index"[All Fields]) AND (microarray[All Fields] OR RNA-seq[All Fields] OR transcriptome[All Fields]) AND "Homo sapiens"[Organism]',
     30),
    ("R2_LN_serial_biopsy_mrna",
     '"lupus nephritis"[All Fields] AND ("repeat biopsy"[All Fields] OR "serial biopsy"[All Fields] OR "paired biopsy"[All Fields] OR "follow-up biopsy"[All Fields] OR "sequential biopsy"[All Fields])',
     30),
    ("R2_human_kidney_visium",
     '"Homo sapiens"[Organism] AND (kidney[All Fields] OR renal[All Fields]) AND ("Visium Spatial Gene Expression"[All Fields] OR "10x Visium"[All Fields] OR "Visium spatial transcriptomics"[All Fields])',
     30),
]

if __name__ == "__main__":
    out = {"queries": [], "gsm_lookup": []}
    for tag, term, rm in QUERIES:
        try:
            out["queries"].append(q(tag, term, rm))
        except Exception as e:  # noqa: BLE001
            print("  !!", tag, e)
        time.sleep(0.4)

    print("\n" + "#" * 96)
    print("GSM → 所属 Series 反查")
    print("#" * 96)
    for g in ["GSM8207410", "GSM8207409"]:
        try:
            d = gsm_series(g)
            out["gsm_lookup"].append(d)
            print(f"  {d['gsm']}: series={d['series']}  title={d['title'][:90]}")
            for c in d["chars"][:12]:
                print("      ", c[:140])
        except Exception as e:  # noqa: BLE001
            print("  !!", g, e)
        time.sleep(0.4)

    fp = os.path.join(SCRIPTDIR, "59d_geo_round2.json")
    with open(fp, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("\nSaved:", fp)
