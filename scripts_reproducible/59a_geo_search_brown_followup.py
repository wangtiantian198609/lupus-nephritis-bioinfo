# -*- coding: utf-8 -*-
"""
59a_geo_search_brown_followup.py
目的：为 brown 模块后续三条路线做 GEO 可得性检索
  C-1  带代谢 panel / bulk RNA-seq 的「治疗前后配对」LN 活检队列
  C-3  带纤维化 / 慢性化指数(CI)注释的公共转录组队列
  B-14 公共 LN / CKD 空间转录组数据
方式：NCBI E-utilities (db=gds)，纯 urllib，无第三方依赖
输出：59a_geo_hits_*.json + 控制台摘要
"""
import json
import time
import urllib.parse
import urllib.request
import os

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
OUTDIR = os.path.dirname(os.path.abspath(__file__))
UA = {"User-Agent": "Mozilla/5.0 (research; geo-search)"}


def eutil(endpoint, params, retries=3):
    url = EUTILS + "/" + endpoint + "?" + urllib.parse.urlencode(params)
    last = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(2 + 2 * i)
    raise RuntimeError(f"E-utilities failed: {endpoint} {params} :: {last}")


def esearch(term, retmax=40, mindate=None, maxdate=None, db="gds"):
    p = {
        "db": db,
        "term": term,
        "retmax": str(retmax),
        "retmode": "json",
        "sort": "relevance",
    }
    if mindate:
        p["mindate"] = mindate
        p["maxdate"] = maxdate or "2026"
        p["datetype"] = "pdat"
    txt = eutil("esearch.fcgi", p)
    return json.loads(txt).get("esearchresult", {})


def esummary(ids, db="gds"):
    if not ids:
        return {}
    p = {"db": db, "id": ",".join(ids), "retmode": "json"}
    txt = eutil("esummary.fcgi", p)
    return json.loads(txt).get("result", {})


def run(tag, term, retmax=40, mindate=None, maxdate=None):
    print("\n" + "=" * 92)
    print(f"[{tag}] term = {term}")
    print("=" * 92)
    res = esearch(term, retmax=retmax, mindate=mindate, maxdate=maxdate)
    ids = res.get("idlist", [])
    print(f"  → count={res.get('count')}  returned={len(ids)}")
    if not ids:
        return {"tag": tag, "term": term, "count": 0, "items": []}
    summ = esummary(ids)
    items = []
    for i in ids:
        d = summ.get(i, {})
        if not d:
            continue
        rec = {
            "gse": d.get("accession", ""),
            "title": d.get("title", ""),
            "taxon": d.get("taxon", ""),
            "n_samples": d.get("n_samples", ""),
            "gdstype": d.get("gdsType", ""),
            "pdat": d.get("PDAT", ""),
            "summary": (d.get("summary", "") or "")[:600],
        }
        items.append(rec)
        print(
            f"  {rec['gse']:<12} n={str(rec['n_samples']):<5} {rec['pdat']:<12} "
            f"{rec['title'][:88]}"
        )
    return {"tag": tag, "term": term, "count": int(res.get("count", 0)), "items": items}


QUERIES = [
    # ---------- B-14 空间转录组 ----------
    ("B14_spatial_kidney_visium", '(kidney[All Fields] OR renal[All Fields]) AND (spatial transcriptomics[All Fields] OR Visium[All Fields] OR "spatial profiling"[All Fields])', 40, None, None),
    ("B14_spatial_lupus", '(lupus nephritis[All Fields] OR lupus[All Fields]) AND (spatial transcriptomics[All Fields] OR Visium[All Fields] OR GeoMx[All Fields] OR "spatial profiling"[All Fields])', 40, None, None),
    ("B14_geomx_kidney", 'GeoMx[All Fields] AND (kidney[All Fields] OR renal[All Fields])', 40, None, None),
    ("B14_spatial_ckd", '(chronic kidney disease[All Fields] OR diabetic kidney[All Fields] OR IgA nephropathy[All Fields]) AND (spatial transcriptomics[All Fields] OR Visium[All Fields])', 40, None, None),

    # ---------- C-3 纤维化 / CI 注释 ----------
    ("C3_ln_chronicity", 'lupus nephritis[All Fields] AND (chronicity[All Fields] OR "chronicity index"[All Fields] OR fibrosis[All Fields]) AND (biopsy[All Fields] OR kidney[All Fields])', 40, None, None),
    ("C3_ci_expression", '"chronicity index"[All Fields] AND (expression[All Fields] OR transcriptom*[All Fields] OR microarray[All Fields] OR RNA-seq[All Fields])', 40, None, None),
    ("C3_fibrosis_kidney_expr", '(kidney[All Fields] OR renal[All Fields]) AND fibrosis[All Fields] AND (transcriptom*[All Fields] OR RNA-seq[All Fields]) AND (biopsy[All Fields])', 40, "2015", "2026"),
    ("C3_interstitial_fibrosis_tub", '(interstitial fibrosis[All Fields] OR tubular atrophy[All Fields]) AND (transcriptom*[All Fields] OR "gene expression"[All Fields]) AND kidney[All Fields]', 40, "2015", "2026"),

    # ---------- C-1 治疗前后配对 ----------
    ("C1_ln_paired_biopsy", 'lupus nephritis[All Fields] AND (paired[All Fields] OR serial[All Fields] OR repeat[All Fields] OR longitudinal[All Fields]) AND biopsy[All Fields] AND (expression[All Fields] OR transcriptom*[All Fields] OR RNA-seq[All Fields] OR sequencing[All Fields])', 40, None, None),
    ("C1_ln_treatment_rnaseq", 'lupus nephritis[All Fields] AND (treatment[All Fields] OR immunosuppress*[All Fields] OR induction[All Fields] OR response[All Fields]) AND (RNA-seq[All Fields] OR transcriptom*[All Fields]) AND kidney[All Fields]', 40, "2012", "2026"),
    ("C1_kidney_pair_biopsy_rnaseq", '(kidney[All Fields] OR renal[All Fields]) AND (paired biopsy[All Fields] OR serial biopsy[All Fields] OR repeat biopsy[All Fields]) AND RNA-seq[All Fields]', 40, None, None),
]

if __name__ == "__main__":
    allout = {"queries": []}
    for tag, term, retmax, mind, maxd in QUERIES:
        try:
            r = run(tag, term, retmax, mind, maxd)
        except Exception as e:  # noqa: BLE001
            print(f"  !! {tag} FAILED: {e}")
            r = {"tag": tag, "term": term, "count": -1, "items": [], "error": str(e)}
        allout["queries"].append(r)
        time.sleep(0.5)

    fp = os.path.join(OUTDIR, "59a_geo_hits_brown_followup.json")
    with open(fp, "w", encoding="utf-8") as f:
        json.dump(allout, f, ensure_ascii=False, indent=2)
    print("\nSaved:", fp)
