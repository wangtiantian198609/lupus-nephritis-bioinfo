# -*- coding: utf-8 -*-
"""
59f_geo_round3_spatial_human.py
第三轮：锁定「全转录组空间平台」上的人肾（含 LN/CKD）数据集
 - Visium / Visium HD（全转录组，测序法）
 - GeoMx WTA（全转录组，数字空间图谱）
 - Slide-seq / stereo-seq
并对候选逐条打印 title/summary/design/样本标题
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ACC = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
UA = {"User-Agent": "Mozilla/5.0 (research; geo-round3)"}
SD = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(SD, "geo_soft_cache")
os.makedirs(CACHE, exist_ok=True)


def get(url, retries=3):
    last = None
    for i in range(retries):
        try:
            return urllib.request.urlopen(
                urllib.request.Request(url, headers=UA), timeout=90).read().decode("utf-8", "replace")
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(2 + 2 * i)
    raise RuntimeError(str(last))


def esearch(term, retmax=30, db="gds"):
    p = {"db": db, "term": term, "retmax": str(retmax), "retmode": "json", "sort": "relevance"}
    return json.loads(get(EUTILS + "/esearch.fcgi?" + urllib.parse.urlencode(p))).get("esearchresult", {})


def esummary(ids, db="gds"):
    if not ids:
        return {}
    p = {"db": db, "id": ",".join(ids), "retmode": "json"}
    return json.loads(get(EUTILS + "/esummary.fcgi?" + urllib.parse.urlencode(p))).get("result", {})


def soft(acc):
    fp = os.path.join(CACHE, acc + ".txt")
    if os.path.exists(fp) and os.path.getsize(fp) > 300:
        return open(fp, encoding="utf-8", errors="replace").read()
    t = get(f"{ACC}?acc={acc}&targ=self&form=text&view=brief")
    with open(fp, "w", encoding="utf-8") as f:
        f.write(t)
    time.sleep(0.6)
    return t


def parse(txt):
    def one(k):
        m = re.search(rf"^!{k} = (.*)$", txt, re.M)
        return m.group(1).strip() if m else ""

    def multi(k):
        return [m.group(1).strip() for m in re.finditer(rf"^!{k} = (.*)$", txt, re.M)]

    org = sorted(set(re.findall(r"^!Sample_organism_ch1 = (.*)$", txt, re.M)))
    chars = multi("Sample_characteristics_ch1")
    return {
        "title": one("Series_title"), "pmid": one("Series_pubmed_id"),
        "pdat": one("Series_submission_date")[:11],
        "n": len(multi("Series_sample_id")),
        "gpl": sorted(set(re.findall(r"^!Series_platform_id = (GPL\d+)", txt, re.M))),
        "org": org, "summary": one("Series_summary"), "design": one("Series_overall_design"),
        "titles": [x for x in multi("Sample_title") if not x.startswith("GSM")][:26],
        "chars": chars[:20],
    }


QUERIES = [
    ("R3_kidney_spatial_human_all",
     '"Homo sapiens"[Organism] AND (kidney[All Fields] OR renal[All Fields] OR glomerul*[All Fields]) AND ("spatial transcriptomics"[All Fields] OR "spatial profiling"[All Fields] OR "Visium"[All Fields] OR "Slide-seq"[All Fields] OR "stereo-seq"[All Fields] OR "digital spatial profiling"[All Fields])',
     40),
    ("R3_lupus_spatial_any",
     '(lupus[All Fields] OR "SLE"[All Fields]) AND (kidney[All Fields] OR renal[All Fields] OR glomerul*[All Fields]) AND (spatial[All Fields] OR Visium[All Fields] OR GeoMx[All Fields] OR Xenium[All Fields] OR "Slide-seq"[All Fields])',
     40),
    ("R3_kidney_fibrosis_spatial",
     '(kidney[All Fields] OR renal[All Fields]) AND (fibrosis[All Fields] OR "chronic kidney"[All Fields]) AND ("Visium"[All Fields] OR "spatial transcriptomics"[All Fields] OR "GeoMx"[All Fields]) AND "Homo sapiens"[Organism]',
     40),
    ("R3_kidney_geomx_wta",
     '(kidney[All Fields] OR renal[All Fields]) AND ("GeoMx"[All Fields] OR "digital spatial profiling"[All Fields] OR "whole transcriptome atlas"[All Fields]) AND "Homo sapiens"[Organism]',
     40),
    ("R3_visium_hd_kidney",
     '(kidney[All Fields] OR renal[All Fields]) AND ("Visium HD"[All Fields] OR "VisiumHD"[All Fields])',
     20),
]

DETAIL = ["GSE171406", "GSE232431", "GSE304669", "GSE298953", "GSE206306", "GSE307817",
          "GSE264393", "GSE264334", "GSE306852", "GSE333529", "GSE263909", "GSE311745",
          "GSE277674", "GSE192994", "GSE190094", "GSE183456", "GSE235841", "GSE294965",
          "GSE245870", "GSE281078"]

if __name__ == "__main__":
    out = {"queries": []}
    for tag, term, rm in QUERIES:
        print("\n" + "=" * 96)
        print(f"[{tag}]")
        print("=" * 96)
        try:
            r = esearch(term, rm)
            ids = r.get("idlist", [])
            print(f"  count={r.get('count')} returned={len(ids)}")
            s = esummary(ids)
            items = []
            for i in ids:
                d = s.get(i, {})
                if not d or not str(d.get("accession", "")).startswith("GSE"):
                    continue
                rec = {"gse": d["accession"], "title": d.get("title", ""),
                       "n": d.get("n_samples", ""), "pdat": d.get("PDAT", "")}
                items.append(rec)
                print(f"  {rec['gse']:<11} n={str(rec['n']):<5} {rec['pdat']:<11} {rec['title'][:88]}")
            out["queries"].append({"tag": tag, "count": int(r.get("count", 0)), "items": items})
        except Exception as e:  # noqa: BLE001
            print("  !!", e)
        time.sleep(0.4)

    print("\n" + "#" * 96)
    print("候选细节（全转录组空间平台优先）")
    print("#" * 96)
    det = []
    for acc in DETAIL:
        try:
            t = soft(acc)
            d = parse(t)
            d["acc"] = acc
            det.append(d)
            print("\n" + "-" * 96)
            print(f"{acc}  n={d['n']}  GPL={','.join(d['gpl'])}  org={'; '.join(d['org'])[:50]}  PMID={d['pmid']}")
            print(f"  T: {d['title']}")
            print(f"  D: {d['design'][:330]}")
            for x in d["chars"][:6]:
                print(f"     ch: {x[:130]}")
            for x in d["titles"][:8]:
                print(f"     st: {x[:110]}")
        except Exception as e:  # noqa: BLE001
            print(f"\n{acc} !! {e}")
    out["details"] = det

    fp = os.path.join(SD, "59f_geo_round3.json")
    with open(fp, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("\nSaved:", fp)
