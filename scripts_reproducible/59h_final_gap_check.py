# -*- coding: utf-8 -*-
"""
59h_final_gap_check.py
收尾核查：
 (1) GSE211785 / GSE255265 / GSE294519 / GSE298953 / GSE307817 的平台、panel、疾病构成
 (2) NEPTUNE 是否存在「随访/第二次活检」配对转录组（C-1 替代方案）
 (3) 是否另有人 LN 空间数据集（全转录组平台）未在上一轮命中
 (4) 逐 GSM 校验 GSE263909 的 ROI 分区（是否只有肾小球）
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ACC = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
UA = {"User-Agent": "Mozilla/5.0 (research; gap-check)"}
SD = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(SD, "geo_soft_cache")


def get(url, retries=3):
    last = None
    for i in range(retries):
        try:
            return urllib.request.urlopen(
                urllib.request.Request(url, headers=UA), timeout=90).read().decode("utf-8", "replace")
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(1.5 + 2 * i)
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
    open(fp, "w", encoding="utf-8").write(t)
    time.sleep(0.5)
    return t


def brief(acc):
    t = soft(acc)
    def one(k):
        m = re.search(rf"^!{k} = (.*)$", t, re.M)
        return m.group(1).strip() if m else ""
    return {
        "acc": acc, "title": one("Series_title"), "pmid": one("Series_pubmed_id"),
        "gpl": sorted(set(re.findall(r"^!Series_platform_id = (GPL\d+)", t, re.M))),
        "n": len(re.findall(r"^!Series_sample_id", t, re.M)),
        "type": re.findall(r"^!Series_type = (.*)$", t, re.M),
        "summary": one("Series_summary")[:900], "design": one("Series_overall_design")[:600],
        "suppl": re.findall(r"^!Series_supplementary_file = (.*)$", t, re.M),
    }


LOOK = ["GSE211785", "GSE255265", "GSE294519", "GSE298953", "GSE307817", "GSE235841",
        "GSE277674", "GSE281078", "GSE192994", "GSE333529", "GSE296304", "GSE302065"]

QUERIES = [
    ("G_neptune_followup", 'NEPTUNE[All Fields] AND ("follow-up"[All Fields] OR "follow up biopsy"[All Fields] OR "second biopsy"[All Fields] OR "repeat biopsy"[All Fields] OR "paired"[All Fields]) AND (kidney[All Fields] OR biopsy[All Fields])', 30),
    ("G_ln_visium_any2", '(lupus[All Fields] OR lupus nephritis[All Fields]) AND (glomerul*[All Fields]) AND ("spatial transcriptomics"[All Fields] OR "Visium"[All Fields])', 30),
    ("G_ln_spatial_all_human", '(("lupus nephritis"[All Fields] OR "lupus"[All Fields]) AND kidney[All Fields]) AND (spatial[All Fields] OR "in situ"[All Fields]) AND "Homo sapiens"[Organism]', 30),
    ("G_paired_kidney_biopsy_expr", '(kidney[All Fields] OR renal[All Fields]) AND ("paired biopsies"[All Fields] OR "paired biopsy"[All Fields] OR "serial biopsies"[All Fields] OR "sequential biopsies"[All Fields] OR "repeat biopsies"[All Fields]) AND (transcriptom*[All Fields] OR "gene expression"[All Fields] OR RNA-seq[All Fields]) AND "Homo sapiens"[Organism]', 30),
    ("G_kidney_before_after_treatment", '(kidney[All Fields] OR renal[All Fields] OR glomerul*[All Fields]) AND ("before and after treatment"[All Fields] OR "pre- and post-treatment"[All Fields] OR "pre-treatment and post-treatment"[All Fields]) AND (biopsy[All Fields] OR transcriptom*[All Fields])', 30),
]

if __name__ == "__main__":
    out = {"look": [], "queries": []}
    print("#" * 96)
    print("A. 重点数据集平台/panel/疾病构成")
    print("#" * 96)
    for a in LOOK:
        try:
            d = brief(a)
            out["look"].append(d)
            print(f"\n{a}  n={d['n']}  GPL={','.join(d['gpl'])}  PMID={d['pmid']}")
            print(f"   T: {d['title']}")
            print(f"   TYPE: {'; '.join(d['type'])[:120]}")
            print(f"   D: {d['design'][:280]}")
            for s in d["suppl"][:6]:
                print(f"   SUP: {s.split('/')[-1]}")
        except Exception as e:  # noqa: BLE001
            print(f"\n{a} !! {e}")

    print("\n" + "#" * 96)
    print("B. 补漏检索")
    print("#" * 96)
    for tag, term, rm in QUERIES:
        print("\n" + "=" * 92)
        print(f"[{tag}]")
        try:
            r = esearch(term, rm)
            ids = r.get("idlist", [])
            s = esummary(ids)
            items = []
            print(f"  count={r.get('count')} returned={len(ids)}")
            for i in ids:
                d = s.get(i, {})
                if not d or not str(d.get("accession", "")).startswith("GSE"):
                    continue
                rec = {"gse": d["accession"], "title": d.get("title", ""), "n": d.get("n_samples", "")}
                items.append(rec)
                print(f"  {rec['gse']:<11} n={str(rec['n']):<5} {rec['title'][:86]}")
            out["queries"].append({"tag": tag, "count": int(r.get("count", 0)), "items": items})
        except Exception as e:  # noqa: BLE001
            print("  !!", e)
        time.sleep(0.3)

    print("\n" + "#" * 96)
    print("C. GSE263909 ROI 分区逐样本校验（抽样 12 个 GSM）")
    print("#" * 96)
    t = soft("GSE263909")
    gs = re.findall(r"^!Series_sample_id = (GSM\d+)", t, re.M)
    print(f"  GSM 总数={len(gs)}")
    regions = {}
    import collections
    reg = collections.Counter()
    for g in gs[:12]:
        try:
            x = get(f"{ACC}?acc={g}&targ=self&form=text&view=brief")
            m = re.search(r"^!Sample_characteristics_ch1 = region: (.*)$", x, re.M)
            d = re.search(r"^!Sample_characteristics_ch1 = disease: (.*)$", x, re.M)
            reg[(m.group(1).strip() if m else "?", d.group(1).strip() if d else "?")] += 1
            time.sleep(0.35)
        except Exception as e:  # noqa: BLE001
            print("   !!", g, e)
    for k, v in reg.items():
        print(f"   region={k[0]:<14} disease={k[1]:<18} n={v}")
    out["gse263909_region_sample"] = {f"{k[0]}|{k[1]}": v for k, v in reg.items()}

    fp = os.path.join(SD, "59h_final_gap.json")
    json.dump(out, open(fp, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    print("\nSaved:", fp)
