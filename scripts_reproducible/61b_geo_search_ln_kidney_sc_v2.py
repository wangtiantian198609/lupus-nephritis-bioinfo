## 61b_geo_search_ln_kidney_sc_v2.py
## 修正字段名（gdstype / seriestitle），扩大检索
import urllib.request, urllib.parse, json, time, os, sys

UA = {"User-Agent": "Mozilla/5.0 (academic research)"}
def get(u, timeout=90):
    return urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=timeout).read().decode("utf-8", "replace")

def esearch(term, retmax=100):
    u = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&retmode=json"
         f"&retmax={retmax}&term=" + urllib.parse.quote(term))
    return json.loads(get(u))["esearchresult"].get("idlist", [])

def esummary(ids):
    if not ids: return []
    out = []
    for i in range(0, len(ids), 40):
        chunk = ids[i:i+40]
        u = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&retmode=json&id="
             + ",".join(chunk))
        d = json.loads(get(u))
        for k, v in d.get("result", {}).items():
            if k != "uids": out.append(v)
        time.sleep(0.5)
    return out

HUMAN = '("Homo sapiens"[Organism]) AND '
SC = '(("single cell"[All Fields]) OR ("single-cell"[All Fields]) OR ("single nucleus"[All Fields]) OR ("single-nucleus"[All Fields]) OR ("scRNA"[All Fields]) OR ("snRNA"[All Fields]) OR ("10x"[All Fields]))'

QUERIES = {
 "Q1_LN_kidney_SC":   HUMAN + '("lupus nephritis"[All Fields]) AND (kidney[All Fields] OR renal[All Fields]) AND ' + SC,
 "Q2_LN_tubule_SC":   HUMAN + '("lupus nephritis"[All Fields]) AND (tubul*[All Fields]) AND ' + SC,
 "Q3_LN_kidney_any":  HUMAN + '("lupus nephritis"[All Fields]) AND (kidney[All Fields] OR renal[All Fields]) AND (biopsy[All Fields] OR tissue[All Fields])',
 "Q4_kidney_SC_ctrl": HUMAN + '(kidney[All Fields] OR renal[All Fields]) AND ' + SC + ' AND (healthy[All Fields] OR control[All Fields] OR donor[All Fields])',
 "Q5_SLE_kidney_SC":  HUMAN + '("systemic lupus erythematosus"[All Fields] OR SLE[All Fields]) AND (kidney[All Fields] OR renal[All Fields]) AND ' + SC,
}

report = {}
for tag, term in QUERIES.items():
    try:
        ids = esearch(term)
        sums = esummary(ids)
        items = []
        for s in sums:
            gse = s.get("accession", "")
            if not gse.startswith("GSE"): continue
            items.append({
                "gse": gse,
                "n_samples": s.get("n_samples"),
                "pdat": s.get("pdat", ""),
                "title": (s.get("title") or "").replace("\n", " ")[:135],
                "taxon": s.get("taxon", ""),
                "gdstype": (s.get("gdstype") or "")[:44],
                "gpl": s.get("gpl", ""),
                "pmid": ",".join(s.get("pubmedids", []) or []),
            })
        items.sort(key=lambda x: str(x["pdat"]), reverse=True)
        report[tag] = {"term": term, "n": len(items), "items": items}
        print("=" * 108)
        print(f'{tag}  |  n = {len(items)}')
        for it in items:
            print(f'  {it["gse"]:11s} n={str(it["n_samples"]):5s} {it["pdat"]:11s} {it["title"][:88]}')
            if it["pmid"]: print(f'{"":14s}pmid={it["pmid"]}  gpl={it["gpl"]}  {it["gdstype"]}')
        time.sleep(0.8)
    except Exception as e:
        print("ERR", tag, repr(e))

json.dump(report, open("61b_ln_kidney_sc_hits.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("\nsaved 61b_ln_kidney_sc_hits.json")
