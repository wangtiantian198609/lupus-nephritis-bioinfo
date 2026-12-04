# -*- coding: utf-8 -*-
"""
59b_fetch_geo_soft_candidates.py
目的：对 59a 检索出的候选 GSE 拉取 GEO SOFT brief，提取
      title / summary / overall design / platform / n_samples / 前若干 sample title
用途：人工判读三条路线（C-1 治疗配对 / C-3 纤维化-CI 注释 / B-14 空间转录组）是否打开
"""
import os
import re
import time
import urllib.request

BASE = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
UA = {"User-Agent": "Mozilla/5.0 (research; geo-soft-fetch)"}
OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "geo_soft_cache")
os.makedirs(OUTDIR, exist_ok=True)

CANDIDATES = [
    # --- B-14 空间转录组 ---
    "GSE322686",  # Longitudinal Multiomic and Spatial Transcriptomic Profiling of LN Progression
    "GSE306852",  # Spatial Analysis of T Cell Clonality in Autoimmune Kidney Disease (TRV probes)
    "GSE264393", "GSE264334", "GSE264321", "GSE265819",  # Multiscale topology subcellular spatial
    "GSE192994", "GSE192995", "GSE192996",  # Digital spatial profiling glomeruli progression
    "GSE311745",  # Spatial transcriptomic IgAN endocapillary hypercellularity
    "GSE303481", "GSE294965",  # Spatio-temporal glomerular crescent formation
    "GSE190094",  # Slide-seqV2 human kidney disease-specific
    "GSE183456",  # KPMP atlas spatial localization
    "GSE199711", "GSE183277", "GSE183276",  # KPMP atlas scRNA/snRNA
    "GSE328849", "GSE325587",  # IL-32 lipid droplet tubular spatial
    "GSE277674", "GSE277672",  # GeoMx MCD / rigor reproducibility
    "GSE308709",  # Cellular and Spatial Drivers of Unresolved Injury
    "GSE235841",  # Multi-omic primary human kidney medulla-specific GeoMx
    "GSE253439", "GSE282059",  # CosMx human kidney
    "GSE278766",  # CosMx vs GeoMx same human kidney
    "GSE261545",  # Histopathological-based analysis of human kidney spatial data
    "GSE232431",  # Spatial Visium FFPE samples
    "GSE200115",  # Resident macrophage subpopulations microenvironments
    "GSE294137",  # rat trauma-induced AKI spatial
    "GSE232222",  # Mosaic loss of Y in CKD
    # --- C-3 纤维化 / CI 注释 ---
    "GSE180393", "GSE180394", "GSE180395",  # C-PROBE cohort
    "GSE239576",  # active LN renal transcriptome
    "GSE127797",  # LN histological lesions (本地已有)
    "GSE295373",  # donors' diabetes evolution
    "GSE137570",  # FRMD3 chronic kidney
    "GSE181757",  # renal allograft progressive decline
    # --- C-1 治疗前后配对 ---
    "GSE175759",  # tubulointerstitial RNA-seq 90
    "GSE42648",   # miRNA repeat biopsies LN
    "GSE157293",  # whole transcriptome kidney LN
    "GSE99967",   # neutrophil signature adult vs pediatric LN
    "GSE49898",   # stage specific genes LN response to treatment
    "GSE131882",  # (试) AMP LN single cell
    "GSE272546",  # (试) probe
]


def fetch(acc):
    url = f"{BASE}?acc={acc}&targ=self&form=text&view=brief"
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode("utf-8", "replace")


def parse(acc, txt):
    def one(key):
        m = re.search(rf"^!{key} = (.*)$", txt, re.M)
        return m.group(1).strip() if m else ""

    def multi(key):
        return [m.group(1).strip() for m in re.finditer(rf"^!{key} = (.*)$", txt, re.M)]

    samples = multi("Sample_title")
    gpls = sorted(set(re.findall(r"^!Series_platform_id = (GPL\d+)", txt, re.M)))
    return {
        "acc": acc,
        "title": one("Series_title"),
        "status": one("Series_status"),
        "pubmed": one("Series_pubmed_id"),
        "pdat": one("Series_submission_date")[:11],
        "n": len(samples),
        "gpl": gpls,
        "type": multi("Series_type"),
        "summary": one("Series_summary")[:1500],
        "design": one("Series_overall_design")[:1200],
        "samples_head": samples[:30],
        "samples_tail": samples[-6:],
        "raw": len(txt),
    }


if __name__ == "__main__":
    out = []
    for acc in CANDIDATES:
        fp = os.path.join(OUTDIR, acc + ".txt")
        try:
            if os.path.exists(fp) and os.path.getsize(fp) > 500:
                txt = open(fp, encoding="utf-8", errors="replace").read()
            else:
                txt = fetch(acc)
                with open(fp, "w", encoding="utf-8") as f:
                    f.write(txt)
                time.sleep(0.7)
            if txt.strip().startswith("Could not find") or len(txt) < 300:
                print(f"{acc}  <NOT FOUND / empty>")
                continue
            d = parse(acc, txt)
            out.append(d)
            print("=" * 100)
            print(f"{d['acc']}  n={d['n']}  GPL={','.join(d['gpl'])}  submitted={d['pdat']}  PMID={d['pubmed']}")
            print(f"  T: {d['title']}")
            if d["type"]:
                print(f"  TYPE: {'; '.join(d['type'])[:180]}")
        except Exception as e:  # noqa: BLE001
            print(f"{acc}  !! {e}")

    import json
    fp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "59b_geo_candidates_parsed.json")
    with open(fp, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("\nSaved:", fp, "count:", len(out))
