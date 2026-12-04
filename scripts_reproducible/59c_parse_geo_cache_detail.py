# -*- coding: utf-8 -*-
"""
59c_parse_geo_cache_detail.py
从 59b 的 SOFT 缓存重新解析（修正样本计数：brief 视图用 Series_sample_id），
并按重点清单输出 title/summary/design/样本名前若干，供判读三条路线是否打开。
"""
import os
import re

CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "geo_soft_cache")

PRIORITY = [
    # (acc, 备注)
    ("GSE322686", "★ LN 纵向多组学 + 空间转录组"),
    ("GSE306852", "自身免疫性肾病 T 细胞克隆空间（TRV probe）"),
    ("GSE264393", "Multiscale topology 亚细胞空间"),
    ("GSE264334", "Multiscale topology 亚细胞空间"),
    ("GSE264321", "Multiscale topology 亚细胞空间"),
    ("GSE265819", "Multiscale topology 亚细胞空间"),
    ("GSE192994", "GeoMx 肾小球疾病进展"),
    ("GSE192996", "GeoMx 肾小球疾病进展"),
    ("GSE192995", "GeoMx 肾小球疾病进展"),
    ("GSE311745", "IgAN 内皮毛细血管增生空间"),
    ("GSE303481", "新月体形成 时空"),
    ("GSE294965", "新月体形成 时空"),
    ("GSE190094", "★ Slide-seqV2 人肾疾病特异图谱"),
    ("GSE183456", "KPMP 空间定位"),
    ("GSE308709", "未解决损伤 细胞与空间驱动"),
    ("GSE235841", "GeoMx 髓质特异基因"),
    ("GSE253439", "CosMx 980-plex 人肾"),
    ("GSE282059", "CosMx 6000-plex 人肾"),
    ("GSE278766", "CosMx vs GeoMx 同组织"),
    ("GSE261545", "人肾空间 病理组学"),
    ("GSE232431", "Visium FFPE"),
    ("GSE200115", "巨噬细胞微环境（小鼠）"),
    ("GSE180393", "C-PROBE 肾小球"),
    ("GSE180394", "C-PROBE 小管"),
    ("GSE180395", "C-PROBE 肾小球+小管"),
    ("GSE239576", "活动性 LN 肾转录组"),
    ("GSE127797", "LN 组织学病变分子表型（本地已有）"),
    ("GSE137570", "FRMD3 CKD 严重度"),
    ("GSE181757", "移植肾 1 年活检后功能下降"),
    ("GSE295373", "供者糖尿病肾转录组演变"),
    ("GSE175759", "小管间质 RNA-seq 90"),
    ("GSE42648", "LN 重复活检 miRNA"),
    ("GSE157293", "LN 肾组织全转录组"),
    ("GSE99967", "LN 中性粒签名（血）"),
    ("GSE49898", "LN 分期基因（小鼠）"),
]


def parse(acc):
    fp = os.path.join(CACHE, acc + ".txt")
    if not os.path.exists(fp):
        return None
    txt = open(fp, encoding="utf-8", errors="replace").read()
    if len(txt) < 300 or txt.strip().startswith("Could not find"):
        return None

    def one(key):
        m = re.search(rf"^!{key} = (.*)$", txt, re.M)
        return m.group(1).strip() if m else ""

    def multi(key):
        return [m.group(1).strip() for m in re.finditer(rf"^!{key} = (.*)$", txt, re.M)]

    sids = multi("Series_sample_id")
    titles = multi("Sample_title")
    titles = [t for t in titles if not t.startswith("GSM")]
    gpls = sorted(set(re.findall(r"^!Series_platform_id = (GPL\d+)", txt, re.M)))
    org = sorted(set(re.findall(r"^!Sample_organism_ch1 = (.*)$", txt, re.M)))
    return {
        "acc": acc,
        "title": one("Series_title"),
        "pmid": one("Series_pubmed_id"),
        "pdat": one("Series_submission_date")[:11],
        "n": len(sids),
        "gpl": gpls,
        "org": org,
        "summary": one("Series_summary"),
        "design": one("Series_overall_design"),
        "titles": titles[:24],
    }


if __name__ == "__main__":
    for acc, note in PRIORITY:
        d = parse(acc)
        if not d:
            print(f"\n### {acc}  <缺缓存/不存在>  [{note}]")
            continue
        print("\n" + "#" * 100)
        print(f"### {acc}   n={d['n']}   GPL={','.join(d['gpl'])}   org={'; '.join(d['org'])[:60]}")
        print(f"    PMID={d['pmid']}  submitted={d['pdat']}   备注: {note}")
        print(f"    TITLE: {d['title']}")
        print(f"    SUMMARY: {d['summary'][:900]}")
        print(f"    DESIGN: {d['design'][:700]}")
        if d["titles"]:
            print("    SAMPLES(head):")
            for t in d["titles"]:
                print("       -", t[:110])
