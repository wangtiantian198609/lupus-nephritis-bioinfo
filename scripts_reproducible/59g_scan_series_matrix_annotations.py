# -*- coding: utf-8 -*-
"""
59g_scan_series_matrix_annotations.py
批量流式读取候选 GSE 的 series matrix 头部（只取前若干百 KB 并增量解压），
枚举每个数据集的样本注释字段与取值分布 —— 用于判断
  C-1 治疗前后配对  /  C-3 纤维化–CI 注释  /  B-14 空间平台+分区注释
是否真的可用（字段存在 = 可用；只有 group 均值 = 不可用）。
"""
import collections
import os
import re
import urllib.request
import zlib

UA = {"User-Agent": "Mozilla/5.0 (research; sm-scan)"}
SD = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(SD, "59g_series_matrix_annotations.txt")


def sm_header(gse, maxbytes=1_500_000):
    """流式读取 series matrix 前 maxbytes 字节并增量解压，返回文本"""
    stub = gse[:-3] + "nnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/matrix/{gse}_series_matrix.txt.gz"
    try:
        req = urllib.request.Request(url, headers=UA)
        d = zlib.decompressobj(16 + zlib.MAX_WBITS)
        buf = b""
        with urllib.request.urlopen(req, timeout=180) as r:
            got = 0
            while got < maxbytes:
                chunk = r.read(65536)
                if not chunk:
                    break
                got += len(chunk)
                try:
                    buf += d.decompress(chunk)
                except zlib.error:
                    break
                if b"!series_matrix_table_begin" in buf:
                    break
        return buf.decode("utf-8", "replace")
    except Exception as e:  # noqa: BLE001
        return f"__ERR__ {e}"


def summarize(txt):
    keys = collections.OrderedDict()
    n = len(re.findall(r"^!Sample_geo_accession", txt, re.M))
    for m in re.finditer(r"^!Sample_(\S+?)\t(.*)$", txt, re.M):
        k, v = m.group(1), m.group(2)
        if k.startswith("geo_accession") or k.startswith("supplementary") or k.startswith("data_processing"):
            continue
        vals = [x.strip('"') for x in v.split("\t")]
        if k.startswith("characteristics") or k.startswith("source_name"):
            fields = [x.split(": ")[0] for x in vals]
            for f0, av in zip(fields, vals):
                keys.setdefault(f0, set()).add(av)
        else:
            keys.setdefault(k, set()).add(f"<<{len(vals)} 个值>>")
    return n, keys


TARGETS = [
    ("GSE263909", "GeoMx WTA 人 LN 肾活检（Isnard, 巴黎）"),
    ("GSE180393", "C-PROBE 肾小球（含 Lupus）"),
    ("GSE180394", "C-PROBE 小管（含 Lupus）"),
    ("GSE133288", "NEPTUNE 小管间质转录组"),
    ("GSE182380", "NEPTUNE 成人小管间质 RNA-seq counts"),
    ("GSE219185", "NEPTUNE 小管间质 voom"),
    ("GSE197307", "NEPTUNE 肾小球 RNA-seq counts"),
    ("GSE104066", "NEPTUNE 肾小球转录组"),
    ("GSE108112", "肾病综合征小管间质（共享靶点）"),
    ("GSE200818", "成人筛查队列 小管间质 microarray"),
    ("GSE200828", "成人筛查队列 肾小球 microarray"),
    ("GSE239576", "活动性 LN 肾转录组（长崎, 21 例）"),
    ("GSE255265", "CKD 肾小球空间转录组（GeoMx n=106）"),
    ("GSE211785", "人肾空间多组学单细胞图谱 n=80"),
    ("GSE294519", "DKD 肾小管 GeoMx"),
    ("GSE311745", "IgAN 内皮毛细血管增生 GeoMx"),
    ("GSE183456", "KPMP 人肾 Visium"),
    ("GSE232431", "人肾 Visium FFPE（健康/CKD/AKI）"),
]

if __name__ == "__main__":
    lines = []
    for gse, note in TARGETS:
        txt = sm_header(gse)
        lines.append("\n" + "#" * 100)
        lines.append(f"### {gse}   [{note}]")
        lines.append("#" * 100)
        if txt.startswith("__ERR__") or len(txt) < 200:
            lines.append(f"  <无 series matrix 或读取失败>  {txt[:160]}")
            continue
        n, keys = summarize(txt)
        lines.append(f"  样本数(矩阵列) = {n}")
        for k, vs in keys.items():
            u = sorted(vs)
            if k in ("title",):
                lines.append(f"    - {k}: 示例 {u[:6]}")
            elif len(u) <= 1 and u and u[0].startswith("<<"):
                lines.append(f"    - {k}: {u[0]}")
            else:
                show = u[:26]
                lines.append(f"    - {k}  (n_distinct={len(u)}): {show}")
        # 明确的可用性判据
        flat = " | ".join(k.lower() for k in keys)
        hits = [w for w in ["chronicity", "activity", "fibrosis", "scleros", "banff",
                            "interstitial", "tubular atrophy", "class", "region",
                            "follow", "months", "timepoint", "biopsy"] if w in flat]
        lines.append(f"  >>> 关键字段命中: {hits}")
        print(f"{gse}: n={n} 关键字段={hits}")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print("\nSaved:", OUT)
