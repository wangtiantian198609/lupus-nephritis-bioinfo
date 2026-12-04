# -*- coding: utf-8 -*-
"""
02_extract_gse37463_gpl14663_9normal.py
============================================================
可复现流水线 · 数据提取
GSE37463 (GPL14663, Brainarray ENTREZG): 提取 9 例正常肾小球
(Living donor, H1-Glom-LD1..LD4 + H4-Glom-LD10,LD5,LD7,LD8,LD9)
输出 Entrez -> Symbol 表达矩阵（raw 与按 Symbol 去重取均值两版）。

用法：
    python 02_extract_gse37463_gpl14663_9normal.py [数据目录]
    数据目录默认 = 当前工作目录
    依赖：数据目录/geo_check/GSE37463-GPL14663_series_matrix.txt.gz
"""
import csv
import gzip
import os
import sys
from collections import defaultdict

BASE = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
SRC = os.path.join(BASE, "geo_check", "GSE37463-GPL14663_series_matrix.txt.gz")
OUT_RAW = os.path.join(BASE, "GSE37463_GPL14663_9normal_glom_expr.csv")
OUT_DEDUP = os.path.join(BASE, "GSE37463_GPL14663_9normal_glom_expr_dedup.csv")

# 目标样本（按 series matrix 中 !Sample_title 的原始顺序）
TARGET_TITLES = [
    "Healthy Living donor [H1-Glom-LD1]",
    "Healthy Living donor [H1-Glom-LD2]",
    "Healthy Living donor [H1-Glom-LD3]",
    "Healthy Living donor [H1-Glom-LD4]",
    "Healthy Living donor [H4-Glom-LD10]",
    "Healthy Living donor [H4-Glom-LD5]",
    "Healthy Living donor [H4-Glom-LD7]",
    "Healthy Living donor [H4-Glom-LD8]",
    "Healthy Living donor [H4-Glom-LD9]",
]
TARGET_LABELS = [
    "H1-Glom-LD1", "H1-Glom-LD2", "H1-Glom-LD3", "H1-Glom-LD4",
    "H4-Glom-LD10", "H4-Glom-LD5", "H4-Glom-LD7", "H4-Glom-LD8", "H4-Glom-LD9",
]


def parse_series_matrix(gz_path):
    """返回 (titles, gsm_ids, table_rows)；table_rows 每行 = [ID_REF] + 各样本值"""
    titles, gsm_ids, header = [], [], None
    table_rows, in_table = [], False
    with gzip.open(gz_path, "rt", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                gsm_ids = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!series_matrix_table_end"):
                in_table = False
            elif in_table:
                parts = line.split("\t")
                if header is None:
                    header = [x.strip('"') for x in parts]
                else:
                    table_rows.append([x.strip('"') for x in parts])
    assert len(gsm_ids) == len(titles), (len(gsm_ids), len(titles))
    return titles, gsm_ids, header, table_rows


def main():
    print("解析:", SRC)
    titles, gsm_ids, header, table_rows = parse_series_matrix(SRC)
    print("matrix 样本数:", len(titles), "探针行:", len(table_rows))

    # 按标题精确匹配目标样本（保持 TARGET_TITLES 顺序）。
    # 注意: 数据表首列为 ID_REF, 因此用 header.index(gsm) 定位列,
    # 不能直接使用 titles 的索引（会整体偏移 1 列）。
    title2idx = {t: i for i, t in enumerate(titles)}
    sel = []  # (数据表列索引, 标签)
    for tt, lab in zip(TARGET_TITLES, TARGET_LABELS):
        if tt not in title2idx:
            raise SystemExit("未找到样本: %s" % tt)
        gsm_id = gsm_ids[title2idx[tt]]
        if gsm_id not in header:
            raise SystemExit("样本 %s 的 GSM %s 不在数据表表头中" % (tt, gsm_id))
        sel.append((header.index(gsm_id), lab))
    print("选定样本 %d 例:" % len(sel), ", ".join(lab for _, lab in sel))

    # Entrez -> Symbol: 复用独立平台映射表（00b 脚本生成, 与 GSE32591 同平台）
    map_src = os.path.join(BASE, "GPL14663_entrez2symbol.csv")
    if not os.path.exists(map_src):
        raise SystemExit("缺少 Entrez->Symbol 映射表: %s （请先运行 00b_gpl14663_entrez2symbol.py）" % map_src)
    entrez_map = {}
    with open(map_src, encoding="utf-8-sig") as f:
        for r in csv.reader(f):
            if r and r[0].strip() and r[0] != "Entrez_ID":
                entrez_map[r[0].strip()] = (r[1], r[2])
    print("映射表条目:", len(entrez_map))

    # 提取子矩阵
    col_idx = [i for i, _ in sel]
    rows, unmapped = [], 0
    for parts in table_rows:
        probe = parts[0]
        sym, name = entrez_map.get(probe, (None, None))
        if not sym:
            unmapped += 1
            continue
        rows.append([probe, sym, name] + [parts[c] for c in col_idx])
    print("映射成功行:", len(rows), "未映射:", unmapped)

    col_names = [lab for _, lab in sel]
    with open(OUT_RAW, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["Entrez_ID", "Gene_Symbol", "Gene_Name"] + col_names)
        w.writerows(rows)
    print("已写:", OUT_RAW)

    # 按 Symbol 去重（同名取均值）
    groups = defaultdict(list)
    for r in rows:
        groups[r[1]].append([float(x) for x in r[3:]])
    dedup, merged = [], []
    for sym, vecs in groups.items():
        name_row = next(r[2] for r in rows if r[1] == sym)
        if len(vecs) == 1:
            dedup.append([sym, name_row] + vecs[0])
        else:
            dedup.append([sym, name_row] + [sum(c) / len(vecs) for c in zip(*vecs)])
            merged.append((sym, len(vecs)))
    dedup.sort(key=lambda x: x[0])
    with open(OUT_DEDUP, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["Gene_Symbol", "Gene_Name"] + col_names)
        w.writerows(dedup)
    print("去重后基因数:", len(dedup), "合并组:", len(merged), sorted(merged)[:10])
    print("已写:", OUT_DEDUP)
    print("完成")


if __name__ == "__main__":
    main()
