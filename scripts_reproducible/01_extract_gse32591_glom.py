# -*- coding: utf-8 -*-
"""
01_extract_gse32591_glom.py
============================================================
可复现流水线 · 数据提取
GSE32591 (GPL14663, Brainarray ENTREZG): 提取 46 例肾小球样本
(LN 32 + 正常LD 14)，输出 Entrez -> Symbol 表达矩阵
（raw 与按 Symbol 去重取均值两版）。

用法：
    python 01_extract_gse32591_glom.py [数据目录]
    数据目录默认 = 当前工作目录
    输入：数据目录/geo_check/GSE32591_matrix.txt
         数据目录/GPL14663_entrez2symbol.csv  (由 00b 脚本生成)
    输出：数据目录/GSE32591_GPL14663_46glom_expr.csv
         数据目录/GSE32591_GPL14663_46glom_expr_dedup.csv
"""
import csv
import os
import sys
from collections import defaultdict

BASE = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
MATRIX = os.path.join(BASE, "geo_check", "GSE32591_matrix.txt")
MAP_FILE = os.path.join(BASE, "GPL14663_entrez2symbol.csv")  # 由 00b 生成, 打破 01/02 循环依赖
OUT_RAW = os.path.join(BASE, "GSE32591_GPL14663_46glom_expr.csv")
OUT_DEDUP = os.path.join(BASE, "GSE32591_GPL14663_46glom_expr_dedup.csv")

# 1. Entrez -> (Symbol, Name) 映射（来自独立平台映射表）
if not os.path.exists(MAP_FILE):
    raise SystemExit("缺少映射表: %s （请先运行 00b_gpl14663_entrez2symbol.py）" % MAP_FILE)
entrez_map = {}
with open(MAP_FILE, encoding="utf-8-sig") as f:
    r = csv.reader(f)
    next(r)
    for row in r:
        if row and row[0].strip():
            entrez_map[row[0].strip()] = (row[1], row[2])
print("映射表探针数:", len(entrez_map))

# 2. 解析 series matrix
header = None      # ID_REF行
titles = None      # !Sample_title行
gsm = None
data_lines = []
in_table = False
with open(MATRIX, encoding="utf-8") as f:
    for line in f:
        line = line.rstrip("\n")
        if line.startswith("!Sample_title"):
            titles = [x.strip('"') for x in line.split("\t")[1:]]
        elif line.startswith("!Sample_geo_accession"):
            gsm = [x.strip('"') for x in line.split("\t")[1:]]
        elif line.startswith("!series_matrix_table_begin"):
            in_table = True
        elif line.startswith("!series_matrix_table_end"):
            in_table = False
        elif in_table and line.startswith('"ID_REF"'):
            header = [x.strip('"') for x in line.split("\t")]
        elif in_table and line.startswith('"'):
            data_lines.append(line)
print("样本标题数:", len(titles), "表格行数:", len(data_lines))

# 3. 选取肾小球样本列（Glom_LN_* 与 Glom_LD_*）
sel = []  # (列索引, 样本名)
for i, t in enumerate(titles):
    if t.startswith("Glom_LN_") or t.startswith("Glom_LD_"):
        sel.append((header.index(gsm[i]), t))
n_ln = sum(1 for _, t in sel if t.startswith("Glom_LN_"))
n_ld = len(sel) - n_ln
print("选定样本: LN %d + 正常LD %d = %d" % (n_ln, n_ld, len(sel)))

# 4. 输出（Entrez_ID, Gene_Symbol, Gene_Name + 样本列）
rows = []
unmapped = 0
for line in data_lines:
    parts = [x.strip('"') for x in line.split("\t")]
    probe = parts[0]
    sym, name = entrez_map.get(probe, (None, None))
    if not sym:
        unmapped += 1
        continue
    rows.append([probe, sym, name] + [parts[c] for c, _ in sel])
print("映射成功行:", len(rows), "未映射:", unmapped)

col_names = [t for _, t in sel]
with open(OUT_RAW, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["Entrez_ID", "Gene_Symbol", "Gene_Name"] + col_names)
    w.writerows(rows)

# 5. 同名取均值去重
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
print("去重后基因数:", len(dedup), "合并组:", len(merged), sorted(merged))
print("完成:", OUT_RAW)
print("完成:", OUT_DEDUP)
