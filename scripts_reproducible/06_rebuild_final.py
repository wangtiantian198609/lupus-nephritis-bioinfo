# -*- coding: utf-8 -*-
"""用最终确认的映射集合重建用户文件的修正去重版
用法: python 06_rebuild_final.py [数据目录] [用户文件.csv]
    数据目录默认 = 当前工作目录
    用户文件默认 = F:/2026.8.16起博士课题返工/GSE37463-GPL11670-正常肾小球样本18_我下载，用于验证正确性.csv
"""
import csv, json, os, sys
from collections import defaultdict

BASE = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
USER_CSV = (sys.argv[2] if len(sys.argv) > 2 else
            r"F:/2026.8.16起博士课题返工/GSE37463-GPL11670-正常肾小球样本18_我下载，用于验证正确性.csv")
OUT_EXPR = os.path.join(BASE, "GSE37463_GPL11670_用户文件_基因名修正去重.csv")
OUT_MAP = os.path.join(BASE, "基因名修正对照表_用户文件.csv")

diff = json.load(open(os.path.join(BASE, "gene_diff_user_vs_ours.json"), encoding="utf-8"))
confirmed = json.load(open(os.path.join(BASE, "online_confirmed.json"), encoding="utf-8"))
manual = json.load(open(os.path.join(BASE, "manual_confirmed.json"), encoding="utf-8"))

alias_map = dict(diff["resolved_aliases"])          # 971 前期已验证
alias_map.update({                                  # 7 Excel日期损坏
    "1-Dec": "BHLHE40", "2-Mar": "MARCHF2", "3-Mar": "MARCHF3",
    "5-Mar": "MARCHF5", "6-Mar": "MARCHF6", "7-Mar": "MARCHF7", "15-Sep": "SELENOF"})
alias_map.update(confirmed)                         # 159 反向alias审计确认
alias_map.update(manual)                            # 7 人工确认
keep_as_is = {"TIMM23", "ZNF783"}                   # 本身即现行符号

# 读取用户文件
rows = []
with open(USER_CSV, encoding="utf-8-sig") as f:
    reader = csv.reader(f)
    header = [h.strip() for h in next(reader)]
    for r in reader:
        if r and r[0].strip():
            rows.append([r[0].strip()] + [float(x) for x in r[1:]])

unmatched = set(diff["unmatched_user_only"])         # 用户文件独有的1264个符号
final_rows, rename_log, drop_log = [], [], []
for r in rows:
    old = r[0]
    if old in alias_map:
        new = alias_map[old]
        rename_log.append((old, new, "旧名修正(已验证)"))
        final_rows.append([new] + r[1:])
    elif old in unmatched:
        drop_log.append(old)                         # 废弃克隆ID无现行对应,删除
    else:
        final_rows.append(r)                         # 本身即现行符号,保留

# 同名取均值
groups = defaultdict(list)
for r in final_rows:
    groups[r[0]].append(r[1:])
dedup, merged = [], []
for sym, vecs in groups.items():
    n = len(vecs)
    if n == 1:
        dedup.append([sym] + vecs[0])
    else:
        dedup.append([sym] + [sum(c) / n for c in zip(*vecs)])
        merged.append((sym, n))
dedup.sort(key=lambda x: x[0])

with open(OUT_EXPR, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["Gene_Symbol"] + header[1:])
    w.writerows(dedup)

with open(OUT_MAP, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["原符号", "处理后符号", "处理方式"])
    for old, new, how in rename_log:
        w.writerow([old, new, how])
    for sym, n in sorted(merged):
        w.writerow(["%s (x%d)" % (sym, n), sym, "重复基因取均值"])
    for old in sorted(drop_log):
        w.writerow([old, "", "废弃克隆ID,无现行对应,删除"])

print("输入基因行:", len(rows))
print("改名:", len(rename_log), "删除:", len(drop_log), "合并组:", len(merged))
print("最终基因数:", len(dedup))
