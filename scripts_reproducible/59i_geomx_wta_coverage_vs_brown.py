# -*- coding: utf-8 -*-
"""
59i_geomx_wta_coverage_vs_brown.py
决定性问题 2：GeoMx 全转录组图谱（WTA）能覆盖多少 brown 模块基因？
做法：下载 GSE277674 随附的官方 WTA 探针定义 Hs_R_NGS_WTA_v1.0.pkc.gz，
      解析其中的靶标基因名，与本地 brown 550 / 268 候选池 / 5 基因签名求交集。
"""
import csv
import gzip
import io
import json
import os
import re
import urllib.request

WORK = r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59"
SD = os.path.join(WORK, "scripts_reproducible")
CACHE = os.path.join(SD, "cache_wta")
os.makedirs(CACHE, exist_ok=True)
UA = {"User-Agent": "Mozilla/5.0 (research)"}
URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE277nnn/GSE277674/suppl/"
       "GSE277674_Hs_R_NGS_WTA_v1.0.pkc.gz")
LOCAL = os.path.join(CACHE, "Hs_R_NGS_WTA_v1.0.pkc.gz")


def download():
    if os.path.exists(LOCAL) and os.path.getsize(LOCAL) > 100_000:
        print("[cache]", LOCAL, os.path.getsize(LOCAL), "bytes")
        return
    print("[dl]", URL)
    with urllib.request.urlopen(urllib.request.Request(URL, headers=UA), timeout=600) as r, \
            open(LOCAL, "wb") as f:
        n = 0
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            f.write(b)
            n += len(b)
    print(f"[dl] {n/1e6:.2f} MB")


def wta_targets():
    raw = gzip.open(LOCAL, "rb").read().decode("utf-8", "replace")
    # pkc 是制表符分隔的探针-靶标映射；靶标名形如 NM_000xxx.3 或基因名
    names = set()
    for line in raw.splitlines():
        parts = [p.strip().strip('"') for p in line.split("\t")]
        for p in parts:
            if re.fullmatch(r"[A-Za-z0-9\-\._]{2,40}", p or ""):
                names.add(p)
    return raw, names


def read_col(path, col):
    s = set()
    if not os.path.exists(path):
        return s
    with open(path, encoding="utf-8-sig", errors="replace") as f:
        for row in csv.DictReader(f):
            v = row.get(col)
            if v:
                s.add(v.strip().upper())
    return s


if __name__ == "__main__":
    download()
    raw, names = wta_targets()
    print(f"[pkc] 文本长度={len(raw)}  解析出候选词={len(names)}")
    print("[pkc] 前 20 行：")
    for l in raw.splitlines()[:6]:
        print("   ", l[:220])

    # 本地基因集
    brown = set()
    with open(os.path.join(WORK, "WGCNA_基因模块归属与kME_GS.csv"),
              encoding="utf-8-sig", errors="replace") as f:
        for row in csv.DictReader(f):
            if str(row.get("Module", "")).lower() == "brown":
                g = row.get("Gene_Symbol", "")
                if g:
                    brown.add(g.strip().upper())

    KEY = ["UMOD", "FBP1", "PDK4", "PC", "OGDHL", "ALDH1L1", "HPD", "PRODH2", "KLK1",
           "GPX3", "CDH16", "FXYD2", "TNNC1", "TNNT2", "MYL3", "MYL4", "TPM2", "CACNA1S",
           "SLC25A1", "FGFR4", "G6PC3", "IGF1", "CCN2", "AKR1A1", "LDHB", "PKM", "ALDOC",
           "GPI", "PGM1", "ACACA", "CS", "ECHS1", "HSD17B2", "S100A2", "ZBTB16", "CXCL14"]

    inter = sorted(brown & names)
    print(f"\n[结果] WTA 命中 brown: {len(inter)}/{len(brown)} = {100*len(inter)/max(len(brown),1):.1f}%")
    print("   示例命中:", ", ".join(inter[:50]))
    print("\n[点名] ")
    print("  在 WTA 内:", ", ".join([g for g in KEY if g in names]))
    print("  不在 WTA :", ", ".join([g for g in KEY if g not in names]))

    with open(os.path.join(SD, "59i_wta_targets.txt"), "w", encoding="utf-8") as f:
        for n in sorted(names):
            f.write(n + "\n")
    print("\nSaved: 59i_wta_targets.txt")
