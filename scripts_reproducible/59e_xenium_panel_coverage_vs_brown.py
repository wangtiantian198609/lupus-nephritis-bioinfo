# -*- coding: utf-8 -*-
"""
59e_xenium_panel_coverage_vs_brown.py
决定性问题：GSE294965 所用 Xenium panel（人 LN 组织）覆盖多少 brown 模块基因？
步骤：
 1. 下载 GSE294965 单张 slide 的 cell_feature_matrix.h5（约 24 MB）
 2. 用 h5py 读取 /matrix/features/name 得到 panel 基因全集
 3. 与本地 brown 550 / brown35 / 268 候选池 / 5 基因签名 求交集
 4. 与 NanoString GSE200306 (527) 覆盖率做横向对照
"""
import csv
import os
import urllib.request

import h5py

WORK = r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59"
SD = os.path.join(WORK, "scripts_reproducible")
UA = {"User-Agent": "Mozilla/5.0 (research)"}
URL = ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8933nnn/GSM8933087/suppl/"
       "GSM8933087_0011216_cell_feature_matrix.h5")
LOCAL = os.path.join(SD, "cache_xenium", "GSM8933087_0011216_cell_feature_matrix.h5")
os.makedirs(os.path.dirname(LOCAL), exist_ok=True)


def download():
    if os.path.exists(LOCAL) and os.path.getsize(LOCAL) > 20_000_000:
        print("[cache] 已存在:", LOCAL)
        return
    print("[dl] 下载:", URL)
    req = urllib.request.Request(URL, headers=UA)
    with urllib.request.urlopen(req, timeout=600) as r, open(LOCAL, "wb") as f:
        n = 0
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            f.write(b)
            n += len(b)
    print(f"[dl] 完成 {n/1e6:.1f} MB")


def read_panel():
    out = {"by_name": None, "by_id": None}
    with h5py.File(LOCAL, "r") as h:
        feats = h["matrix/features"]
        names = [x.decode("utf-8", "replace") for x in feats["name"][:]]
        ids = [x.decode("utf-8", "replace") for x in feats["id"][:]]
        types = [x.decode("utf-8", "replace") for x in feats["feature_type"][:]] \
            if "feature_type" in feats else []
        shape = h["matrix/shape"][:] if "matrix/shape" in h else None
    out["by_name"], out["by_id"], out["types"] = names, ids, types
    out["shape"] = list(shape) if shape is not None else None
    return out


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
    p = read_panel()
    genes = set()
    for nm, ft in zip(p["by_name"], p["types"] or ["Gene Expression"] * len(p["by_name"])):
        if ft.lower().startswith("gene"):
            genes.add(nm.strip().upper())
    print(f"\n[H5] features 总数={len(p['by_name'])}  其中基因型靶标={len(genes)}  矩阵 shape={p['shape']}")
    print("     阴性对照示例:", [x for x in p["by_name"] if x.lower().startswith("neg")][:5])

    # 本地基因集
    wgcna = os.path.join(WORK, "WGCNA_基因模块归属与kME_GS.csv")
    brown_all = set()
    with open(wgcna, encoding="utf-8-sig", errors="replace") as f:
        for row in csv.DictReader(f):
            if str(row.get("Module", "")).lower() == "brown":
                g = row.get("Gene_Symbol", "")
                if g:
                    brown_all.add(g.strip().upper())
    brown35 = read_col(os.path.join(WORK, "brown35_下调基因_35个.csv"), "gene") or set()
    # 若上面文件名不存在，尝试从其它文件读取
    for cand in ["brown35.csv", "brown_35_down.csv"]:
        if not brown35:
            brown35 = read_col(os.path.join(WORK, cand), "gene") or read_col(os.path.join(WORK, cand), "Gene_Symbol")

    cand268 = read_col(os.path.join(WORK, "PPI_268候选基因_互作边表.csv"), "source")
    sig5 = {"IFI44", "ISG20", "GATA3", "PARP12", "TGFBI"}
    nano = read_col(os.path.join(WORK, "GSE200306_panel_coverage.csv"), "gene")

    def rep(label, s, base):
        if not base:
            print(f"\n{label}: <基因集为空，跳过>")
            return
        inter = sorted(base & s)
        print(f"\n{label}: {len(inter)}/{len(base)} = {100*len(inter)/len(base):.1f}% 在 panel 中")
        print("   命中:", ", ".join(inter[:60]) + (" ..." if len(inter) > 60 else ""))
        return inter

    brown_hits = rep("brown 550 全模块", genes, brown_all)
    rep("brown35 (DEG 交集下调)", genes, brown35)
    rep("268 候选池", genes, cand268)
    rep("5 基因签名", genes, sig5)
    if nano:
        print(f"\n[对照] NanoString GSE200306 panel 基因数 = {len(nano)}")
        rep("brown 550  vs NanoString", nano, brown_all)
        rep("brown35    vs NanoString", nano, brown35)

    # 关键基因点名核查
    KEY = ["UMOD", "FBP1", "PDK4", "PC", "OGDHL", "ALDH1L1", "HPD", "PRODH2", "KLK1",
           "GPX3", "CDH16", "FXYD2", "TNNC1", "TNNT2", "MYL3", "MYL4", "TPM2", "CACNA1S",
           "SLC25A1", "FGFR4", "G6PC3", "IGF1", "CCN2", "SPP1", "CD44", "LGALS3", "FN1",
           "POSTN", "ITGA11", "COL1A2", "AKR1A1", "LDHB", "PKM", "ALDOC", "GPI", "PGM1",
           "ACACA", "CS", "ECHS1", "HSD17B2", "S100A2", "ZBTB16", "CXCL14", "NFIL3"]
    print("\n[点名核查] 关键基因是否在 Xenium panel：")
    inb = [g for g in KEY if g in genes]
    outb = [g for g in KEY if g not in genes]
    print("  在 panel 内:", ", ".join(inb))
    print("  不在 panel :", ", ".join(outb))

    # 导出
    with open(os.path.join(SD, "59e_xenium_panel_genes.txt"), "w", encoding="utf-8") as f:
        for g in sorted(genes):
            f.write(g + "\n")
    if brown_hits:
        with open(os.path.join(SD, "59e_xenium_panel_brown_hits.txt"), "w", encoding="utf-8") as f:
            for g in brown_hits:
                f.write(g + "\n")
    print("\nSaved: 59e_xenium_panel_genes.txt / 59e_xenium_panel_brown_hits.txt")
