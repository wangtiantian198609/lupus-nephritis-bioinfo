#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
61a_gse98422_build_counts.py
GSE98422 样本级 kallisto 输出 -> 基因级 counts 矩阵（自建管线第一步）

背景：
  GEO GSE98422 的 series matrix 是作者处理的 log2 值（14,816 基因 x 27 样本），
  第三方 Zenodo 汇编（记录 23427810）的矩阵与该 GEO 矩阵基因数完全一致，
  说明汇编并未真正从 raw counts 重处理。
  真正的定量原始输出在样本级 supplementary：kallisto 结果
  （target_id / length / eff_length / est_counts / tpm）。
  本脚本从 est_counts 聚合到基因级，供自有 edgeR 管线使用。

样本框（已由 GSE98422_family.soft.gz 核实）：
  Series 共 31 样本 = 27 肾活检（GPL11154 HiSeq 2000）+ 4 例 HeLa 细胞系（GPL20301，体外机制实验）
  27 肾活检：GSM2595144-150 = healthy(7) ；GSM2595151-170 = LN(20)
  4 例 HeLa 不参与本分析。

输出：
  gse98422_gene_counts.csv       基因(symbol) x 27 样本 counts
  gse98422_sample_map.csv        样本 -> GSM / 标题 / 分组 / 平台
"""
import gzip, glob, os, csv, sys
from collections import defaultdict

BASE = "F:/2026.8.16起博士课题返工"
KD    = os.path.join(BASE, "gse98422_kallisto")

# 分组（由 SOFT 文件的 characteristics: disease 字段核实）
HEALTHY = ["GSM2595144", "GSM2595145", "GSM2595146", "GSM2595147",
           "GSM2595148", "GSM2595149", "GSM2595150"]
LN      = ["GSM25951%d" % i for i in range(51, 71)]   # GSM2595151..GSM2595170

TITLE = {"GSM2595144": "T011", "GSM2595145": "T012", "GSM2595146": "T013",
         "GSM2595147": "T014", "GSM2595148": "T015", "GSM2595149": "T017",
         "GSM2595150": "T018", "GSM2595151": "T4813", "GSM2595152": "T4814",
         "GSM2595153": "T4824", "GSM2595154": "T4825", "GSM2595155": "T4826",
         "GSM2595156": "T4844", "GSM2595157": "T4865", "GSM2595158": "T4873",
         "GSM2595159": "T4891", "GSM2595160": "T4899", "GSM2595161": "T5041",
         "GSM2595162": "T5042", "GSM2595163": "T5048", "GSM2595164": "T5070",
         "GSM2595165": "T5072", "GSM2595166": "T5078", "GSM2595167": "T5079",
         "GSM2595168": "T5082", "GSM2595169": "T5084", "GSM2595170": "T5085"}
GROUP = {g: "healthy" for g in HEALTHY}
GROUP.update({g: "LN" for g in LN})


def parse_one(path):
    """返回 {symbol: est_counts_sum} 与库大小"""
    acc = defaultdict(float)
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if header[0] != "target_id":
            sys.exit("意外表头: %s -> %s" % (path, header))
        i_id, i_cnt = header.index("target_id"), header.index("est_counts")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= max(i_id, i_cnt):
                continue
            parts = f[i_id].split("|")
            # kallisto/Ensembl cDNA header: ENST|ENSG|OTTHUMG|OTTHUMT|tx_name|SYMBOL|len|...
            sym = parts[5] if len(parts) >= 6 else parts[0]
            if not sym or sym == "-":
                continue
            try:
                acc[sym] += float(f[i_cnt])
            except ValueError:
                continue
    return acc


def main():
    files = sorted(glob.glob(os.path.join(KD, "GSM*.txt.gz")))
    if len(files) != 27:
        sys.exit("期望 27 个样本文件，实得 %d" % len(files))
    gsm_of = {os.path.basename(p).split(".")[0]: p for p in files}

    per_sample, lib_size = {}, {}
    for gsm, p in sorted(gsm_of.items()):
        acc = parse_one(p)
        per_sample[gsm] = acc
        lib_size[gsm] = sum(acc.values())
        print("  %s  genes=%d  lib=%.0f" % (gsm, len(acc), lib_size[gsm]))

    genes = sorted(set().union(*[set(a) for a in per_sample.values()]))
    print("合并基因数:", len(genes))

    out_mat = os.path.join(BASE, "gse98422_gene_counts.csv")
    with open(out_mat, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["gene"] + sorted(gsm_of))
        for g in genes:
            w.writerow([g] + ["%.4f" % per_sample[s].get(g, 0.0) for s in sorted(gsm_of)])
    print("写出:", out_mat)

    out_map = os.path.join(BASE, "gse98422_sample_map.csv")
    with open(out_map, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["gsm", "title", "group", "platform", "lib_size"])
        for gsm in sorted(gsm_of):
            w.writerow([gsm, TITLE[gsm], GROUP[gsm], "GPL11154", "%.0f" % lib_size[gsm]])
    print("写出:", out_map)

    n_ln = sum(1 for g in gsm_of if GROUP[g] == "LN")
    n_hc = sum(1 for g in gsm_of if GROUP[g] == "healthy")
    print("样本框: LN=%d, healthy=%d" % (n_ln, n_hc))


if __name__ == "__main__":
    main()
