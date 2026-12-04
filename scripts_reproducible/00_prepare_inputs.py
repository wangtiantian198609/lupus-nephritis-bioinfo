# -*- coding: utf-8 -*-
"""
00_prepare_inputs.py
============================================================
可复现流水线 · 第 0 步：输入文件准备
============================================================
背景：R 在 Windows/Git Bash 环境下读取中文文件名会乱码，
因此本脚本把正式中文名产物复制为 ASCII 名副本，供下游 R 脚本使用。

用法：
    python 00_prepare_inputs.py [数据目录]
    数据目录默认 = 当前工作目录（脚本所在目录的运行方式：先 cd 到数据目录）

生成（若源文件存在则覆盖副本）：
    train55_raw.csv            <- 训练集_GSE32591_46例+GSE37463GPL14663_9正常_55例.csv
    train55_combat.csv         <- 训练集55例_ComBat批次校正后.csv
    limma_degA.csv             <- limma_DEG_方案A_ComBat.csv
    limma_degB.csv             <- limma_DEG_方案B_批次进模型.csv
    deg_full.csv               <- limma_degA.csv 的同名副本（富集/GSEA 使用）
    cand268.csv                <- 验证集_候选基因签名.csv（268 候选基因）
    user_gpl11670_dedup.csv    <- GSE37463_GPL11670_用户文件_基因名修正去重.csv
"""
import os
import shutil
import sys

BASE = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()

MAPPING = [
    # (中文名正式产物, ASCII 副本名)
    ("训练集_GSE32591_46例+GSE37463GPL14663_9正常_55例.csv", "train55_raw.csv"),
    ("训练集55例_ComBat批次校正后.csv", "train55_combat.csv"),
    ("limma_DEG_方案A_ComBat.csv", "limma_degA.csv"),
    ("limma_DEG_方案B_批次进模型.csv", "limma_degB.csv"),
    ("limma_DEG_方案A_ComBat.csv", "deg_full.csv"),   # GSEA 用全基因表
    ("验证集_候选基因签名.csv", "cand268.csv"),        # 富集用 268 候选基因
    ("GSE37463_GPL11670_用户文件_基因名修正去重.csv", "user_gpl11670_dedup.csv"),
]


def main():
    print("数据目录:", BASE)
    n_ok, n_miss = 0, 0
    for src, dst in MAPPING:
        sp = os.path.join(BASE, src)
        dp = os.path.join(BASE, dst)
        if os.path.exists(sp):
            shutil.copy2(sp, dp)
            n_ok += 1
            print("  [OK] %s -> %s" % (src, dst))
        else:
            n_miss += 1
            print("  [缺失] 源文件不存在: %s （请先运行上游分析或检查路径）" % sp)
    print("完成: 复制 %d 个, 缺失 %d 个" % (n_ok, n_miss))


if __name__ == "__main__":
    main()
