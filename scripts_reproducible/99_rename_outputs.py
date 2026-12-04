# -*- coding: utf-8 -*-
"""
99_rename_outputs.py
============================================================
可复现流水线 · 输出正式命名（ASCII 名 -> 中文正式名）
============================================================
R 在 Windows/Git Bash 下写中文文件名会乱码，因此各 R 脚本只写
ASCII 名（如 limma_degA.csv）。本脚本在流水线最后运行，把关键
输出复制为论文存档用的中文正式名（幂等：重复运行只覆盖不报错）。

用法：
    python 99_rename_outputs.py [数据目录]
    数据目录默认 = 当前工作目录
    建议在 00-19 全部运行完后执行一次；之后可随时重跑。

映射说明：key = ASCII 名（R 脚本实际写出）, value = 中文正式名。
"""
import os
import shutil
import sys

BASE = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()

RENAME = [
    # ---- 09 训练集合并 ----
    ("train55_raw.csv", "训练集_GSE32591_46例+GSE37463GPL14663_9正常_55例.csv"),
    # ---- 10 ComBat ----
    ("train55_combat.csv", "训练集55例_ComBat批次校正后.csv"),
    ("fig_combat_pca_before_after.png", "ComBat校正前后PCA对比.png"),
    # ---- 11/12 limma DEG ----
    ("limma_degA.csv", "limma_DEG_方案A_ComBat.csv"),
    ("limma_degB.csv", "limma_DEG_方案B_批次进模型.csv"),
    ("limma_DEG_sens46.csv", "limma_DEG_敏感性_GSE32591单独46例.csv"),
    # ---- 13 WGCNA ----
    ("WGCNA_gene_module_kME_GS.csv", "WGCNA_基因模块归属与kME_GS.csv"),
    ("WGCNA_module_trait_summary.csv", "WGCNA_模块性状相关汇总.csv"),
    ("WGCNA_hub_top30.csv", "WGCNA_各模块前30hub基因.csv"),
    ("WGCNA_module_eigengenes.csv", "WGCNA_模块eigengenes.csv"),
    # ---- 14 验证集 ----
    ("validation_signature_genes.csv", "验证集_候选基因签名.csv"),
    ("validation59_merged.csv", "验证集59例_合并矩阵.csv"),
    ("validation_class_scores.csv", "验证集_病理分型打分.csv"),
    ("validation_tests_results.txt", "验证集_三重防线结果报告.txt"),
    ("val_roc_perm.png", "验证集_ROC与双置换检验.png"),
    ("val_platform_effect_diag.png", "验证集_平台效应诊断_随机基因负对照.png"),
    ("val_class_gradient.png", "验证集_病理分型梯度图.png"),
    ("train55_5foldCV_results.csv", "训练集55例_5折CV严格无泄露结果.csv"),
    # ---- 14c 平台-aware 检验 ----
    ("platform_aware_checks_results.txt", "验证集_平台aware检验报告.txt"),
    ("val_platform_permutation_null.png", "验证集_平台空分布_随机基因负对照B1000.png"),
    # ---- 14d GSE112943 同平台验证 ----
    ("gse112943_validation_results.txt", "验证集_GSE112943_同平台验证结果.txt"),
    ("gse112943_validation_null.png", "验证集_GSE112943_随机基因空分布.png"),
    ("validation_evidence_comparison.png", "验证集_跨平台vs同平台证据对比图.png"),
    # ---- 15b 并入版敏感性分析 (55例 + GSE127797 41LN = 96例) ----
    ("merge96_raw.csv", "并入版_96例原始矩阵.csv"),
    ("merge96_combat.csv", "并入版_96例ComBat后矩阵.csv"),
    ("deg96.csv", "并入版_96例limma_DEG.csv"),
    ("cand96.csv", "并入版_96例候选基因.csv"),
    ("wgcna96_module_summary.csv", "并入版_96例WGCNA模块汇总.csv"),
    ("wgcna96_gene_module_GS.csv", "并入版_96例WGCNA基因模块GS.csv"),
    ("merge96_sensitivity_results.txt", "并入版_96例敏感性分析报告.txt"),
    ("sensitivity_GS55_vs_GS96.png", "并入版_96例_GS55_vs_GS96一致性图.png"),
    # ---- 14e 组织差异加固 ----
    ("tissue_composition_check.txt", "组织成分与稀释敏感性_加固分析报告.txt"),
    ("tissue_marker_expression.png", "验证集_组织标志基因表达与敏感性.png"),
    # ---- 14f 缺失基因偏倚检查 ----
    ("missing_gene_bias_check.txt", "验证集_缺失基因偏倚检查报告.txt"),
    # ---- 16/17 富集 ----
    ("enrich_cand268_GO_BP.csv", "富集_268候选基因_GO_BP.csv"),
    ("enrich_cand268_GO_CC.csv", "富集_268候选基因_GO_CC.csv"),
    ("enrich_cand268_GO_MF.csv", "富集_268候选基因_GO_MF.csv"),
    ("enrich_cand268_KEGG.csv", "富集_268候选基因_KEGG.csv"),
    ("enrich_cand268_Reactome.csv", "富集_268候选基因_Reactome.csv"),
    ("fig_268_GO_BP.png", "268候选基因_GO_BP点图.png"),
    ("fig_268_GO_CC.png", "268候选基因_GO_CC点图.png"),
    ("fig_268_GO_MF.png", "268候选基因_GO_MF点图.png"),
    ("fig_268_KEGG.png", "268候选基因_KEGG点图.png"),
    ("fig_268_Reactome.png", "268候选基因_Reactome点图.png"),
    ("fig_268_cnetplot_GO_BP.png", "268候选基因_GO_BP_cnet图.png"),
    ("enrichment_summary.csv", "富集_汇总表.csv"),
    ("gene_symbol_to_entrez_mapping.csv", "基因Symbol_Entrez映射表.csv"),
    ("fig_modules_GO_BP_combined.png", "4模块_GO_BP对比点图_标准版.png"),
    ("fig_modules_GO_BP_combined_relaxed.png", "4模块_GO_BP对比点图_放宽版.png"),
    ("fig_modules_Reactome_combined.png", "4模块_Reactome对比点图_标准版.png"),
    ("fig_modules_Reactome_combined_relaxed.png", "4模块_Reactome对比点图_放宽版.png"),
    ("fig_modules_KEGG_combined.png", "4模块_KEGG对比点图.png"),
    # ---- 17/18 GSEA ----
    ("gsea_allGenes_GO_BP.csv", "GSEA_全基因_GO_BP.csv"),
    ("gsea_allGenes_KEGG.csv", "GSEA_全基因_KEGG.csv"),
    ("gsea_pink_terms.csv", "GSEA_pink模块相关GO_BP.csv"),
    ("gsea_pink_KEGG.csv", "GSEA_pink模块相关KEGG.csv"),
    ("gsea_red_terms.csv", "GSEA_red模块相关GO_BP.csv"),
    ("gsea_red_KEGG.csv", "GSEA_red模块相关KEGG.csv"),
    ("fig_gsea_ridgeplot.png", "GSEA_全基因GO_BP_ridge图.png"),
]


def main():
    print("数据目录:", BASE)
    n_ok, n_miss = 0, 0
    search_dirs = [BASE, os.path.join(BASE, "repro_smoke"), os.path.join(BASE, "geo_search")]
    for src, dst in RENAME:
        # 在 BASE、repro_smoke、geo_search 三个目录中依次查找源文件
        sp = None
        for d in search_dirs:
            cand = os.path.join(d, src)
            if os.path.exists(cand):
                sp = cand
                break
        dp = os.path.join(BASE, dst)
        if sp is not None:
            shutil.copy2(sp, dp)
            n_ok += 1
            print("  [OK] %s -> %s" % (sp, dst))
        else:
            n_miss += 1
            print("  [跳过] 源不存在: %s" % src)
    print("完成: 重命名 %d 个, 跳过 %d 个" % (n_ok, n_miss))


if __name__ == "__main__":
    main()
