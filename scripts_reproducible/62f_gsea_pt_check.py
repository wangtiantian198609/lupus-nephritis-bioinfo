## 62f_gsea_pt_check.py
## 目的：用 AMP SLE Phase II 公开 GSEA 表，在【基因集层面】独立检验关于近端小管的两个断言
##   断言 A：PT 内 LN 的主导变化是糖皮质激素/昼夜节律反应，而非代谢程序
##   断言 B：brown 所代表的"肾小管代谢衰竭"在通路层面不成立
## 输入：ampsle2_pub/GSEA_results.xlsx（pathway/pval/padj/ES/NES/size/celltype/variable）
import pandas as pd, numpy as np, re

PUB = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59/ampsle2_pub"
xl = pd.ExcelFile(f"{PUB}/GSEA_results.xlsx")
print("SHEETS:", xl.sheet_names)

KEY = {
    "糖皮质激素": r"GLUCOCORTICOID|GLUCOCORTICOIDE|CORTICOSTEROID|NR3C1|DEXAMETHASONE",
    "昼夜节律":  r"CIRCADIAN|RHYTHM|CLOCK|PERIOD_|ARNTL|BMAL",
    "IFN":      r"INTERFERON|_IFN_|JAK_STAT|ANTIVIRAL|RSAD2|ISG",
    "氧化磷酸化": r"OXIDATIVE_PHOSPHORYLATION|_OXPHOS|RESPIRATORY_ELECTRON",
    "脂肪酸氧化": r"FATTY_ACID|BETA_OXIDATION|LIPID_CATABOLIC|ACYL_COA",
    "PPAR/脂代谢": r"PPAR|LIPID_METABOLIC|CHOLESTEROL|TRIGLYCERIDE",
    "糖异生":    r"GLUCONEOGENESIS|GLUCOSE_6_PHOSPHATE|GLYCOLYSIS|CARBOHYDRATE",
    "小管代谢/转运": r"ORGANIC_ACID|AMINO_ACID_METABOLIC|UREA_CYCLE|NITROGEN|DRUG_METABOLIC",
    "细胞周期/增殖": r"CELL_CYCLE|MITOTIC|DNA_REPLICATION|G2M",
    "EMT/纤维化":  r"EPITHELIAL_MESENCHYMAL|EXTRACELLULAR_MATRIX|COLLAGEN|TGF_BETA|FIBRO",
    "凋亡/应激":   r"APOPTOSIS|HYPOXIA|UNFOLDED_PROTEIN|OXIDATIVE_STRESS|P53",
}
FOCUS = ["pt", "loop", "distal", "glom", "intl"]

for sheet in xl.sheet_names:
    d = xl.parse(sheet)
    print("\n" + "=" * 118)
    print(f"### SHEET: {sheet}   行数={len(d)}   细胞类型={sorted(d['celltype'].dropna().unique())}")
    print("=" * 118)
    if "case" not in sheet.lower():
        continue
    for ct in FOCUS:
        sub = d[d["celltype"].astype(str).str.fullmatch(ct) |
                d["celltype"].astype(str).str.fullmatch("resid_" + ct)]
        if len(sub) == 0:
            continue
        sig = sub[sub["padj"] < 0.05]
        print(f"\n--- {ct}  (通路总数 {len(sub)}, padj<0.05 有 {len(sig)}) ---")
        print(f"  最显著上调 Top5 (按NES):")
        for _, r in sig.nlargest(5, "NES").iterrows():
            print(f"    {r['NES']:+.2f}  padj={r['padj']:.2e}  {r['pathway'][:78]}")
        print(f"  最显著下调 Top5 (按NES):")
        for _, r in sig.nsmallest(5, "NES").iterrows():
            print(f"    {r['NES']:+.2f}  padj={r['padj']:.2e}  {r['pathway'][:78]}")
        print(f"  关键词命中（全部通路中，取 |NES| 最大的 3 条）：")
        for label, pat in KEY.items():
            m = sub[sub["pathway"].str.upper().str.contains(pat, regex=True, na=False)]
            if len(m) == 0:
                print(f"    {label:14s} 无命中"); continue
            m = m.reindex(m["NES"].abs().sort_values(ascending=False).index).head(3)
            txt = " ｜ ".join(f"{r['NES']:+.2f}(padj={r['padj']:.1e}) {r['pathway'][:44]}"
                             for _, r in m.iterrows())
            nsig = int((m["padj"] < 0.05).sum())
            print(f"    {label:14s} n={len(sub[sub['pathway'].str.upper().str.contains(pat, regex=True, na=False)]):4d}  {txt}")

print("\nDONE")
