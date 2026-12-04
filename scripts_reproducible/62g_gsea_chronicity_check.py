## 62g_gsea_chronicity_check.py
## 目的：用 GSEA 的 Chronicity 表独立检验——糖皮质激素/昼夜节律轴是否表现得像"疾病严重度轴"？
##   若 GC/节律程序与 CI 无关（而 IFN 程序与 CI 强相关），则支持"GC 轴=治疗伪影"而非疾病生物学
## 同时输出 PT 与其他隔室的 top up/down，供与 Case-Control 结果对照
import pandas as pd, numpy as np

PUB = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59/ampsle2_pub"
d = pd.read_excel(f"{PUB}/GSEA_results.xlsx", sheet_name="Chronicity in Tissue")
print("celltype 取值:", sorted(d["celltype"].dropna().unique()))
print("行数:", len(d))

KEY = {
    "糖皮质激素": r"GLUCOCORTICOID|CORTICOSTEROID|DEXAMETHASONE",
    "昼夜节律":  r"CIRCADIAN|_RHYTHM|ENTRAINMENT_OF_CIRCADIAN",
    "IFN":      r"INTERFERON|ANTIVIRAL|VIRAL_GENOME",
    "氧化磷酸化": r"OXIDATIVE_PHOSPHORYLATION|RESPIRATORY_ELECTRON|MITOCHONDRIAL_MEMBRANE",
    "核糖体/翻译": r"RIBOSOM|CYTOPLASMIC_TRANSLATION|PEPTIDE_BIOSYNTHETIC",
    "EMT/纤维化":  r"EPITHELIAL_MESENCHYMAL|COLLAGEN|EXTRACELLULAR_MATRIX|TGF_BETA",
    "肾小管代谢": r"ORGANIC_ACID|AMINO_ACID_METABOLIC|LIPID_CATABOLIC|FATTY_ACID",
}

for ct in ["pt", "loh", "dn", "glom", "intl", "all"]:
    sub = d[d["celltype"].astype(str).str.fullmatch(ct)]
    if len(sub) == 0:
        continue
    sig = sub[sub["padj"] < 0.05]
    print("\n" + "=" * 112)
    print(f"### Chronicity | {ct}   通路 {len(sub)} 条，padj<0.05 有 {len(sig)}")
    print("=" * 112)
    print("  最显著上调 Top4:")
    for _, r in sig.nlargest(4, "NES").iterrows():
        print(f"    {r['NES']:+.2f}  padj={r['padj']:.2e}  {r['pathway'][:76]}")
    print("  最显著下调 Top4:")
    for _, r in sig.nsmallest(4, "NES").iterrows():
        print(f"    {r['NES']:+.2f}  padj={r['padj']:.2e}  {r['pathway'][:76]}")
    print("  关键词（按 |NES| 取 2 条 + 该组 padj<0.05 数目）:")
    for label, pat in KEY.items():
        m = sub[sub["pathway"].str.upper().str.contains(pat, regex=True, na=False)]
        if len(m) == 0:
            print(f"    {label:12s} 无命中"); continue
        nsig = int((m["padj"] < 0.05).sum())
        m2 = m.reindex(m["NES"].abs().sort_values(ascending=False).index).head(2)
        txt = " ｜ ".join(f"{r['NES']:+.2f}(padj={r['padj']:.1e}) {r['pathway'][:42]}"
                         for _, r in m2.iterrows())
        print(f"    {label:12s} n={len(m):4d}  显著 {nsig:3d} 条  {txt}")

print("\nDONE")
