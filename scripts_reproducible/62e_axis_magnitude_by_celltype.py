## 62e_axis_magnitude_by_celltype.py
## 目的：量化"糖皮质激素/昼夜节律轴"相对"IFN-I 核心 ISG 集合"与"brown 代谢轴"在肾内各细胞类型中的量级
## ⚠️ 口径修正（2026-10-03）：turquoise 为【固有免疫/炎症】模块，**不可代表 IFN 轴**（IFN 模块为 pink）；
##    本脚本早期版本曾把 turquoise 标为"IFN 模块"，属口径错误，数值不受影响，仅标签更正。详见 63b 与核查报告。
## 输入：ampsle2_pub/DEG_results.xlsx（Case-Control in Tissue）+ _ascii_module_kME.csv
## 输出：逐细胞类型 4 条轴的中位 beta 与 |中位 beta| 排序
import pandas as pd, numpy as np, os

BASE = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
PUB  = f"{BASE}/ampsle2_pub"
rng  = np.random.default_rng(11)

mod = pd.read_csv(f"{BASE}/_ascii_module_kME.csv")
mod["Module"] = mod["Module"].astype(str).str.lower()
gs = {m: set(mod.loc[mod["Module"] == m, "Gene_Symbol"].astype(str)) for m in
      ["brown", "turquoise", "red", "pink"]}

CLOCK_GC = {"ARNTL","CLOCK","PER1","PER2","PER3","CRY1","CRY2","NR1D1","NR1D2",
            "DBP","TEF","HLF","NFIL3","RORA","RORB","RORC","BHLHE40","BHLHE41",
            "NPAS2","CIART","TSC22D3","ZBTB16","PDK4","FSTL3"}
IFN_I = {"ISG15","ISG20","IFI44","IFI44L","IFI27","IFIT1","IFIT3","MX1","MX2","OAS1",
         "OAS2","OAS3","OASL","RSAD2","SIGLEC1","USP18","STAT1","STAT2","IRF7","IRF9",
         "XAF1","LY6E","SP110","PLSCR1","EPSTI1","HERC5","CMPK2","DDX58","DDX60",
         "PARP9","PARP12","GBP1","GBP2","GBP4","GBP5","SAMD9","SAMD9L","IFI6","IFI16",
         "IFIH1","TRIM22","TRIM38","PHF11"}

df = pd.read_excel(f"{PUB}/DEG_results.xlsx", sheet_name="Case-Control in Tissue")
df["gene"] = df["gene"].astype(str)
CELLTYPES = ["Proximal Tubule","Loop of Henle","Distal Nephron","Glomerular",
             "Interstitial/Stromal","T/NK","B/Plasma","Myeloid"]
AXES = [("clock/GC (24)", CLOCK_GC),
        ("IFN-I canonical", IFN_I),
        ("turquoise (固有免疫模块)", gs["turquoise"]),
        ("brown (代谢/结构)", gs["brown"])]

rows = []
print("=" * 118)
print("逐细胞类型：LN vs 对照 细胞类型内效应（中位 beta）｜来源 AMP SLE Phase II 公开 DEG 表")
print("=" * 118)
for ct in CELLTYPES:
    g = df[df["celltype"] == ct].dropna(subset=["beta", "padj"])
    if len(g) < 300:
        print(f"[skip] {ct}: 仅 {len(g)} 基因"); continue
    pool = g["beta"].values
    print(f"\n### {ct}   (背景基因 n={len(g)})")
    rec = {"celltype": ct}
    for label, gset in AXES:
        v = g.loc[g["gene"].isin(gset), "beta"].values
        if len(v) < 5:
            print(f"  {label:24s} 基因过少 (n={len(v)})，跳过"); continue
        med = float(np.median(v))
        k = len(v)
        draws = np.array([np.median(rng.choice(pool, size=k, replace=False)) for _ in range(20000)])
        p = (np.sum(np.abs(draws) >= abs(med)) + 1) / (len(draws) + 1)
        rng_band = np.percentile(np.abs(draws), [2.5, 97.5])
        padj_sig = int((g.loc[g["gene"].isin(gset), "padj"] < 0.05).sum())
        print(f"  {label:24s} n={k:4d}  median_beta={med:+.4f}  |med|={abs(med):.4f}  "
              f"p_emp={p:.4f}  padj<.05: {padj_sig}")
        rec[label] = med
        rec[label + "_p"] = p
        rec[label + "_n"] = k
    rows.append(rec)

out = pd.DataFrame(rows)
out.to_csv(f"{PUB}/62e_axis_magnitude_by_celltype.csv", index=False,
           encoding="utf-8-sig")

print("\n" + "=" * 118)
print("汇总表（中位 beta）")
print("=" * 118)
show = ["celltype"] + [a[0] for a in AXES]
print(out[show].to_string(index=False, float_format=lambda x: f"{x:+.4f}"))

print("\n" + "=" * 118)
print("轴量级比：|clockGC| ÷ |turquoise 固有免疫模块|  （>1 表示激素/节律轴在量级上压过该模块）")
print("=" * 118)
for _, r in out.iterrows():
    a, b = abs(r["clock/GC (24)"]), abs(r["turquoise (固有免疫模块)"])
    if b > 0:
        print(f"  {r['celltype']:22s} {a:.4f} / {b:.4f} = {a/b:6.2f}×")

print("\nDONE")
