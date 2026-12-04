## 62d_clock_gc_confound.py
## 量化混杂：brown 在 PT 内 LN 下调的信号，有多少由"昼夜节律/糖皮质激素响应"基因承载？
##   ① 独立检验 clock/GC 基因集本身的位移
##   ② 留一法：从 brown 中剔除 clock/GC 基因、或仅剔除 PDK4，看剩余位移
import pandas as pd, numpy as np

BASE = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
F = "DEG_results.xlsx"
rng = np.random.default_rng(7)

mod = pd.read_csv(f"{BASE}/_ascii_module_kME.csv")
brown = set(mod.loc[mod["Module"].astype(str).str.lower() == "brown", "Gene_Symbol"].astype(str))

CLOCK_GC = {"ARNTL","CLOCK","PER1","PER2","PER3","CRY1","CRY2","NR1D1","NR1D2",
            "DBP","TEF","HLF","NFIL3","RORA","RORB","RORC","BHLHE40","BHLHE41",
            "NPAS2","CIART","TSC22D3","ZBTB16","PDK4","FSTL3"}
CLOCK_GC_IN_BROWN = sorted(brown & CLOCK_GC)
print("clock/GC 基因集中属于 brown 的:", CLOCK_GC_IN_BROWN, f"(n={len(CLOCK_GC_IN_BROWN)})")

df = pd.read_excel(F, sheet_name="Case-Control in Tissue")
df["gene"] = df["gene"].astype(str)

def shift(vals, pool, label):
    med = float(np.median(vals)); mean = float(np.mean(vals))
    k = len(vals)
    draws = np.array([np.median(rng.choice(pool, size=k, replace=False)) for _ in range(20000)])
    p = (np.sum(np.abs(draws) >= abs(med)) + 1) / (len(draws) + 1)
    print(f"  {label:38s} n={k:3d}  median_beta={med:+.4f}  mean={mean:+.4f}  p_emp={p:.4f}")
    return med, p

for ct in ["Proximal Tubule", "Loop of Henle", "Glomerular", "Interstitial/Stromal"]:
    g = df[df["celltype"] == ct].dropna(subset=["beta", "padj"])
    if len(g) < 500: continue
    pool = g["beta"].values
    print("\n" + "=" * 100)
    print(f"### {ct}")
    shift(g.loc[g["gene"].isin(brown), "beta"].values, pool, "brown 全模块 (550)")
    shift(g.loc[g["gene"].isin(CLOCK_GC), "beta"].values, pool, "clock/GC 基因集 (独立)")
    b_m1 = brown - CLOCK_GC
    shift(g.loc[g["gene"].isin(b_m1), "beta"].values, pool, "brown 剔除 clock/GC 后")
    b_m2 = brown - {"PDK4"}
    shift(g.loc[g["gene"].isin(b_m2), "beta"].values, pool, "brown 仅剔除 PDK4 后")
    b_m3 = brown - CLOCK_GC - {"PDK4"}
    shift(g.loc[g["gene"].isin(b_m3), "beta"].values, pool, "brown 剔除 clock/GC + PDK4 后")

## ── brown 中 clock/GC 基因在 PT 的逐基因效应 ─────────────
print("\n" + "=" * 100)
print("brown ∩ clock/GC 在 Proximal Tubule 的 LN vs 对照效应：")
pt = df[df["celltype"] == "Proximal Tubule"].dropna(subset=["beta","padj"])
r = pt[pt["gene"].isin(CLOCK_GC_IN_BROWN)].sort_values("beta")
print(r[["gene","beta","p","padj"]].to_string(index=False))
print(f"\n其中 padj<0.05: {int((r['padj']<0.05).sum())} / {len(r)}  "
      f"(下调 {int(((r['padj']<0.05)&(r['beta']<0)).sum())})")
print("\nDONE")
