## 62c_brown35_replication.py
## 独立队列复制检验：你自己在 55 例训练集发现的 brown 下调基因（brown∩DEG），
## 在 AMP SLE Phase II（156 LN + 30 对照，snRNA 混合模型，细胞类型内效应）中是否复现
import pandas as pd, numpy as np
from scipy import stats

BASE = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
F = "DEG_results.xlsx"
rng = np.random.default_rng(42)

mod = pd.read_csv(f"{BASE}/_ascii_module_kME.csv")
brown = set(mod.loc[mod["Module"].astype(str).str.lower() == "brown", "Gene_Symbol"].astype(str))

deg = pd.read_csv(f"{BASE}/limma_DEG_方案A_ComBat.csv")
print("DEG cols:", list(deg.columns)[:12], "shape:", deg.shape)
gene_col = [c for c in deg.columns if c.lower() in ("gene","genesymbol","gene_symbol","x")][0]
lfc_col  = [c for c in deg.columns if "logfc" in c.lower()][0]
padj_col = [c for c in deg.columns if "adj" in c.lower() and "val" in c.lower()][0]
deg[gene_col] = deg[gene_col].astype(str)

up = set(deg.loc[(deg[padj_col] < 0.05) & (deg[lfc_col] > 0), gene_col])
dn = set(deg.loc[(deg[padj_col] < 0.05) & (deg[lfc_col] < 0), gene_col])
brown35 = sorted(brown & dn)
print(f"\nbrown = {len(brown)}; DEG 下调 = {len(dn)}; 上调 = {len(up)}")
print(f"brown∩DEG下调 (brown35) = {len(brown35)}: {brown35}")
print(f"brown∩DEG上调 = {len(brown & up)}")

SHEETS = {"Case-Control in Tissue": "case-ctrl",
          "Chronicity in Tissue": "CI",
          "Activity in Tissue": "AI"}

summary = []
for sh, tag in SHEETS.items():
    df = pd.read_excel(F, sheet_name=sh)
    df["gene"] = df["gene"].astype(str)
    print("\n" + "=" * 112)
    print(f"SHEET {sh}   (brown35 复制检验 + 配对随机零分布)")
    for ct in ["Proximal Tubule", "Loop of Henle", "Distal Nephron",
               "Interstitial/Stromal", "Glomerular"]:
        g = df[(df["celltype"] == ct)].dropna(subset=["beta", "padj"])
        if len(g) < 500: continue
        sub = g[g["gene"].isin(brown35)]
        if len(sub) < 10:
            print(f"  {ct:22s} brown35 仅检出 {len(sub)} -> 跳过"); continue
        obs_med = float(np.median(sub["beta"]))
        obs_mean = float(np.mean(sub["beta"]))
        n_sig = int((sub["padj"] < 0.05).sum())
        n_dn = int(((sub["padj"] < 0.05) & (sub["beta"] < 0)).sum())
        n_up = int(((sub["padj"] < 0.05) & (sub["beta"] > 0)).sum())
        # 配对随机零分布（同基因数）
        pool = g["beta"].values
        k = len(sub)
        draws = np.array([np.median(rng.choice(pool, size=k, replace=False)) for _ in range(10000)])
        p_emp = (np.sum(np.abs(draws) >= abs(obs_med)) + 1) / (len(draws) + 1)
        summary.append(dict(sheet=tag, celltype=ct, n_b35=k, beta_median=round(obs_med, 4),
                            beta_mean=round(obs_mean, 4), n_sig05=n_sig, n_down=n_dn, n_up=n_up,
                            p_emp_median=round(p_emp, 5)))
        print(f"  {ct:22s} n={k:3d}  median_beta={obs_med:+.4f}  mean={obs_mean:+.4f}  "
              f"padj<.05: {n_sig:3d} (down {n_dn}, up {n_up})   随机零分布 p={p_emp:.4f}")

    # 逐基因明细（仅 case-control 的 PT）
    if tag == "case-ctrl":
        g = df[(df["celltype"] == "Proximal Tubule")].dropna(subset=["beta","padj"])
        sub = g[g["gene"].isin(brown35)].sort_values("beta")
        print("\n  [Proximal Tubule 中 brown35 逐基因 LN vs 对照]")
        with pd.option_context("display.width", 160):
            print(sub[["gene","beta","z.score","p","padj"]].to_string(index=False))

s = pd.DataFrame(summary)
s.to_csv("62c_brown35_replication.csv", index=False)
print("\n" + "=" * 112)
print("汇总：")
with pd.option_context("display.width", 200):
    print(s.to_string(index=False))
print("\nDONE")
