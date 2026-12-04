## 62b_brown_in_ampsle2.py
## 决定性检验：在独立队列（AMP SLE Phase II，156 LN + 30 对照，snRNA 混合模型）中
##   ① LN vs 对照的【近端小管细胞内】brown 效应
##   ② brown 与慢性化指数（CI）的关联
##   ③ brown 与活动指数（AI）的关联
## 设计上 beta 即为"细胞类型内"效应 -> 天然控制了细胞构成
import pandas as pd, numpy as np, sys
from scipy import stats

BASE = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
F = "DEG_results.xlsx"

mod = pd.read_csv(f"{BASE}/_ascii_module_kME.csv")
brown = set(mod.loc[mod["Module"].astype(str).str.lower() == "brown", "Gene_Symbol"].astype(str))
turq  = set(mod.loc[mod["Module"].astype(str).str.lower() == "turquoise", "Gene_Symbol"].astype(str))
red   = set(mod.loc[mod["Module"].astype(str).str.lower() == "red", "Gene_Symbol"].astype(str))
pink  = set(mod.loc[mod["Module"].astype(str).str.lower() == "pink", "Gene_Symbol"].astype(str))
c268  = pd.read_csv(f"{BASE}/_ascii_cand268.csv")
sig268 = set(c268["gene"].astype(str))
five = {"IFI44","ISG20","GATA3","PARP12","TGFBI"}
SETS = {"brown": brown, "turquoise": turq, "red": red, "pink": pink,
        "signature268": sig268, "signature5": five}
print("gene set sizes:", {k: len(v) for k, v in SETS.items()})

def analyse(sheet, drop_x_na=True):
    print("\n" + "=" * 118)
    print(f"SHEET: {sheet}")
    df = pd.read_excel(F, sheet_name=sheet)
    df["gene"] = df["gene"].astype(str)
    out = []
    for ct, g in df.groupby("celltype"):
        g = g.dropna(subset=["beta", "padj"]).copy()
        if len(g) < 500: continue
        gw_beta = g["beta"].values
        for name, s in SETS.items():
            sub = g[g["gene"].isin(s)]
            if len(sub) < 5: continue
            sig = sub[sub["padj"] < 0.05]
            n_sig = len(sig)
            n_down = int((sig["beta"] < 0).sum()); n_up = int((sig["beta"] > 0).sum())
            # 模块整体位移检验（brown 成员 vs 该细胞类型全部其他基因）
            others = g.loc[~g["gene"].isin(s), "beta"].values
            try:
                u = stats.mannwhitneyu(sub["beta"].values, others, alternative="two-sided")
                p_mw = u.pvalue
            except Exception:
                p_mw = np.nan
            out.append(dict(celltype=ct, gene_set=name, n_in_ct=len(sub),
                            median_beta=round(float(np.median(sub["beta"])), 4),
                            mean_beta=round(float(np.mean(sub["beta"])), 4),
                            n_padj05=n_sig, n_down=n_down, n_up=n_up,
                            frac_sig=round(n_sig/len(sub), 4),
                            p_vs_bg=p_mw))
    res = pd.DataFrame(out)
    # 焦点：Proximal Tubule / Loop of Henle
    for focus in ["Proximal Tubule", "Loop of Henle", "Distal Nephron", "Interstitial/Stromal", "Glomerular"]:
        r = res[res["celltype"] == focus]
        if r.empty: continue
        print(f"\n--- {focus} （细胞类型内效应）---")
        print(f'{"gene_set":14s} {"n":>5s} {"median_beta":>12s} {"padj<.05":>9s} {"down":>6s} {"up":>5s} {"p_vs_bg":>12s}')
        for _, x in r.sort_values("median_beta").iterrows():
            print(f'{x["gene_set"]:14s} {x["n_in_ct"]:5d} {x["median_beta"]:12.4f} '
                  f'{x["n_padj05"]:9d} {x["n_down"]:6d} {x["n_up"]:5d} {x["p_vs_bg"]:12.3g}')
    return res, df

res_cc, df_cc = analyse("Case-Control in Tissue")
res_ch, df_ch = analyse("Chronicity in Tissue")
res_ac, df_ac = analyse("Activity in Tissue")

res_cc.to_csv("62b_case_control_tissue.csv", index=False)
res_ch.to_csv("62b_chronicity_tissue.csv", index=False)
res_ac.to_csv("62b_activity_tissue.csv", index=False)

## ── 焦点：近端小管内的 brown 成员逐基因明细 ─────────────────────────
print("\n" + "=" * 118)
print("近端小管（Proximal Tubule）内 brown 成员的 LN vs 对照明细（padj<0.05）")
pt = df_cc[(df_cc["celltype"] == "Proximal Tubule") & (df_cc["gene"].isin(brown))]
pt_sig = pt[pt["padj"] < 0.05].sort_values("beta")
print(f"brown 在 PT 中检出 {len(pt)} 个；padj<0.05 者 {len(pt_sig)} 个 "
      f"（下调 {int((pt_sig['beta']<0).sum())}，上调 {int((pt_sig['beta']>0).sum())}）")
if len(pt_sig):
    with pd.option_context("display.width", 200):
        print(pt_sig[["gene", "beta", "p", "padj"]].head(40).to_string(index=False))

print("\n关键基因跨细胞类型（LN vs 对照 beta / padj）：")
key = ["UMOD","FBP1","PDK4","GPX3","ASS1","CXCL14","HGD","PC","OGDHL","HPD","CDH16","FXYD2","ALDH1L1","TNNC1"]
sub = df_cc[df_cc["gene"].isin(key)]
piv = sub.pivot_table(index="gene", columns="celltype", values="beta", aggfunc="first")
pivp = sub.pivot_table(index="gene", columns="celltype", values="padj", aggfunc="first")
piv.to_csv("62b_key_genes_beta.csv"); pivp.to_csv("62b_key_genes_padj.csv")
cols = [c for c in ["Proximal Tubule","Loop of Henle","Distal Nephron","Interstitial/Stromal","Glomerular"] if c in piv.columns]
with pd.option_context("display.width", 240):
    print("\n[beta]"); print(piv[cols].round(3).to_string())
    print("\n[padj]"); print(pivp[cols].round(4).to_string())
print("\nDONE")
