## 63b_module_vs_coreifn_dilution.py
## 目的：量化"用模块级读数（turquoise/pink/268）代表 IFN-I 轴强度"时的稀释倍数
## 输入：ampsle2_pub/DEG_results.xlsx（Case-Control in Tissue）+ _ascii_module_kME.csv + _ascii_cand268.csv
## 输出：逐细胞类型 各基因集的中位 beta / 置换 p / 相对核心 ISG 的稀释倍数
import pandas as pd, numpy as np, os, sys

BASE = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
PUB  = f"{BASE}/ampsle2_pub"
rng  = np.random.default_rng(23)
NPERM = 20000

# ---- 基因集 ----
mod = pd.read_csv(f"{BASE}/_ascii_module_kME.csv")
mod["Module"] = mod["Module"].astype(str).str.lower()
gs = {m: set(mod.loc[mod["Module"] == m, "Gene_Symbol"].astype(str))
      for m in ["turquoise", "pink", "red", "brown"]}

c268 = pd.read_csv(f"{BASE}/_ascii_cand268.csv")
col268 = "Gene_Symbol" if "Gene_Symbol" in c268.columns else c268.columns[0]
S268 = set(c268[col268].astype(str))
print("cand268 列名:", list(c268.columns), " 解析用列:", col268, " n =", len(S268))

IFN_I = {"ISG15","ISG20","IFI44","IFI44L","IFI27","IFIT1","IFIT3","MX1","MX2","OAS1",
         "OAS2","OAS3","OASL","RSAD2","SIGLEC1","USP18","STAT1","STAT2","IRF7","IRF9",
         "XAF1","LY6E","SP110","PLSCR1","EPSTI1","HERC5","CMPK2","DDX58","DDX60",
         "PARP9","PARP12","GBP1","GBP2","GBP4","GBP5","SAMD9","SAMD9L","IFI6","IFI16",
         "IFIH1","TRIM22","TRIM38","PHF11"}

AXES = [("IFN_core38 (核心 ISG)", IFN_I),
        ("pink_mod (P1 定义为 IFN)", gs["pink"]),
        ("turquoise_mod (固有免疫)", gs["turquoise"]),
        ("s268 (候选池)", S268),
        ("brown_mod (代谢)", gs["brown"])]

df = pd.read_excel(f"{PUB}/DEG_results.xlsx", sheet_name="Case-Control in Tissue")
df["gene"] = df["gene"].astype(str)
CELLTYPES = ["Proximal Tubule", "Loop of Henle", "Distal Nephron", "Glomerular",
             "Interstitial/Stromal", "T/NK", "B/Plasma", "Myeloid"]

rows = []
print("=" * 122)
print("LN vs 对照 细胞类型内效应（中位 beta）｜AMP SLE Phase II 公开 DEG 表｜{N}=20000 同尺寸置换")
print("=" * 122)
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
            print(f"  {label:28s} 基因过少 (n={len(v)})，跳过"); continue
        med = float(np.median(v)); k = len(v)
        draws = np.array([np.median(rng.choice(pool, size=k, replace=False))
                          for _ in range(NPERM)])
        p = (np.sum(np.abs(draws) >= abs(med)) + 1) / (len(draws) + 1)
        nsig = int((g.loc[g["gene"].isin(gset), "padj"] < 0.05).sum())
        print(f"  {label:28s} n={k:4d}  median_beta={med:+.4f}  p_emp={p:.4f}  padj<.05: {nsig} ({nsig/k*100:.0f}%)")
        rec[label] = med; rec[label + "_n"] = k; rec[label + "_p"] = p
    rows.append(rec)

out = pd.DataFrame(rows)
out.to_csv(f"{PUB}/63b_module_dilution.csv", index=False, encoding="utf-8-sig")

CORE, PINK, TUR, S2 = ([a[0] for a in AXES][i] for i in range(4))
print("\n" + "=" * 122)
print("稀释倍数：|核心 ISG 中位 beta| ÷ |其他口径中位 beta|   （=1 表示无稀释；>1 表示该口径低估 IFN 强度几倍）")
print("=" * 122)
print(f"{'细胞类型':<22s} {'core38':>9s} {'pink':>9s} {'turquoise':>10s} {'s268':>9s} | "
      f"{'稀释(pink)':>10s} {'稀释(turq)':>11s} {'稀释(268)':>10s}")
for _, r in out.iterrows():
    c = abs(r[CORE]) if CORE in r else np.nan
    def dil(x):
        return (c / abs(r[x])) if (x in r and abs(r[x]) > 1e-9) else np.nan
    print(f"{r['celltype']:<22s} {r[CORE]:+9.4f} {r[PINK]:+9.4f} {r[TUR]:+10.4f} {r[S2]:+9.4f} | "
          f"{dil(PINK):10.2f} {dil(TUR):11.2f} {dil(S2):10.2f}")

print("\n判读：稀释倍数越大 → 该口径的模块级读数越不能代表 IFN-I 轴强度。")
print("DONE")
