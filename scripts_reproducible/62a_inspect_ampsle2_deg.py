## 62a_inspect_ampsle2_deg.py
## 检视 AMP SLE Phase II 公开 DEG 表结构（Case-Control in Tissue 优先）
import pandas as pd, numpy as np, sys

F = "DEG_results.xlsx"
SHEETS = ["Case-Control in Tissue", "Chronicity in Tissue", "Activity in Tissue"]

for sh in SHEETS:
    print("=" * 110)
    print("SHEET:", sh)
    try:
        df = pd.read_excel(F, sheet_name=sh)
    except Exception as e:
        print("  READ FAIL", repr(e)); continue
    print("  shape:", df.shape)
    print("  columns:", list(df.columns)[:30])
    print("  dtypes:\n", df.dtypes.head(20).to_string())
    print("  head:")
    with pd.option_context("display.max_columns", 30, "display.width", 250):
        print(df.head(4).to_string())
    # 唯一值（找 cell type / contrast 列）
    for c in df.columns[:6]:
        u = df[c].dropna().unique()
        if 1 < len(u) <= 60:
            print(f"  [{c}] n_unique={len(u)} : {list(u)[:40]}")
    sys.stdout.flush()
