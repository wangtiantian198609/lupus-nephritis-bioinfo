## 61d_sync_brown_verdict_to_F.py
## 同步本轮（裁决性检验）产物到 F 盘并做全字节 + md5 校验
import os, shutil, hashlib, sys

SRC_ROOT = r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59"
SRC_SC = os.path.join(SRC_ROOT, "scripts_reproducible")
SRC_PUB = os.path.join(SRC_ROOT, "ampsle2_pub")
DST_ROOT = r"F:\2026.8.16起博士课题返工"
DST_SC = os.path.join(DST_ROOT, "scripts_reproducible")
DST_PUB = os.path.join(DST_ROOT, "ampsle2_pub")

pairs = [
    (os.path.join(SRC_ROOT, "brown模块_独立队列裁决性检验_2026-10-03.md"),
     os.path.join(DST_ROOT, "brown模块_独立队列裁决性检验_2026-10-03.md")),
    (os.path.join(SRC_ROOT, "brown模块_独立研究价值评估_2026-10-03.md"),
     os.path.join(DST_ROOT, "brown模块_独立研究价值评估_2026-10-03.md")),
    (os.path.join(SRC_ROOT, "brown模块_裁决性检验_太奶通俗版_2026-10-03.md"),
     os.path.join(DST_ROOT, "brown模块_裁决性检验_太奶通俗版_2026-10-03.md")),
    (os.path.join(SRC_ROOT, "P1_IFN口径核查_模块读数与干扰素强度_2026-10-03.md"),
     os.path.join(DST_ROOT, "P1_IFN口径核查_模块读数与干扰素强度_2026-10-03.md")),
]
for f in ["61a_geo_search_ln_kidney_sc.py", "61b_geo_search_ln_kidney_sc_v2.py",
          "61c_fetch_ln_sc_candidates.py", "61c_ln_sc_candidates.json",
          "61a_ln_kidney_sc_hits.json", "61b_ln_kidney_sc_hits.json",
          "62a_inspect_ampsle2_deg.py", "62b_brown_in_ampsle2.py",
          "62c_brown35_replication.py", "62d_clock_gc_confound.py",
          "62e_axis_magnitude_by_celltype.py", "62f_gsea_pt_check.py",
          "62g_gsea_chronicity_check.py",
          "63a_scan_turquoise_ifn.py", "63b_module_vs_coreifn_dilution.py",
          "61a_report.txt", "61b_report.txt", "61c_report.txt", "63a_report.txt",
          "61d_sync_brown_verdict_to_F.py"]:
    p = os.path.join(SRC_SC, f)
    if os.path.exists(p):
        pairs.append((p, os.path.join(DST_SC, f)))
for f in ["62a_report.txt", "62b_report.txt", "62c_report.txt", "62d_report.txt",
          "62e_report.txt", "62f_report.txt", "62g_report.txt",
          "63b_report.txt", "63b_module_dilution.csv",
          "62e_axis_magnitude_by_celltype.csv",
          "62b_case_control_tissue.csv", "62b_chronicity_tissue.csv",
          "62b_activity_tissue.csv", "62b_key_genes_beta.csv",
          "62b_key_genes_padj.csv", "62c_brown35_replication.csv",
          "DEG_results.xlsx", "GSEA_results.xlsx"]:
    p = os.path.join(SRC_PUB, f)
    if os.path.exists(p):
        pairs.append((p, os.path.join(DST_PUB, f)))

def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

ok = fail = skip = 0
for s, d in pairs:
    if not os.path.exists(s):
        print("SRC MISSING:", os.path.basename(s)); skip += 1; continue
    os.makedirs(os.path.dirname(d), exist_ok=True)
    shutil.copyfile(s, d)
    if open(s, "rb").read() == open(d, "rb").read() and md5(s) == md5(d):
        print(f"OK  {os.path.getsize(s):>9} B  {os.path.basename(s)}"); ok += 1
    else:
        print("DIFFER:", os.path.basename(s)); fail += 1

print(f"\n=== 同步完成: {ok} 成功 / {fail} 失败 / {skip} 缺源 ===")
sys.exit(1 if fail else 0)
