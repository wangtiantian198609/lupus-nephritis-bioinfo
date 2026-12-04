# -*- coding: utf-8 -*-
"""
59j_sync_to_F.py —— 把本轮新增/修改的 brown 检索产物同步到 F 盘镜像，并做全字节校验
（本机 bash coreutils 垫片缺失，cmp/cat 不可用 → 统一用 Python 全字节相等 + md5）
"""
import hashlib
import os
import shutil

SRC_DOCS = [
    r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59\brown模块_公共数据可得性检索报告_2026-10-03.md",
    r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59\brown模块_独立研究可行性与思路清单.md",
]
SRC_SCRIPT_DIR = r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59\scripts_reproducible"
DST_ROOT = r"F:\2026.8.16起博士课题返工"


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def copy_verify(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    shutil.copy2(src, dst)
    a = open(src, "rb").read()
    b = open(dst, "rb").read()
    ok = (a == b) and (md5(src) == md5(dst))
    print(f"{'OK ' if ok else 'FAIL'}  {os.path.basename(src):<58} {len(a):>9} B  md5={md5(src)[:12]}")
    return ok


if __name__ == "__main__":
    allok = True
    for s in SRC_DOCS:
        if os.path.exists(s):
            allok &= copy_verify(s, os.path.join(DST_ROOT, os.path.basename(s)))
        else:
            print("MISSING", s)

    fdir = os.path.join(DST_ROOT, "scripts_reproducible")
    for n in sorted(os.listdir(SRC_SCRIPT_DIR)):
        if n.startswith("59") and n.endswith(".py"):
            allok &= copy_verify(os.path.join(SRC_SCRIPT_DIR, n), os.path.join(fdir, n))

    # 检索原始产物一并留档
    for n in ["59a_geo_hits_brown_followup.json", "59b_geo_candidates_parsed.json",
              "59d_geo_round2.json", "59f_geo_round3.json", "59h_final_gap.json",
              "59e_xenium_panel_genes.txt", "59i_wta_targets.txt"]:
        p = os.path.join(SRC_SCRIPT_DIR, n)
        if os.path.exists(p):
            allok &= copy_verify(p, os.path.join(fdir, n))

    print("\n=== F 盘同步", "全部通过" if allok else "存在差异", "===")
