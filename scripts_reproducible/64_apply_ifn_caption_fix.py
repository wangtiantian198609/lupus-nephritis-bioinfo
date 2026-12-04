## 64_apply_ifn_caption_fix.py —— 落实 P1 IFN 口径核查（5 处修订）
## 依据：P1_IFN口径核查_模块读数与干扰素强度_2026-10-03.md §五（用户批准执行）
## 安全设计：① 原稿先备份到 _backup_20261004_ifn_fix/；② 每处替换必须先确认恰好命中 1 次，
##           任一处命中数 != 1 则整体中止、不写盘；③ 输出逐处前后片段 + 中文字数变化
import os, sys, shutil

BASE = r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59"
SRC  = os.path.join(BASE, "P1_SCI_投稿_JTM")
BK   = os.path.join(BASE, "_backup_20261004_ifn_fix")
os.makedirs(BK, exist_ok=True)

R2_NEW = ("usCD163 的无创监测价值因此获得机制解释：其组织学对应物（CD163⁺ 髓系细胞）"
          "正是 268 签名所锚定的炎症-髓系程序；在 WGCNA 层面，CD163 位于 LN 相关最强的 "
          "turquoise 模块（r = 0.873，kME = 0.870），支持该标志物的髓系程序归属；"
          "而该程序的 IFN 效应组分则由签名内的 ISG 基因（IFI44、ISG20、PARP12 等）承担，"
          "不宜以 turquoise 整模块读数代为表征。")
R2P_NEW = ("usCD163 的无创监测价值因此获得了机制解释——其组织学对应物（CD163⁺ 髓系细胞）"
           "正是 268 签名所锚定的炎症-髓系程序；在 WGCNA 层面，CD163 位于 LN 相关最强的 "
           "turquoise 模块（r = 0.873，kME = 0.870），支持该标志物的髓系程序归属；"
           "而该程序的 IFN 效应组分则由签名内的 ISG 基因（IFI44、ISG20、PARP12 等）承担，"
           "不宜以 turquoise 整模块读数代为表征。")
R4_NEW = ("turquoise 表型关联跨队列复制（AUC = 0.969；该 AUC 为整模块 1,123 基因读数，"
          "反映模块整体作为免疫浸润含量代理的判别力，不等同于 IFN-I 通路本身的判别力）；")
R5_NEW = "的机制解释（其中 IFN 成分由签名内 ISG 组分承担、髓系成分由 turquoise 模块承担；详见 4.3）。"

EDITS = [
    ("P1_主论文_JTM_压缩稿_v19.24.md", "① turquoise 标签",
     "turquoise（IFN-髓系）模块核心 hub",
     "turquoise（固有免疫/髓系炎症）模块核心 hub"),
    ("P1_主论文_JTM_压缩稿_v19.24.md", "② usCD163 机制句",
     "usCD163 的无创监测价值因此获得机制解释：它读取的正是 turquoise 模块（LN 中相关最强、r = 0.873）的活动度。",
     R2_NEW),
    ("P1_主论文_JTM_压缩稿_v19.24.md", "④ 表 3-6 模块级限定",
     "turquoise 表型关联跨队列复制（AUC = 0.969）；", R4_NEW),
    ("P1_主论文_JTM_压缩稿_v19.24.md", "⑤ 活性代理括注",
     "的机制解释（详见 4.3）。", R5_NEW),

    ("P1_主论文_JTM_投稿初稿9.24.md", "① turquoise 标签",
     "turquoise（IFN-髓系）模块核心 hub",
     "turquoise（固有免疫/髓系炎症）模块核心 hub"),
    ("P1_主论文_JTM_投稿初稿9.24.md", "② usCD163 机制句",
     "usCD163 的无创监测价值因此获得了机制解释——它读取的是 turquoise 模块（LN 中相关最强、r = 0.873 的模块）的活动度。",
     R2P_NEW),
    ("P1_主论文_JTM_投稿初稿9.24.md", "④ 表 3-6 模块级限定",
     "turquoise 表型关联跨队列复制（AUC = 0.969）；", R4_NEW),
    ("P1_主论文_JTM_投稿初稿9.24.md", "⑤ 活性代理括注",
     "的机制解释（详见 4.3）。", R5_NEW),

    ("P1_主论文_太奶通俗版.md", "③ 通俗版重命名",
     "（跟病最贴身的免疫-干扰素圈）",
     "（跟病最贴身的“免疫闹事圈”——管的是认错人那套固有免疫）"),
]

def cn(s):
    return sum(1 for ch in s if "\u4e00" <= ch <= "\u9fff")

# ---- 第一遍：只校验命中数，不改任何文件 ----
texts = {}
cnt_ok = True
print("=" * 100)
print("第一遍：命中数校验（每处必须恰好 1 次）")
print("=" * 100)
for fn in sorted(set(e[0] for e in EDITS)):
    p = os.path.join(SRC, fn)
    texts[fn] = open(p, "rb").read().decode("utf-8")   # 二进制读：保留原始换行符
for fn, tag, old, new in EDITS:
    n = texts[fn].count(old)
    mark = "OK " if n == 1 else "FAIL"
    if n != 1:
        cnt_ok = False
    print(f"  {mark} {fn[:22]:24s} {tag:20s} 命中 {n} 次")
if not cnt_ok:
    print("\n!! 存在命中数 != 1 的替换，整体中止，未写盘。")
    sys.exit(1)

# ---- 第二遍：备份 + 替换 + 写盘 ----
print("\n" + "=" * 100)
print("第二遍：备份并写盘")
print("=" * 100)
for fn in sorted(set(e[0] for e in EDITS)):
    p = os.path.join(SRC, fn)
    shutil.copyfile(p, os.path.join(BK, fn))
    before = texts[fn]
    after = before
    for f2, tag, old, new in EDITS:
        if f2 == fn:
            after = after.replace(old, new, 1)
    open(p, "wb").write(after.encode("utf-8"))   # 二进制写：换行符原样保留，未替换处零改动
    print(f"  {fn}")
    print(f"     {len(before.encode('utf-8')):>7} B -> {len(after.encode('utf-8')):>7} B   "
          f"中文字 {cn(before)} -> {cn(after)}  (Δ{cn(after)-cn(before):+d})")

print("\n" + "=" * 100)
print("第三遍：落地复核（原句应消失、新句应出现）")
print("=" * 100)
for fn, tag, old, new in EDITS:
    s = open(os.path.join(SRC, fn), encoding="utf-8").read()
    residual = s.count("turquoise（IFN-髓系）")
    print(f"  {fn[:22]:24s} {tag:20s} 旧串残留={s.count(old)}  新串={s.count(new)}")
print(f"\n  全稿残留 'turquoise（IFN-髓系）' 总数 = "
      f"{sum(open(os.path.join(SRC, f), encoding='utf-8').read().count('turquoise（IFN-髓系）') for f in set(e[0] for e in EDITS))}")
print(f"\n备份目录：{BK}")
print("DONE")
