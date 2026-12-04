## scan_turquoise_ifn.py —— 机检 P1 稿件中"以模块读数代表 IFN 强度"的句子
import os, re

BASE = r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59\P1_SCI_投稿_JTM"
FILES = [
    ("压缩稿 v19.24", os.path.join(BASE, "P1_主论文_JTM_压缩稿_v19.24.md")),
    ("投稿初稿 9.24", os.path.join(BASE, "P1_主论文_JTM_投稿初稿9.24.md")),
    ("太奶通俗版",   os.path.join(BASE, "P1_主论文_太奶通俗版.md")),
]
MOD = ["turquoise", "Turquoise", "青绿", "绿松石"]
IFN = ["干扰素", "IFN", "ISG", "ISGF3", "I 型"]
SPLIT = re.compile(r"(?<=[。；！？])")

for name, path in FILES:
    if not os.path.exists(path):
        print("MISSING:", path); continue
    lines = open(path, encoding="utf-8").read().split("\n")
    print("=" * 110)
    print("### %s   (%d 行)" % (name, len(lines)))
    print("=" * 110)
    n_hit = 0
    for i, ln in enumerate(lines, 1):
        if not any(k in ln for k in MOD):
            continue
        for s in SPLIT.split(ln):
            s = s.strip()
            if not s or not any(k in s for k in MOD):
                continue
            n_hit += 1
            flag = "[同句含IFN]" if any(k in s for k in IFN) else ""
            print("L%-4d %s %s" % (i, flag, s))
    print("--- 命中 %d 句 ---\n" % n_hit)
