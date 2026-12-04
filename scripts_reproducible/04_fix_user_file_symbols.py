# -*- coding: utf-8 -*-
"""
处理用户自下载的 GSE37463 GPL11670 18正常肾小球文件：
1. 修正旧HGNC别名（971个，来自前期已验证映射）
2. 修正Excel日期损坏符号（7个）
3. 在线解析其余废弃符号（mygene /v3/query）
4. 无法解析的（LOC/RP/FLJ克隆等）删除
5. 同名基因取均值去重

用法：
    python 04_fix_user_file_symbols.py [数据目录] [用户文件.csv]
    数据目录默认 = 当前工作目录
    用户文件默认 = F:/2026.8.16起博士课题返工/GSE37463-GPL11670-正常肾小球样本18_我下载，用于验证正确性.csv
"""
import csv, json, os, ssl, sys, time, urllib.request, urllib.parse

BASE = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
USER_CSV = (sys.argv[2] if len(sys.argv) > 2 else
            r"F:/2026.8.16起博士课题返工/GSE37463-GPL11670-正常肾小球样本18_我下载，用于验证正确性.csv")
OUT_EXPR = os.path.join(BASE, "GSE37463_GPL11670_用户文件_基因名修正去重.csv")
OUT_MAP = os.path.join(BASE, "基因名修正对照表_用户文件.csv")

ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE

# ---------- 1. 读取用户文件 ----------
rows = []
with open(USER_CSV, encoding="utf-8-sig") as f:
    reader = csv.reader(f)
    header = [h.strip() for h in next(reader)]
    for r in reader:
        if r and r[0].strip():
            rows.append([r[0].strip()] + [float(x) for x in r[1:]])
print("用户文件行数:", len(rows), "列数:", len(header) - 1)

# ---------- 2. 已验证的971个别名映射 ----------
with open(os.path.join(BASE, "gene_diff_user_vs_ours.json"), encoding="utf-8") as f:
    diff = json.load(f)
alias_map = dict(diff["resolved_aliases"])   # 旧名 -> 当前名

# ---------- 3. Excel日期损坏修复 ----------
excel_fix = {
    "1-Dec": "BHLHE40",   # 旧名 DEC1
    "2-Mar": "MARCHF2",   # 旧名 MARCH2
    "3-Mar": "MARCHF3",   # 旧名 MARCH3
    "5-Mar": "MARCHF5",   # 旧名 MARCH5
    "6-Mar": "MARCHF6",   # 旧名 MARCH6
    "7-Mar": "MARCHF7",   # 旧名 MARCH7
    "15-Sep": "SELENOF",  # 旧名 SEP15
}
alias_map.update(excel_fix)

# ---------- 4. mygene在线解析剩余未匹配符号 ----------
unresolved = [s for s in diff["unmatched_user_only"] if s not in alias_map]
unresolved = sorted(set(unresolved))
print("待在线解析符号数:", len(unresolved))

def mygene_query(q):
    url = "https://mygene.info/v3/query?" + urllib.parse.urlencode(
        {"q": q, "fields": "symbol,name,taxid", "species": "human"})
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=20, context=ctx) as resp:
        return json.loads(resp.read().decode())

resolved_online, already_valid, dropped = {}, {}, []
for i, sym in enumerate(unresolved):
    new_sym = None
    try:
        # 先试精确symbol匹配（说明本身就是现行符号）
        r1 = mygene_query('symbol:"%s"' % sym)
        if r1.get("total", 0) >= 1:
            new_sym = sym  # 现行有效符号，保留原名
            already_valid[sym] = r1["hits"][0].get("symbol", sym)
        else:
            # 再试模糊查询（作为旧别名）
            r2 = mygene_query(sym)
            hits = r2.get("hits", [])
            if hits:
                h = hits[0]
                if h.get("taxid") == 9606 and h.get("symbol"):
                    new_sym = h["symbol"]
                    resolved_online[sym] = new_sym
    except Exception as e:
        print("  查询失败", sym, e)
    if new_sym is None:
        dropped.append(sym)
    time.sleep(0.15)
    if (i + 1) % 50 == 0:
        print("  进度 %d/%d" % (i + 1, len(unresolved)))

alias_map.update(resolved_online)
print("在线解析成功(旧名->新名):", len(resolved_online))
print("本身即现行符号(保留):", len(already_valid))
print("无法解析(删除):", len(dropped), dropped[:20])

# ---------- 5. 应用映射 ----------
final_rows = []
rename_log = []
for r in rows:
    old = r[0]
    new = alias_map.get(old, old)
    if old != new:
        rename_log.append((old, new, "旧名/别名修正"))
    if old in dropped:
        rename_log.append((old, "", "废弃克隆无法解析,删除"))
        continue
    final_rows.append([new] + r[1:])

# ---------- 6. 同名取均值去重 ----------
from collections import defaultdict
groups = defaultdict(list)
for r in final_rows:
    groups[r[0]].append(r[1:])
dedup = []
for sym, vecs in groups.items():
    n = len(vecs)
    if n == 1:
        dedup.append([sym] + vecs[0])
    else:
        m = [sum(col) / n for col in zip(*vecs)]
        dedup.append([sym] + m)
        rename_log.append(("%s x%d" % (sym, n), sym, "重复基因取均值"))
dedup.sort(key=lambda x: x[0])
print("去重后基因数:", len(dedup), "合并组数:", sum(1 for v in groups.values() if len(v) > 1))

# ---------- 7. 输出 ----------
with open(OUT_EXPR, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["Gene_Symbol"] + header[1:])
    w.writerows(dedup)

with open(OUT_MAP, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["原符号", "处理后符号", "处理方式"])
    w.writerows(rename_log)

json.dump({"resolved_online": resolved_online,
           "already_valid": already_valid,
           "dropped": dropped},
          open(os.path.join(BASE, "user_file_symbol_resolution.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("完成:", OUT_EXPR)
print("完成:", OUT_MAP)
