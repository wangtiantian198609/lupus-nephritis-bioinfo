# -*- coding: utf-8 -*-
"""
00b_gpl14663_entrez2symbol.py
============================================================
可复现流水线 · 平台映射表生成（打破 01/02 循环依赖）
============================================================
GPL14663 (Brainarray ENTREZG custom CDF) 平台的探针即 Entrez ID。
本脚本用 mygene.info 批量查询 Entrez -> (Gene_Symbol, Gene_Name)，
生成统一的映射文件 GPL14663_entrez2symbol.csv，供 01 / 02 两个
提取脚本共同使用，避免二者互引对方输出造成的循环依赖。

用法：
    python 00b_gpl14663_entrez2symbol.py [数据目录]
    数据目录默认 = 当前工作目录
    输入：数据目录/geo_check/GSE32591_matrix.txt（仅用于取全部 Entrez ID）
    输出：数据目录/GPL14663_entrez2symbol.csv
          数据目录/gpl14663_entrez2symbol.json（在线查询缓存，可离线复用）

说明：
    - 首次运行需要网络（mygene.info）；已生成 json 缓存后再次运行不联网。
    - GSE32591 与 GSE37463(GPL14663) 同平台，探针集合一致（Brainarray 同版本 CDF）。
"""
import csv
import json
import os
import ssl
import sys
import time
import urllib.parse
import urllib.request

BASE = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
SRC_MATRIX = os.path.join(BASE, "geo_check", "GSE32591_matrix.txt")
OUT_CSV = os.path.join(BASE, "GPL14663_entrez2symbol.csv")
CACHE = os.path.join(BASE, "gpl14663_entrez2symbol.json")

# 可选种子：课题目录已有的完整映射产物（含 Entrez_ID/Gene_Symbol/Gene_Name 三列）。
# 存在时优先复用（与论文结果完全一致，无需联网）；否则回退 mygene 在线查询。
SEED_CANDIDATES = [
    "GSE37463_GPL14663_9normal_glom_expr.csv",
    "GSE32591_GPL14663_46glom_expr.csv",
]

ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE


def load_seed():
    """从已有产物提取 Entrez -> (Symbol, Name)，返回 dict 或 None。"""
    for name in SEED_CANDIDATES:
        p = os.path.join(BASE, name)
        if not os.path.exists(p):
            continue
        m = {}
        with open(p, encoding="utf-8-sig") as f:
            for r in csv.reader(f):
                if len(r) >= 3 and r[0].strip().isdigit():
                    m[r[0].strip()] = (r[1].strip(), r[2].strip())
        if m:
            print("复用种子映射: %s (%d 条)" % (name, len(m)))
            return m
    return None


def collect_entrez_ids():
    """从 series matrix 表体收集全部 Entrez ID（第一列，纯数字）。"""
    ids, in_table = [], False
    with open(SRC_MATRIX, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!series_matrix_table_end"):
                in_table = False
            elif in_table and line.startswith('"'):
                pid = line.split("\t")[0].strip('"')
                if pid.isdigit():
                    ids.append(pid)
    return sorted(set(ids))


def fetch_batch(ids):
    """POST /v3/gene 批量查询 -> {id: [symbol, name]}"""
    body = urllib.parse.urlencode(
        {"ids": ",".join(ids), "fields": "symbol,name"}).encode()
    req = urllib.request.Request(
        "https://mygene.info/v3/gene", data=body,
        headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=60, context=ctx) as resp:
        data = json.loads(resp.read().decode())
    out = {}
    for g in data:
        if g.get("notfound") or "_id" not in g:
            continue
        out[str(g["_id"])] = [g.get("symbol", ""), g.get("name", "")]
    return out


def main():
    if not os.path.exists(SRC_MATRIX):
        raise SystemExit("缺少输入: %s" % SRC_MATRIX)
    entrez_ids = collect_entrez_ids()
    print("GPL14663 平台 Entrez ID 数:", len(entrez_ids))

    # 优先复用种子映射（保证与论文结果一致）；否则 mygene 在线查询（带缓存）
    cache = load_seed()
    if cache is not None:
        json.dump(cache, open(CACHE, "w", encoding="utf-8"), ensure_ascii=False)
    else:
        cache = {}
        if os.path.exists(CACHE):
            try:
                cache = json.load(open(CACHE, encoding="utf-8"))
                print("加载缓存:", len(cache))
            except Exception as e:
                print("缓存损坏,忽略:", e)

        todo = [i for i in entrez_ids if i not in cache]
        print("待在线查询:", len(todo))
        if todo:
            BATCH = 1000
            for bi in range(0, len(todo), BATCH):
                chunk = todo[bi:bi + BATCH]
                for attempt in range(3):
                    try:
                        m = fetch_batch(chunk)
                        break
                    except Exception as e:
                        print("  批次 %d 第 %d 次失败: %s" % (bi // BATCH + 1, attempt + 1, e))
                        time.sleep(3)
                else:
                    print("  批次 %d 最终失败,跳过" % (bi // BATCH + 1))
                    continue
                cache.update(m)
                print("  完成 %d/%d" % (min(bi + BATCH, len(todo)), len(todo)), flush=True)
                time.sleep(0.4)
            json.dump(cache, open(CACHE, "w", encoding="utf-8"), ensure_ascii=False)

    # 写出映射表（含查询失败的 ID 也保留, Symbol 为空, 供下游决定取舍）
    with open(OUT_CSV, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["Entrez_ID", "Gene_Symbol", "Gene_Name"])
        n_sym = 0
        for i in entrez_ids:
            sym, name = cache.get(i, ["", ""])
            if sym:
                n_sym += 1
            w.writerow([i, sym, name])
    print("写出: %s (有Symbol %d 个)" % (OUT_CSV, n_sym))
    print("完成")


if __name__ == "__main__":
    main()
