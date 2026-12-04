# -*- coding: utf-8 -*-
"""GSE127797: extract 41 glomerulus LN samples, map Entrez probes -> HGNC symbols.
用法: python 03_extract_gse127797_glom.py [数据目录]  (默认当前目录)"""
import csv, gzip, json, os, ssl, sys, time, urllib.request, urllib.parse

BASE = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
SRC = os.path.join(BASE, "geo_check", "GSE127797_series_matrix.txt")

# ---------- 1. parse series matrix ----------
samples, titles, gsm_ids = [], [], []
table_rows = []
in_table = False
with open(SRC, encoding='utf-8') as f:
    for line in f:
        line = line.rstrip("\n")
        if line.startswith("!Sample_geo_accession"):
            gsm_ids = [x.strip('"') for x in line.split("\t")[1:]]
        elif line.startswith("!Sample_title"):
            titles = [x.strip('"') for x in line.split("\t")[1:]]
        elif line.startswith("!series_matrix_table_begin"):
            in_table = True
            header = None
        elif line.startswith("!series_matrix_table_end"):
            in_table = False
        elif in_table:
            parts = line.split("\t")
            if header is None:
                header = parts  # ID_REF + GSM...
            else:
                table_rows.append(parts)

assert len(gsm_ids) == len(titles) == len(header) - 1, (len(gsm_ids), len(titles), len(header))
print("samples in matrix:", len(gsm_ids), " probe rows:", len(table_rows))

# keep only glomerulus samples
keep_idx = [i for i, t in enumerate(titles) if "glomerul" in t.lower()]
keep_gsm = [gsm_ids[i] for i in keep_idx]
print("glomerulus samples:", len(keep_idx))

# sample labels: Glom_P01..P41 derived from patient number in title
labels = []
for i in keep_idx:
    t = titles[i]
    num = "".join(c for c in t.split(",")[0] if c.isdigit())
    labels.append("Glom_P%02d" % int(num))
print("labels:", labels[0], "...", labels[-1])

# extract sub-matrix
probes, mat = [], []
for r in table_rows:
    pid = r[0].strip('"')
    # Brainarray entrezg: "<entrez>_at"
    if not pid.endswith("_at"):
        continue
    probes.append(pid[:-3])
    mat.append([r[1 + i].strip('"') for i in keep_idx])
print("entrez probes:", len(probes))

# ---------- 2. entrez -> symbol via mygene /v3/gene ----------
ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE

cache_path = os.path.join(BASE, "gse127797_entrez2symbol.json")
try:
    m = json.load(open(cache_path, encoding="utf-8"))
    print("loaded cache:", len(m))
except Exception:
    m = {}

todo = [p for p in probes if p not in m]
print("to fetch:", len(todo))
BATCH = 1000
for bi in range(0, len(todo), BATCH):
    chunk = todo[bi:bi + BATCH]
    body = urllib.parse.urlencode({"ids": ",".join(chunk), "fields": "symbol,name"}).encode()
    req = urllib.request.Request("https://mygene.info/v3/gene", data=body,
                                 headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=60, context=ctx) as resp:
                data = json.loads(resp.read().decode())
            break
        except Exception as e:
            print("batch %d attempt %d err %s" % (bi, attempt, e)); time.sleep(2)
    else:
        continue
    for g in data:
        if g.get("notfound") or "_id" not in g:
            continue
        m[g["_id"]] = [g.get("symbol", ""), g.get("name", "")]
    print("  fetched %d/%d" % (min(bi + BATCH, len(todo)), len(todo)), flush=True)
    time.sleep(0.4)

json.dump(m, open(cache_path, "w", encoding="utf-8"), ensure_ascii=False)

# ---------- 3. write outputs ----------
n_sym = sum(1 for p in probes if p in m and m[p][0])
print("probes with symbol:", n_sym)

out_raw = os.path.join(BASE, "GSE127797_GPL24299_41LNglom_expr.csv")
with open(out_raw, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["Entrez_ID", "Gene_Symbol", "Gene_Name"] + ["%s(%s)" % (lab, g) for lab, g in zip(labels, keep_gsm)])
    agg = {}
    for p, row in zip(probes, mat):
        sym, name = m.get(p, ["", ""])
        if not sym:
            continue
        w.writerow([p, sym, name] + row)
        agg.setdefault(sym, []).append([float(x) for x in row])

sym2name = {}
for p in probes:
    sym, name = m.get(p, ["", ""])
    if sym and sym not in sym2name:
        sym2name[sym] = name

out_dedup = os.path.join(BASE, "GSE127797_GPL24299_41LNglom_expr_dedup.csv")
with open(out_dedup, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["Gene_Symbol", "Gene_Name"] + ["%s(%s)" % (lab, g) for lab, g in zip(labels, keep_gsm)])
    n_dup = 0
    for sym, rows in agg.items():
        if len(rows) > 1:
            n_dup += 1
            mean = ["%.6f" % (sum(col) / len(col)) for col in zip(*rows)]
        else:
            mean = ["%.6f" % v for v in rows[0]]
        w.writerow([sym, sym2name[sym]] + mean)
print("unique symbols:", len(agg), " merged dup groups:", n_dup)
print("OK")
