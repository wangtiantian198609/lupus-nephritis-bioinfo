# -*- coding: utf-8 -*-
"""GSE32591 两版本差异基因 - 可靠版分类（alias表本地精确匹配，非模糊查询）
用法: python 08_gse32591_gene_diff2.py [数据目录] [用户LN.csv]
    数据目录默认 = 当前工作目录; 用户文件默认指向 F 盘课题目录
"""
import csv, json, os, ssl, sys, time, urllib.request, urllib.parse

BASE = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
USER_LN = (sys.argv[2] if len(sys.argv) > 2 else
           'F:/2026.8.16起博士课题返工/我下载用于验证/GSE32591_LN肾小球样本32_我下载用于验证.csv')

ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE

# 1. 我方基因 + Entrez ID（用未去重文件，再按符号唯一化）
entrez = {}
for r in csv.reader(open(os.path.join(BASE, 'GSE32591_GPL14663_46glom_expr.csv'), encoding='utf-8-sig')):
    if r[0] in ('Entrez_ID', ''): continue
    sym = r[1].strip()
    if sym and sym not in entrez:
        entrez[sym] = r[0].strip()
ours = set(entrez)
print('我方符号:', len(ours))

# 2. POST /v3/gene 批量拉 symbol+alias
ids = list(entrez.values())
sym_by_id, alias_by_id = {}, {}
for i in range(0, len(ids), 1000):
    batch = ids[i:i+1000]
    body = urllib.parse.urlencode({'ids': ','.join(batch), 'fields': 'symbol,alias'}).encode()
    req = urllib.request.Request('https://mygene.info/v3/gene', data=body,
                                 headers={'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=60, context=ctx) as r:
        for g in json.loads(r.read().decode()):
            gid = str(g['_id'])
            sym_by_id[gid] = g.get('symbol', '')
            a = g.get('alias', [])
            alias_by_id[gid] = set(a) if isinstance(a, list) else ({a} if a else set())
    print('  批', i // 1000 + 1, '完成', flush=True)
    time.sleep(0.4)

# alias符号 -> 现行符号（限我方基因）
alias_to_sym = {}
for gid, al in alias_by_id.items():
    s = sym_by_id.get(gid)
    if not s or s not in ours: continue
    for a in al:
        if a and a != s:
            alias_to_sym[a] = s
print('本地alias表条目:', len(alias_to_sym))

# 3. 用户符号（排除表头"Gene Symbol"）
user = set()
for r in csv.reader(open(USER_LN, encoding='utf-8-sig')):
    if r and r[0].strip() and r[0].strip() != 'Gene Symbol':
        user.add(r[0].strip())
print('用户基因:', len(user))
user_only = sorted(user - ours)
ours_only = sorted(ours - user)
print('交集:', len(user & ours), ' 仅用户:', len(user_only), ' 仅我方:', len(ours_only))

# 4. 分类
rows, alias_hit = [], {}
for s in user_only:
    t = alias_to_sym.get(s)
    if t:
        alias_hit[s] = t
        rows.append((s, '新旧名差异(同一基因)', t, '我方文件用现行HGNC符号'))
    elif s.startswith(('LOC', 'FLJ', 'KIAA', 'RP11', 'RP1-', 'MGC', 'BC0')):
        rows.append((s, '未注释克隆ID', '', '无现行HGNC对应'))
    else:
        rows.append((s, '原版CDF注释特有基因', '', '现行/历史符号，但不在我方Brainarray 12,020基因集'))

targets = set(alias_hit.values())
ours_rows, true_only = [], []
for t in ours_only:
    if t in targets:
        ours_rows.append((t, '新旧名差异(同一基因)', '', '用户文件中以其旧名出现: ' + ','.join(k for k, v in alias_hit.items() if v == t)))
    else:
        true_only.append(t)
        ours_rows.append((t, 'Brainarray基因集特有', '', '原版CDF注释未覆盖或符号版本不同'))

n_alias = len(alias_hit); n_clone = sum(1 for r in rows if r[1].startswith('未注释'))
n_user_uniq = len(rows) - n_alias
print()
print('仅用户%d分类: 新旧名差异%d | 克隆ID%d | 原版CDF特有%d' % (len(user_only), n_alias, n_clone, n_user_uniq - n_clone))
print('仅我方%d: 其中用户旧名的新符号%d | 真正仅我方%d' % (len(ours_only), len(ours_only) - len(true_only), len(true_only)))

with open(os.path.join(BASE, 'GSE32591差异基因清单_仅用户版本.csv'), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['基因符号(仅用户版)', '分类', '对应我方现行符号', '说明']); w.writerows(rows)
with open(os.path.join(BASE, 'GSE32591差异基因清单_仅我方版本.csv'), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['基因符号(仅我方版)', '分类', '说明1', '说明2']); w.writerows(ours_rows)
print('完成')
