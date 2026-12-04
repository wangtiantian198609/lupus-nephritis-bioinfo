# -*- coding: utf-8 -*-
"""GSE32591 用户版本(13,039) vs 我方版本(11,920) 差异基因清单与分类
用法: python 07_gse32591_gene_diff.py [数据目录] [用户LN.csv] [用户正常.csv]
    数据目录默认 = 当前工作目录; 用户文件默认指向 F 盘课题目录
"""
import csv, json, os, ssl, sys, time, urllib.request, urllib.parse

BASE = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
U_DIR = 'F:/2026.8.16起博士课题返工/'
LN = sys.argv[2] if len(sys.argv) > 2 else (U_DIR + 'GSE32591_LN肾小球样本32_我下载用于验证.csv')
NL = sys.argv[3] if len(sys.argv) > 3 else (U_DIR + 'GSE32591_正常肾小球样本14_我下载用于验证.csv')
OURS = os.path.join(BASE, 'GSE32591_GPL14663_46glom_expr_dedup.csv')

def syms(path, col=0):
    s = []
    for r in csv.reader(open(path, encoding='utf-8-sig')):
        if r and r[col].strip() and r[col] != 'Gene_Symbol':
            s.append(r[col].strip())
    return s

ln_s = syms(LN)
nl_s = syms(NL)
print('LN文件基因数:', len(ln_s), ' 正常文件基因数:', len(nl_s), ' 两文件基因清单完全一致:', ln_s == nl_s)
user = set(ln_s)

ours = set(syms(OURS, 0))
print('我方基因数:', len(ours))

user_only = sorted(user - ours)
ours_only = sorted(ours - user)
inter = user & ours
print('交集:', len(inter), ' 仅用户:', len(user_only), ' 仅我方:', len(ours_only))

# 已验证的新旧名映射（来自之前GPL11670用户文件修正，同一下载管线）
fix = {}
for r in csv.reader(open(os.path.join(BASE, '基因名修正对照表_用户文件.csv'), encoding='utf-8-sig')):
    if r[0] in ('原符号', ''): continue
    fix[r[0]] = r[1]

# mygene 在线解析（querymany优先，失败则逐个query）
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
def querymany_batch(qs):
    body = urllib.parse.urlencode({'q': ','.join(qs), 'scopes': 'symbol,alias',
                                   'fields': 'symbol', 'species': 'human'}).encode()
    req = urllib.request.Request('https://mygene.info/v3/querymany', data=body,
                                 headers={'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=60, context=ctx) as r:
        return json.loads(r.read().decode())

online = {}
todo = [s for s in user_only if s not in fix]
print('需在线解析:', len(todo))
# 先试querymany分批
try:
    for i in range(0, len(todo), 500):
        batch = todo[i:i+500]
        for hit in querymany_batch(batch):
            if hit.get('hit', {}).get('_id') is not None or (hit.get('hits') and hit['hits'][0].get('symbol')):
                pass
        # querymany返回结构: [{query, notfound} 或 {query, _id, symbol}]
        # 重新解析
        break
    # 统一按正确结构处理
    for i in range(0, len(todo), 500):
        batch = todo[i:i+500]
        raw = querymany_batch(batch)
        for hit in raw:
            q = hit.get('query')
            if hit.get('notfound'):
                online[q] = None
            else:
                online[q] = hit.get('symbol')
        print('  querymany批次', i // 500 + 1, '完成')
        time.sleep(0.4)
    print('querymany成功, 共解析', len(online))
except Exception as e:
    print('querymany失败:', e, ' 改用逐个query')
    online = {}
    for k, s in enumerate(todo):
        try:
            url = 'https://mygene.info/v3/query?' + urllib.parse.urlencode(
                {'q': s, 'fields': 'symbol', 'species': 'human'})
            req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
            with urllib.request.urlopen(req, timeout=15, context=ctx) as r:
                d = json.loads(r.read().decode())
            hits = d.get('hits', [])
            online[s] = hits[0]['symbol'] if hits else None
        except Exception as e2:
            online[s] = 'ERR'
        if (k + 1) % 150 == 0: print('  进度', k + 1, '/', len(todo), flush=True)
        time.sleep(0.12)

# 分类
rows = []          # (符号, 分类, 对应我方符号, 说明)
alias_hits = 0     # 旧名 -> 我方有现行符号
alias_not_in_ours = 0  # 旧名 -> 现行符号但不在Brainarray 12,020集
no_match = 0
for s in user_only:
    new = fix.get(s) or online.get(s)
    if new in (None, '', 'ERR'):
        no_match += 1
        rows.append((s, '原版CDF特有(无HGNC现行对应或克隆ID)', '', '原版Affy CDF注释特有符号/未注释'))
    elif new in ours:
        alias_hits += 1
        rows.append((s, '新旧名差异(同一基因)', new, '我方文件用现行HGNC符号'))
    else:
        alias_not_in_ours += 1
        rows.append((s, '别名映射到集外基因', new, '现行符号不在我方Brainarray 12,020基因集'))

# 我方独有: 标注是否为用户旧名的新符号
new_of_alias = {r[2] for r in rows if r[1] == '新旧名差异(同一基因)'}
ours_rows = []
true_ours_only = 0
for s in ours_only:
    if s in new_of_alias:
        ours_rows.append((s, '新旧名差异(同一基因)', '', '用户文件中以其旧名出现'))
    else:
        true_ours_only += 1
        ours_rows.append((s, 'Brainarray基因集特有', '', '原版CDF注释未覆盖/符号版本差异'))

print()
print('=== 仅用户版(1,228)分类 ===')
print('新旧名差异(映射进我方11,920):', alias_hits)
print('别名现行符号不在Brainarray集:', alias_not_in_ours)
print('无对应(克隆ID/特有符号):', no_match)
print('=== 仅我方版(109) ===')
print('其中是用户旧名的新符号:', len(ours_only) - true_ours_only)
print('真正仅我方:', true_ours_only)

with open(os.path.join(BASE, 'GSE32591差异基因清单_仅用户版本1228.csv'), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['基因符号(用户版)', '分类', '对应我方现行符号', '说明']); w.writerows(rows)
with open(os.path.join(BASE, 'GSE32591差异基因清单_仅我方版本109.csv'), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.writer(f); w.writerow(['基因符号(我方版)', '分类', '说明1', '说明2']); w.writerows(ours_rows)

# 真实基因内容差异
real_user_only = alias_not_in_ours + no_match
print()
print('真实基因内容差异: 仅用户', real_user_only, ' 仅我方', true_ours_only)
json.dump({'user_only': user_only, 'ours_only': ours_only, 'online': online,
           'alias_hits': alias_hits, 'alias_not_in_ours': alias_not_in_ours,
           'no_match': no_match, 'true_ours_only': true_ours_only},
          open(os.path.join(BASE, 'gse32591_diff_result.json'), 'w', encoding='utf-8'), ensure_ascii=False)
print('完成')
