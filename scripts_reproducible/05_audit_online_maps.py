# -*- coding: utf-8 -*-
"""对在线解析的189个映射做反向校验：新符号的官方alias列表必须包含原符号
用法: python 05_audit_online_maps.py [数据目录]  (默认当前目录)"""
import json, os, ssl, sys, time, urllib.request, urllib.parse

BASE = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
ctx = ssl.create_default_context(); ctx.check_hostname=False; ctx.verify_mode=ssl.CERT_NONE

res = json.load(open(os.path.join(BASE, "user_file_symbol_resolution.json"), encoding="utf-8"))
online = res["resolved_online"]

def get(q):
    url = "https://mygene.info/v3/query?" + urllib.parse.urlencode(
        {"q": q, "fields": "symbol,alias", "species": "human"})
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=20, context=ctx) as r:
        return json.loads(r.read().decode())

confirmed, rejected = {}, {}
for i, (old, new) in enumerate(online.items()):
    ok = False
    try:
        r = get('symbol:"%s"' % new)
        hits = r.get("hits", [])
        if hits:
            aliases = hits[0].get("alias", [])
            if isinstance(aliases, str): aliases = [aliases]
            if old in aliases or old == new:
                ok = True
            # 旧符号可能带连字符变体等,做宽松大小写匹配
            elif old.upper().replace("-", "") in {a.upper().replace("-", "") for a in aliases}:
                ok = True
    except Exception as e:
        print("err", old, e)
    if ok:
        confirmed[old] = new
    else:
        rejected[old] = new
    time.sleep(0.12)
    if (i + 1) % 40 == 0:
        print("progress", i + 1, "/", len(online), flush=True)

print("确认:", len(confirmed), "否决:", len(rejected))
print("否决清单:", json.dumps(rejected, ensure_ascii=False))
json.dump(confirmed, open(os.path.join(BASE, "online_confirmed.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
