## 61c_fetch_ln_sc_candidates.py
## 拉取候选数据集 SOFT（优先 ftp 主机，避开被限流的 www），并抽取样本级关键字段
import urllib.request, gzip, io, os, re, time, json, sys

UA = {"User-Agent": "Mozilla/5.0 (academic research)"}
CACHE = "geo_soft_cache"
os.makedirs(CACHE, exist_ok=True)

def fetch(url, timeout=180, tries=3):
    last = None
    for t in range(tries):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout).read()
        except Exception as e:
            last = e
            time.sleep(2.5 * (t + 1))
    raise last

def soft_for(gse):
    fp = os.path.join(CACHE, gse + ".soft.txt")
    if os.path.exists(fp) and os.path.getsize(fp) > 2000:
        return open(fp, encoding="utf-8", errors="replace").read()
    pre = gse[:-3] + "nnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pre}/{gse}/soft/{gse}_family.soft.gz"
    raw = fetch(url)
    txt = gzip.decompress(raw).decode("utf-8", "replace")
    open(fp, "w", encoding="utf-8").write(txt)
    return txt

def field(txt, key, n=1):
    m = re.findall(rf"^!{key} = (.*)$", txt, re.M)
    return m[:n] if n > 1 else (m[0] if m else "")

CAND = ["GSE317012", "GSE286186", "GSE271188", "GSE286184",
        "GSE311014", "GSE239576", "GSE202109", "GSE282344"]

out = {}
for gse in CAND:
    print("=" * 112)
    try:
        t = soft_for(gse)
    except Exception as e:
        print(gse, "FETCH FAIL", repr(e)); continue
    ngsm = len(re.findall(r"^\^SAMPLE = GSM", t, re.M))
    org = sorted(set(field(t, "Series_platform_organism", 5) or []))
    if not org:
        org = sorted(set(re.findall(r"^!Sample_organism_ch1 = (.*)$", t, re.M)))
    gpl = sorted(set(re.findall(r"^!Series_platform_id = (GPL\d+)", t, re.M)))
    gpls = sorted(set(re.findall(r"^!Platform_title = (.*)$", t, re.M)))
    print(f'{gse} | GSMs={ngsm} | organism={org} | GPL={gpl}')
    if gpls: print("   platform:", "; ".join(g[:80] for g in gpls))
    print("   T:", field(t, "Series_title")[:200])
    print("   D:", field(t, "Series_overall_design")[:420])
    if field(t, "Series_summary"):
        print("   S:", field(t, "Series_summary")[:600])
    supp = re.findall(r"^!Series_supplementary_file = (.*)$", t, re.M)
    if supp:
        print("   suppl:", "; ".join(s.split("/")[-1] for s in supp[:6]))
    # 样本级
    chars = re.findall(r"^!Sample_characteristics_ch1 = (.*)$", t, re.M)
    titles = [x for x in re.findall(r"^!Sample_title = (.*)$", t, re.M)]
    print(f"   [sample titles] n={len(titles)}")
    for x in titles[:22]: print("      -", x[:120])
    print(f"   [characteristics] n={len(chars)}")
    for x in chars[:18]: print("      *", x[:150])
    out[gse] = {"gsm": ngsm, "org": org, "gpl": gpl,
                "title": field(t, "Series_title"),
                "design": field(t, "Series_overall_design"),
                "summary": field(t, "Series_summary"),
                "suppl": supp,
                "sample_titles": titles, "chars": chars}
    time.sleep(1.2)

json.dump(out, open("61c_ln_sc_candidates.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("\nsaved 61c_ln_sc_candidates.json")
