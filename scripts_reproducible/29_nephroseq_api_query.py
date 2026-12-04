#!/usr/bin/env python3
"""Query NephroSeq V5 REST API for 10 genes (5 signature + 5 Hub).
Extract GFR, WHO LN Class, Serum Creatinine, Proteinuria, and Disease vs Control analyses.
"""
import urllib.request
import ssl
import json
import time
import csv
import os

# Disable SSL verification for NephroSeq
ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE

# Our 10 genes
GENES = [
    # 5 signature genes
    {"symbol": "IFI44",  "entrez": 10937, "type": "signature"},
    {"symbol": "ISG20",  "entrez": 9636,  "type": "signature"},
    {"symbol": "GATA3",  "entrez": 2625,  "type": "signature"},
    {"symbol": "PARP12", "entrez": 64761, "type": "signature"},
    {"symbol": "TGFBI",  "entrez": 7076,  "type": "signature"},
    # 5 Hub genes
    {"symbol": "PTPRC",  "entrez": 5788,  "type": "hub"},
    {"symbol": "TYROBP", "entrez": 7305,  "type": "hub"},
    {"symbol": "TLR2",   "entrez": 1326,  "type": "hub"},
    {"symbol": "CSF1R",  "entrez": 1436,  "type": "hub"},
    {"symbol": "CXCL10", "entrez": 3687,  "type": "hub"},
]

# Keywords for relevant analysis types
RELEVANT_KEYWORDS = [
    "GFR", "WHO Lupus Nephritis", "Serum Creatinine", "Proteinuria",
    "ACR", "BUN", "Disease vs. Control", "Schena Grade",
    "Mesangial Hypercellularity", "Segmental Glomerulosclerosis",
    "Interstitial Fibrosis"
]

# Lupus-relevant dataset names
LUPUS_DATASETS = [
    "Berthier Lupus", "Peterson Lupus", "ERCB Lupus"
]

API_BASE = "https://nephroseq.org/api"

def query_gene_analyses(gene_id, thresholds=None):
    """Query NephroSeq API for all analyses of a gene."""
    if thresholds is None:
        thresholds = {"foldChange": 0, "pValue": 1, "rValue": 0}
    
    ts = str(int(time.time() * 1000))
    url = f"{API_BASE}/analysis/gene/{gene_id}/requestId/{ts}"
    
    body = json.dumps(thresholds).encode('utf-8')
    req = urllib.request.Request(
        url,
        data=body,
        headers={
            'User-Agent': 'Mozilla/5.0',
            'Accept': 'application/json',
            'Content-Type': 'application/json'
        },
        method='POST'
    )
    
    try:
        resp = urllib.request.urlopen(req, timeout=60, context=ctx)
        data = json.loads(resp.read().decode('utf-8'))
        return data
    except Exception as e:
        print(f"  Error querying gene {gene_id}: {e}")
        return None

def extract_relevant_analyses(data, gene_symbol, gene_type):
    """Extract relevant analyses from API response."""
    results = []
    
    analyses = data.get("analysisDisplayModels", [])
    if not analyses:
        return results
    
    for a in analyses:
        synopsis = a.get("analysisSynopsis", "")
        analysis_name = a.get("analysisName", "")
        dataset_name = ""
        dsm = a.get("datasetDisplayModel", {})
        if dsm:
            dataset_name = dsm.get("name", "")
        
        # Check if this analysis is relevant
        is_relevant = False
        matched_keyword = ""
        for kw in RELEVANT_KEYWORDS:
            if kw.lower() in synopsis.lower() or kw.lower() in analysis_name.lower():
                is_relevant = True
                matched_keyword = kw
                break
        
        # Also check if it's a lupus dataset
        is_lupus = any(ld.lower() in dataset_name.lower() for ld in LUPUS_DATASETS)
        
        # Include if relevant OR if lupus dataset
        if is_relevant or is_lupus:
            p_val = a.get("pValue")
            r_val = a.get("rValue")
            fc = a.get("foldChange")
            analysis_type = a.get("typeOfAnalysis", "")
            sample_count = a.get("analysisSampleCount", 0)
            dataset_sample_count = a.get("datasetSampleCount", 0)
            
            # Get comparison info from sample groups
            comparison = ""
            groups = a.get("sampleGroups", [])
            if groups:
                group_names = [g.get("groupName", "") for g in groups]
                comparison = " vs ".join(group_names)
            
            # Determine direction
            direction = ""
            if r_val is not None:
                if r_val > 0:
                    direction = "positive"
                elif r_val < 0:
                    direction = "negative"
            if fc is not None:
                if fc > 1:
                    direction = "up" if not direction else direction
                elif fc < 1 and fc > 0:
                    direction = "down" if not direction else direction
            
            # Significance
            sig = "ns"
            if p_val is not None and p_val < 0.05:
                sig = "*"
            if p_val is not None and p_val < 0.01:
                sig = "**"
            if p_val is not None and p_val < 0.001:
                sig = "***"
            
            results.append({
                "gene": gene_symbol,
                "gene_type": gene_type,
                "dataset": dataset_name,
                "analysis_synopsis": synopsis,
                "analysis_name": analysis_name,
                "analysis_type": analysis_type,
                "comparison": comparison,
                "pValue": p_val,
                "rValue": r_val,
                "foldChange": fc,
                "direction": direction,
                "significance": sig,
                "sample_count": sample_count,
                "dataset_sample_count": dataset_sample_count,
                "is_lupus_dataset": is_lupus,
                "matched_keyword": matched_keyword,
            })
    
    return results

def main():
    all_results = []
    gene_summaries = []
    
    for gene in GENES:
        print(f"\n=== Querying {gene['symbol']} (Entrez: {gene['entrez']}) ===")
        
        # First verify gene exists
        verify_url = f"{API_BASE}/gene/ids/{gene['entrez']}"
        try:
            req = urllib.request.Request(
                verify_url,
                headers={'User-Agent': 'Mozilla/5.0', 'Accept': 'application/json'}
            )
            resp = urllib.request.urlopen(req, timeout=30, context=ctx)
            gene_info = json.loads(resp.read().decode('utf-8'))
            if gene_info:
                print(f"  Gene confirmed: {gene_info[0].get('symbol', '?')} (id={gene_info[0].get('id', '?')})")
            else:
                print(f"  Gene NOT found in NephroSeq!")
                gene_summaries.append({"gene": gene['symbol'], "entrez": gene['entrez'], "status": "not_found", "total_analyses": 0, "relevant_analyses": 0, "lupus_analyses": 0})
                continue
        except Exception as e:
            print(f"  Gene verification error: {e}")
        
        time.sleep(1)
        
        # Query all analyses
        data = query_gene_analyses(gene['entrez'])
        if data is None:
            gene_summaries.append({"gene": gene['symbol'], "entrez": gene['entrez'], "status": "api_error", "total_analyses": 0, "relevant_analyses": 0, "lupus_analyses": 0})
            continue
        
        all_analyses = data.get("analysisDisplayModels", [])
        total = len(all_analyses)
        print(f"  Total analyses: {total}")
        
        # Extract relevant analyses
        relevant = extract_relevant_analyses(data, gene['symbol'], gene['type'])
        lupus_relevant = [r for r in relevant if r['is_lupus_dataset']]
        
        print(f"  Relevant analyses (GFR/WHO/creat/etc): {len(relevant)}")
        print(f"  Lupus dataset analyses: {len(lupus_relevant)}")
        
        # Print key findings
        for r in relevant:
            if r['significance'] != 'ns' or r['is_lupus_dataset']:
                p_str = f"p={r['pValue']:.4f}" if r['pValue'] is not None else "p=N/A"
                r_str = f"r={r['rValue']:.3f}" if r['rValue'] is not None else "r=N/A"
                fc_str = f"FC={r['foldChange']:.2f}" if r['foldChange'] is not None else "FC=N/A"
                print(f"    [{r['significance']}] {r['dataset']} | {r['analysis_synopsis']} | {p_str} {r_str} {fc_str} | {r['direction']}")
        
        all_results.extend(relevant)
        gene_summaries.append({
            "gene": gene['symbol'],
            "entrez": gene['entrez'],
            "status": "ok",
            "total_analyses": total,
            "relevant_analyses": len(relevant),
            "lupus_analyses": len(lupus_relevant)
        })
        
        time.sleep(2)  # Be polite to the server
    
    # Save all results to CSV
    outdir = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
    
    if all_results:
        csv_path = os.path.join(outdir, "NephroSeq_API_10基因_分析结果.csv")
        with open(csv_path, 'w', newline='', encoding='utf-8-sig') as f:
            writer = csv.DictWriter(f, fieldnames=all_results[0].keys())
            writer.writeheader()
            writer.writerows(all_results)
        print(f"\n=== Saved {len(all_results)} analyses to {csv_path} ===")
    
    # Save summary
    summary_path = os.path.join(outdir, "NephroSeq_API_10基因_摘要.txt")
    with open(summary_path, 'w', encoding='utf-8') as f:
        f.write("NephroSeq V5 API 查询摘要 (10基因)\n")
        f.write("=" * 60 + "\n\n")
        f.write(f"数据库: ns5_042_20230418 (2023年4月更新)\n")
        f.write(f"后端版本: rigel-data-4.0\n")
        f.write(f"数据集数: 36 | 样本数: 2,105\n\n")
        
        for s in gene_summaries:
            f.write(f"{s['gene']} (Entrez: {s['entrez']}): ")
            f.write(f"状态={s['status']}, 总分析={s['total_analyses']}, ")
            f.write(f"相关分析={s['relevant_analyses']}, LN分析={s['lupus_analyses']}\n")
        
        f.write(f"\n总计: {len(all_results)} 条相关分析\n")
        
        # List significant findings
        sig_results = [r for r in all_results if r['significance'] != 'ns']
        f.write(f"显著结果 (p<0.05): {len(sig_results)} 条\n\n")
        for r in sig_results:
            p_str = f"p={r['pValue']:.4f}" if r['pValue'] is not None else "p=N/A"
            r_str = f"r={r['rValue']:.3f}" if r['rValue'] is not None else "r=N/A"
            fc_str = f"FC={r['foldChange']:.2f}" if r['foldChange'] is not None else "FC=N/A"
            f.write(f"  {r['gene']} [{r['significance']}] {r['dataset']} | {r['analysis_synopsis']} | {p_str} {r_str} {fc_str} | {r['direction']}\n")
    
    print(f"\n=== Summary saved to {summary_path} ===")

if __name__ == "__main__":
    main()
