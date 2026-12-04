#!/usr/bin/env python3
"""Parse NephroSeq API JSON responses for 10 genes.
Extract GFR, WHO LN Class, Serum Creatinine, Proteinuria, and lupus dataset analyses.
Generate summary CSV and report.
"""
import json
import csv
import os
import sys

RAW_DIR = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59/_nephroseq_raw"
OUT_DIR = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"

GENES = [
    {"symbol": "IFI44",  "nid": 10561, "type": "signature"},
    {"symbol": "ISG20",  "nid": 3669,  "type": "signature"},
    {"symbol": "GATA3",  "nid": 2625,  "type": "signature"},
    {"symbol": "PARP12", "nid": 64761, "type": "signature"},
    {"symbol": "TGFBI",  "nid": 7045,  "type": "signature"},
    {"symbol": "PTPRC",  "nid": 5788,  "type": "hub"},
    {"symbol": "TYROBP", "nid": 7305,  "type": "hub"},
    {"symbol": "TLR2",   "nid": 7097,  "type": "hub"},
    {"symbol": "CSF1R",  "nid": 1436,  "type": "hub"},
    {"symbol": "CXCL10", "nid": 3627,  "type": "hub"},
]

# Keywords for relevant clinical analyses
CLINICAL_KEYWORDS = {
    "GFR": "GFR",
    "WHO Lupus Nephritis": "WHO Lupus Nephritis",
    "Serum Creatinine": "Serum Creatinine",
    "Proteinuria": "Proteinuria",
    "ACR": "ACR",
    "BUN": "BUN",
    "Schena Grade": "Schena Grade",
    "Mesangial Hypercellularity": "Mesangial Hypercellularity",
    "Segmental Glomerulosclerosis": "Segmental Glomerulosclerosis",
    "Interstitial Fibrosis": "Interstitial Fibrosis",
    "Disease vs. Control": "Disease vs. Control",
    "Disease vs. Other Disease": "Disease vs. Other Disease",
}

LUPUS_DATASETS = ["Berthier Lupus", "Peterson Lupus", "ERCB Lupus"]

def parse_gene_json(gene_symbol, filepath):
    """Parse a single gene's NephroSeq API JSON response."""
    results = []
    
    if not os.path.exists(filepath):
        print(f"  File not found: {filepath}")
        return results, 0, "file_not_found"
    
    with open(filepath, 'r', encoding='utf-8', errors='replace') as f:
        try:
            data = json.load(f)
        except json.JSONDecodeError as e:
            print(f"  JSON parse error for {gene_symbol}: {e}")
            return results, 0, "json_error"
    
    # Check for error response
    if isinstance(data, dict) and "status" in data:
        print(f"  API error: {data.get('error', '?')} - {data.get('message', '')[:100]}")
        return results, 0, f"api_error: {data.get('error', '?')}"
    
    analyses = data.get("analysisDisplayModels", [])
    if not analyses:
        # Try alternative key
        analyses = data.get("analyses", [])
    
    total = len(analyses)
    
    for a in analyses:
        synopsis = a.get("analysisSynopsis", "") or ""
        analysis_name = a.get("analysisName", "") or ""
        combined_text = f"{synopsis} {analysis_name}".lower()
        
        dsm = a.get("datasetDisplayModel", {})
        dataset_name = dsm.get("name", "") if dsm else ""
        
        # Check clinical relevance
        matched_clinical = ""
        for kw, label in CLINICAL_KEYWORDS.items():
            if kw.lower() in combined_text:
                matched_clinical = label
                break
        
        # Check lupus dataset
        is_lupus = any(ld.lower() in dataset_name.lower() for ld in LUPUS_DATASETS)
        
        # Include if clinically relevant OR lupus dataset
        if matched_clinical or is_lupus:
            p_val = a.get("pValue")
            r_val = a.get("rValue")
            fc = a.get("foldChange")
            analysis_type = a.get("typeOfAnalysis", "")
            sample_count = a.get("analysisSampleCount", 0)
            dataset_sample_count = a.get("datasetSampleCount", 0)
            
            # Get comparison/group info
            comparison = ""
            groups = a.get("sampleGroups", [])
            group_names = [g.get("groupName", "") for g in groups]
            comparison = " vs ".join(group_names) if group_names else ""
            
            # Get dimension name (clinical variable)
            dimension = ""
            if groups:
                dimension = groups[0].get("dimensionName", "")
            
            # Direction
            direction = ""
            if r_val is not None:
                if r_val > 0:
                    direction = "positive"
                elif r_val < 0:
                    direction = "negative"
            if fc is not None and fc > 0:
                if fc > 1 and not direction:
                    direction = "up"
                elif fc < 1 and not direction:
                    direction = "down"
            
            # Significance
            sig = "ns"
            if p_val is not None:
                if p_val < 0.001:
                    sig = "***"
                elif p_val < 0.01:
                    sig = "**"
                elif p_val < 0.05:
                    sig = "*"
            
            # Regression info
            r_slope = None
            r_intercept = None
            r_rsq = None
            if groups:
                r_slope = groups[0].get("regressionSlope")
                r_intercept = groups[0].get("regressionIntercept")
                r_rsq = groups[0].get("regressionRSquare")
            
            results.append({
                "gene": gene_symbol,
                "dataset": dataset_name,
                "analysis_synopsis": synopsis,
                "analysis_name": analysis_name,
                "analysis_type": analysis_type,
                "clinical_variable": dimension,
                "comparison": comparison[:80],
                "pValue": p_val,
                "rValue": r_val,
                "foldChange": fc,
                "direction": direction,
                "significance": sig,
                "sample_count": sample_count,
                "dataset_sample_count": dataset_sample_count,
                "r_slope": r_slope,
                "r_rsq": r_rsq,
                "is_lupus": is_lupus,
                "clinical_category": matched_clinical,
            })
    
    return results, total, "ok"

def main():
    all_results = []
    gene_summaries = []
    
    for gene in GENES:
        symbol = gene["symbol"]
        filepath = os.path.join(RAW_DIR, f"{symbol}.json")
        print(f"\n=== Parsing {symbol} ===")
        
        results, total, status = parse_gene_json(symbol, filepath)
        
        # Count significant
        sig_count = sum(1 for r in results if r["significance"] != "ns")
        lupus_count = sum(1 for r in results if r["is_lupus"])
        
        print(f"  Status: {status}")
        print(f"  Total analyses: {total}")
        print(f"  Relevant analyses: {len(results)}")
        print(f"  Significant (p<0.05): {sig_count}")
        print(f"  Lupus dataset: {lupus_count}")
        
        # Print significant findings
        for r in results:
            if r["significance"] != "ns":
                p_str = f"p={r['pValue']:.4f}" if r['pValue'] is not None else "p=N/A"
                r_str = f"r={r['rValue']:.3f}" if r['rValue'] is not None else "r=N/A"
                fc_str = f"FC={r['foldChange']:.2f}" if r['foldChange'] is not None else ""
                print(f"    [{r['significance']}] {r['dataset']} | {r['analysis_synopsis']} | {p_str} {r_str} {fc_str} | {r['direction']}")
        
        # Print lupus findings
        for r in results:
            if r["is_lupus"] and r["significance"] == "ns":
                p_str = f"p={r['pValue']:.4f}" if r['pValue'] is not None else "p=N/A"
                r_str = f"r={r['rValue']:.3f}" if r['rValue'] is not None else "r=N/A"
                print(f"    [ns] {r['dataset']} | {r['analysis_synopsis']} | {p_str} {r_str} | {r['direction']}")
        
        all_results.extend(results)
        gene_summaries.append({
            "gene": symbol,
            "type": gene["type"],
            "nephroseq_id": gene["nid"],
            "status": status,
            "total_analyses": total,
            "relevant_analyses": len(results),
            "significant": sig_count,
            "lupus_analyses": lupus_count,
        })
    
    # Save all results to CSV
    csv_path = os.path.join(OUT_DIR, "NephroSeq_API_10基因_分析结果.csv")
    if all_results:
        with open(csv_path, 'w', newline='', encoding='utf-8-sig') as f:
            writer = csv.DictWriter(f, fieldnames=all_results[0].keys())
            writer.writeheader()
            writer.writerows(all_results)
        print(f"\n=== Saved {len(all_results)} analyses to CSV ===")
    
    # Save summary
    summary_path = os.path.join(OUT_DIR, "NephroSeq_API_10基因_摘要.txt")
    with open(summary_path, 'w', encoding='utf-8') as f:
        f.write("NephroSeq V5 REST API 查询结果摘要\n")
        f.write("=" * 70 + "\n\n")
        f.write("数据库: ns5_042_20230418 (2023年4月更新)\n")
        f.write("后端版本: rigel-data-4.0\n")
        f.write("数据集: 36个 | 样本: 2,105个\n")
        f.write("查询阈值: pValue<1, rValue>0, foldChange>0 (全量)\n\n")
        
        f.write("基因查询摘要:\n")
        f.write("-" * 70 + "\n")
        f.write(f"{'Gene':<10} {'Type':<10} {'NephroSeq_ID':<12} {'Status':<12} {'Total':<8} {'Relevant':<10} {'Sig(p<0.05)':<12} {'Lupus':<6}\n")
        f.write("-" * 70 + "\n")
        for s in gene_summaries:
            f.write(f"{s['gene']:<10} {s['type']:<10} {s['nephroseq_id']:<12} {s['status']:<12} {s['total_analyses']:<8} {s['relevant_analyses']:<10} {s['significant']:<12} {s['lupus_analyses']:<6}\n")
        f.write("-" * 70 + "\n")
        
        sig_results = [r for r in all_results if r["significance"] != "ns"]
        f.write(f"\n\n显著结果 (p<0.05): {len(sig_results)} 条\n")
        f.write("=" * 70 + "\n")
        for r in sig_results:
            p_str = f"p={r['pValue']:.4f}" if r['pValue'] is not None else "p=N/A"
            r_str = f"r={r['rValue']:.3f}" if r['rValue'] is not None else "r=N/A"
            fc_str = f"FC={r['foldChange']:.2f}" if r['foldChange'] is not None else "FC=N/A"
            f.write(f"{r['gene']} [{r['significance']}] {r['dataset']} | {r['analysis_synopsis']} | {p_str} {r_str} {fc_str} | dir={r['direction']} | n={r['sample_count']}\n")
        
        lupus_results = [r for r in all_results if r["is_lupus"]]
        f.write(f"\n\n狼疮数据集分析: {len(lupus_results)} 条\n")
        f.write("=" * 70 + "\n")
        for r in lupus_results:
            p_str = f"p={r['pValue']:.4f}" if r['pValue'] is not None else "p=N/A"
            r_str = f"r={r['rValue']:.3f}" if r['rValue'] is not None else "r=N/A"
            fc_str = f"FC={r['foldChange']:.2f}" if r['foldChange'] is not None else "FC=N/A"
            f.write(f"{r['gene']} [{r['significance']}] {r['dataset']} | {r['analysis_synopsis']} | {p_str} {r_str} {fc_str} | dir={r['direction']} | n={r['sample_count']}\n")
    
    print(f"\n=== Summary saved to {summary_path} ===")
    print(f"=== CSV saved to {csv_path} ===")

if __name__ == "__main__":
    main()
