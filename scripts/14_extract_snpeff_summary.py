#!/usr/bin/env python3
"""
14_extract_snpeff_summary.py
深度解析 Japonica/Indica SnpEff 注释 VCF，提取 PME/PMEI 家族 CDS 编码区变异。
范围与 05_batch_geneHapR.R 的 filter_vcf(type="CDS") 严格对齐（仅 CDS，无 UTR/intron/上下游）。
输出: 终端摘要 + PME_variants_details_CDS.csv / PMEI_variants_details_CDS.csv
"""

import csv
import gzip
import os
import sys
from collections import defaultdict

# ============================================================
# 0. 路径配置
# ============================================================
WORK_DIR = "/home/XJH/work"
PME_CSV  = os.path.join(WORK_DIR, "PMEgenefamily.csv")
PMEI_CSV = os.path.join(WORK_DIR, "PMEIgenefamily.csv")
JAP_VCF  = os.path.join(WORK_DIR, "results/Annotation/Japonica_ANN.vcf.gz")
IND_VCF  = os.path.join(WORK_DIR, "results/Annotation/Indica_ANN.vcf.gz")
OUT_DIR  = os.path.join(WORK_DIR, "results/Annotation")

# ============================================================
# 1. 读取 PME / PMEI 基因清单，构建 MSU_ID -> Gene_Name 映射
# ============================================================
def load_pme_gene_map(csv_path):
    """PMEgene CSV: 行1-2为表头，行3起为数据。列: GeneName, ..., LocusID(列6)"""
    gene_map = {}
    with open(csv_path, "r") as f:
        lines = f.readlines()
    for line in lines[2:]:  # 跳过前两行表头
        line = line.strip()
        if not line:
            continue
        parts = line.split(",")
        if len(parts) < 7:
            continue
        gene_name = parts[0].strip()
        locus_id  = parts[6].strip()
        if locus_id and gene_name:
            gene_map[locus_id] = gene_name
    return gene_map

def load_pmei_gene_map(csv_path):
    """PMEIgene CSV: 行1为表头，行2起为数据。列: GeneID, LocusID, ..."""
    gene_map = {}
    with open(csv_path, "r") as f:
        lines = f.readlines()
    for line in lines[1:]:  # 跳过第一行表头
        line = line.strip()
        if not line:
            continue
        parts = line.split(",")
        if len(parts) < 2:
            continue
        gene_name = parts[0].strip()
        locus_id  = parts[1].strip()
        if locus_id and gene_name:
            gene_map[locus_id] = gene_name
    return gene_map

print("=" * 60)
print("  加载基因清单...")
print("=" * 60)

pme_map  = load_pme_gene_map(PME_CSV)
pmei_map = load_pmei_gene_map(PMEI_CSV)
all_target_genes = set(pme_map.keys()) | set(pmei_map.keys())

print(f"  PME  家族: {len(pme_map)} 个基因")
print(f"  PMEI 家族: {len(pmei_map)} 个基因")
print(f"  合计靶标:  {len(all_target_genes)} 个 MSU ID")

# ============================================================
# 2. 解析 VCF ANN 字段 — 仅限 CDS，与 geneHapR filter_vcf(type="CDS") 对齐
# ============================================================
# CDS 变异类型白名单 (对应编码区翻译相关变异)
CDS_ANN = {
    "missense_variant",
    "synonymous_variant",
    "frameshift_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "disruptive_inframe_deletion",
    "disruptive_inframe_insertion",
    "conservative_inframe_deletion",
    "conservative_inframe_insertion",
}

def is_cds(annotation_str):
    """检查注释中是否至少包含一个 CDS 级别的变异类型"""
    parts = annotation_str.split("&")
    for p in parts:
        if p in CDS_ANN:
            return True
    return False
# ANN 格式: Allele|Annotation|Impact|Gene_Name|Gene_ID|Feature_Type|
#            Feature_ID|Transcript_BioType|Rank|HGVS.c|HGVS.p|
#            cDNA.pos/cDNA.length|CDS.pos/CDS.length|AA.pos/AA.length|
#            Distance|ERRORS/WARNINGS/INFO
#
# 索引: 0=Allele, 1=Annotation, 2=Impact, 3=Gene_Name,
#        4=Gene_ID, 9=HGVS.c, 10=HGVS.p

def parse_ann_field(info_str):
    """从 INFO 字符串中提取 ANN= 部分并解析所有注释条目"""
    for field in info_str.split(";"):
        if field.startswith("ANN="):
            ann_raw = field[4:]  # 去掉 'ANN='
            entries = []
            for entry in ann_raw.split(","):
                parts = entry.split("|")
                if len(parts) >= 15:
                    entries.append({
                        "allele":     parts[0],
                        "annotation": parts[1],
                        "impact":     parts[2],
                        "gene_name":  parts[3],
                        "gene_id":    parts[4],
                        "hgvs_c":     parts[9]  if len(parts) > 9  else "",
                        "hgvs_p":     parts[10] if len(parts) > 10 else "",
                    })
            return entries
    return []

def process_vcf(vcf_path, subpop_label, gene_name_map, family_label):
    """
    逐行解析 VCF，提取属于靶标基因的变异。
    返回: list of dict (每条变异一行)
    """
    records = []
    line_count = 0
    variant_count = 0
    matched_count = 0

    opener = gzip.open if vcf_path.endswith(".gz") else open
    with opener(vcf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            line_count += 1
            if line_count % 500000 == 0:
                print(f"    [{subpop_label}] 已处理 {line_count:,} 行, "
                      f"命中 {matched_count:,} ...")

            cols = line.strip().split("\t")
            if len(cols) < 8:
                continue

            chrom  = cols[0]
            pos    = cols[1]
            ref    = cols[3]
            alt    = cols[4]
            info   = cols[7]

            ann_entries = parse_ann_field(info)
            if not ann_entries:
                continue

            variant_count += 1

            for entry in ann_entries:
                gene_id = entry["gene_id"]
                if gene_id not in all_target_genes:
                    continue
                if not is_cds(entry["annotation"]):
                    continue

                matched_count += 1
                # 获取成员名称
                member_name = gene_name_map.get(gene_id, gene_id)
                records.append({
                    "gene_name":  member_name,
                    "msu_id":     gene_id,
                    "chrom":      chrom,
                    "pos":        pos,
                    "subpop":     subpop_label,
                    "ref_alt":    f"{ref}>{alt}",
                    "impact":     entry["impact"],
                    "annotation": entry["annotation"],
                    "aa_change":  entry["hgvs_p"] if entry["hgvs_p"] else "",
                    "family":     family_label,
                })

    print(f"    [{subpop_label}] 完成: {line_count:,} 变异行, "
          f"{variant_count:,} 有ANN注释, {matched_count:,} 命中靶标")
    return records

# ============================================================
# 3. 处理两个 VCF
# ============================================================
print("\n" + "=" * 60)
print("  解析 VCF 注释文件...")
print("=" * 60)

records = []

if os.path.exists(JAP_VCF):
    print(f"\n  >>> 处理 Japonica: {JAP_VCF}")
    jap_records = process_vcf(JAP_VCF, "Japonica", {**pme_map, **pmei_map}, "")
    for r in jap_records:
        r["family"] = "PME" if r["msu_id"] in pme_map else "PMEI"
    records.extend(jap_records)
else:
    print(f"  [WARN] 未找到 Japonica VCF: {JAP_VCF}")
    jap_records = []

if os.path.exists(IND_VCF):
    print(f"\n  >>> 处理 Indica: {IND_VCF}")
    ind_records = process_vcf(IND_VCF, "Indica", {**pme_map, **pmei_map}, "")
    for r in ind_records:
        r["family"] = "PME" if r["msu_id"] in pme_map else "PMEI"
    records.extend(ind_records)
else:
    print(f"  [WARN] 未找到 Indica VCF: {IND_VCF}")
    ind_records = []

print(f"\n  共提取 {len(records)} 条靶标基因变异记录")

# ============================================================
# 4. 合并去重 + 追踪亚群来源
# ============================================================
# 去重键: (chrom, pos, ref_alt, msu_id, annotation, aa_change)
# 相同变异在 Japonica 和 Indica 都出现时，subpop 标记为 "Both"

print("\n" + "=" * 60)
print("  合并去重 & 追踪亚群来源...")
print("=" * 60)

dedup = {}  # key -> record
for r in records:
    key = (r["chrom"], r["pos"], r["ref_alt"], r["msu_id"],
           r["annotation"], r["aa_change"])
    if key in dedup:
        existing = dedup[key]
        if existing["subpop"] != r["subpop"]:
            existing["subpop"] = "Both"
    else:
        dedup[key] = dict(r)

merged = list(dedup.values())
print(f"  去重后: {len(merged)} 个独特变异 (原始 {len(records)} 条)")

# ============================================================
# 5. 按家族拆分并输出 CSV
# ============================================================
CSV_HEADER = [
    "Gene_Name", "MSU_ID", "Chr", "Pos",
    "Subpop", "REF>ALT", "Impact",
    "Annotation", "AA_Change"
]

# 内部 key → CSV 表头映射
KEY_MAP = {
    "gene_name": "Gene_Name",
    "msu_id":    "MSU_ID",
    "chrom":     "Chr",
    "pos":       "Pos",
    "subpop":    "Subpop",
    "ref_alt":   "REF>ALT",
    "impact":    "Impact",
    "annotation":"Annotation",
    "aa_change": "AA_Change",
}

def write_csv(records_list, out_path):
    """写出 CSV 文件，按 Chr,Pos 排序，转换内部key为表头名"""
    sorted_recs = sorted(records_list, key=lambda r: (
        int(r["chrom"]) if r["chrom"].isdigit() else 99,
        int(r["pos"])
    ))
    with open(out_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(CSV_HEADER)
        for r in sorted_recs:
            row = [r.get(internal_key, "") for internal_key in KEY_MAP]
            writer.writerow(row)
    return len(sorted_recs)

# 按家族分组
pme_records  = [r for r in merged if r["family"] == "PME"]
pmei_records = [r for r in merged if r["family"] == "PMEI"]

os.makedirs(OUT_DIR, exist_ok=True)

pme_csv  = os.path.join(OUT_DIR, "PME_variants_details_CDS.csv")
pmei_csv = os.path.join(OUT_DIR, "PMEI_variants_details_CDS.csv")

n_pme  = write_csv(pme_records,  pme_csv)
n_pmei = write_csv(pmei_records, pmei_csv)

print(f"\n  输出文件:")
print(f"    PME  : {pme_csv}  ({n_pme} 条)")
print(f"    PMEI : {pmei_csv}  ({n_pmei} 条)")

# ============================================================
# 6. 终端摘要输出
# ============================================================
def summarize(records_list, family_name):
    """统计各 IMPACT 级别的数量"""
    counts = defaultdict(int)
    for r in records_list:
        counts[r["impact"]] += 1
    total = sum(counts.values())
    print(f"\n  {'='*50}")
    print(f"  {family_name} 家族变异统计")
    print(f"  {'='*50}")
    print(f"  HIGH     : {counts.get('HIGH', 0):>6} 个")
    print(f"  MODERATE : {counts.get('MODERATE', 0):>6} 个")
    print(f"  LOW      : {counts.get('LOW', 0):>6} 个")
    print(f"  MODIFIER : {counts.get('MODIFIER', 0):>6} 个")
    print(f"  {'─'*50}")
    print(f"  合计     : {total:>6} 个")
    return counts

print("\n")
print("█" * 60)
print("█  水稻 PME/PMEI 家族 — SnpEff 功能注释提取报告")
print("█" * 60)

pme_stats  = summarize(pme_records,  "PME")
pmei_stats = summarize(pmei_records, "PMEI")

total_all = sum(pme_stats.values()) + sum(pmei_stats.values())
print(f"\n  PME + PMEI 总计: {total_all} 个变异\n")
print("█" * 60)
