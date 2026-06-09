#!/bin/bash
#=============================================================================
# 脚本: 03_extract_pme_pmei_high_moderate.sh
# 描述: 从注释后的 VCF 中提取 PME/PMEI 基因家族的 HIGH/MODERATE 突变
#       输出干净的 TSV 表格
#=============================================================================
set -euo pipefail

export PATH="/home/XJH/miniconda3/bin:/usr/bin:$PATH"
CONDA_ENV="rice_annot"

RESULTS_DIR="/home/XJH/work/results/Annotation"
SCRIPTS_DIR="/home/XJH/work/scripts"
GENE_LIST="${SCRIPTS_DIR}/pme_pmei_genes.txt"
GFF_FILE="/home/XJH/work/data/reference/snpeff_db/data/osa1_r7/genes.gff"

echo "=================================================="
echo "Step 1: 准备靶标基因列表和基因组坐标"
echo "=================================================="

# 从两个CSV中提取所有唯一的LOC_Os基因ID
{
    tail -n +6 /home/XJH/work/PMEgenefamily.csv | awk -F',' '{print $7}' | grep 'LOC_Os' | sed 's/[[:space:]]//g'
    tail -n +2 /home/XJH/work/PMEIgenefamily.csv | awk -F',' '{print $2}' | grep 'LOC_Os' | sed 's/[[:space:]]//g'
} | sort -u > "${GENE_LIST}"

echo "靶标基因总数（去重）: $(wc -l < ${GENE_LIST})"

# 从GFF中提取基因坐标
echo "从GFF提取基因坐标..."
> "${SCRIPTS_DIR}/pme_pmei_regions.txt"
while IFS= read -r gene_id; do
    grep -m1 "ID=${gene_id}[;.]" "${GFF_FILE}" | \
        awk -F'\t' -v gid="${gene_id}" '{
            chr=$1; start=$4; end=$5;
            # 扩展100bp以捕获剪接位点等附近调控区变异
            s = (start > 100) ? start-100 : 1;
            e = end+100;
            printf "%s:%d-%d\t%s\n", chr, s, e, gid
        }'
done < "${GENE_LIST}" > "${SCRIPTS_DIR}/pme_pmei_regions.txt"

echo "基因区域文件: $(wc -l < ${SCRIPTS_DIR}/pme_pmei_regions.txt) 个区域"

echo ""
echo "=================================================="
echo "Step 2: 从注释VCF中提取并解析靶标基因 HIGH/MODERATE 突变"
echo "=================================================="

# 核心处理函数
process_population() {
    local POP="$1"
    local ANN_VCF="${RESULTS_DIR}/${POP}_ANN.vcf.gz"
    local OUT_TSV="${RESULTS_DIR}/${POP}_PME_PMEI_HIGH_MODERATE.tsv"

    echo ""
    echo "--------------------------------------------------"
    echo "处理: ${POP}"
    echo "--------------------------------------------------"

    if [ ! -f "${ANN_VCF}" ]; then
        echo "错误: 注释VCF文件不存在: ${ANN_VCF}"
        return 1
    fi

    # 使用 bcftools 按区域筛选，然后用 bcftools query 提取所需字段
    echo "[$(date '+%H:%M:%S')] 提取靶标区域变异..."
    bcftools view -R "${SCRIPTS_DIR}/pme_pmei_regions.txt" "${ANN_VCF}" 2>/dev/null | \
        bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/ANN\n' 2>/dev/null > "${SCRIPTS_DIR}/${POP}_tmp_raw.tsv"

    local total_lines=$(wc -l < "${SCRIPTS_DIR}/${POP}_tmp_raw.tsv")
    echo "  提取到 ${total_lines} 行原始数据"

    # 生成输出表头
    echo -e "染色体\t位置\t参考碱基\t替代碱基\t基因ID\t变异影响\t氨基酸改变\tHGVS.c\t转录本\t效应类型" > "${OUT_TSV}"

    # 使用awk高效解析ANN字段
    # ANN格式: ALLELE|ANNOTATION|IMPACT|GENE|GENEID|FEATURE|FEATUREID|BIOTYPE|RANK|HGVS_C|HGVS_P|...
    echo "[$(date '+%H:%M:%S')] 解析ANN字段,筛选PME/PMEI基因的HIGH/MODERATE突变..."

    awk -F'\t' '
    BEGIN {
        # 读取靶标基因列表到数组
        gene_file = "'"${GENE_LIST}"'"
        while ((getline g < gene_file) > 0) {
            target_genes[g] = 1
        }
        close(gene_file)
        OFS="\t"
    }
    {
        chrom = $1; pos = $2; ref = $3; alt = $4; ann_field = $5

        # 分割ANN字段中的多个注释 (逗号分隔)
        n = split(ann_field, anns, ",")
        for (i = 1; i <= n; i++) {
            # 分割每个注释字段 (管道分隔)
            m = split(anns[i], fields, "|")
            if (m >= 11) {
                allele     = fields[1]
                annotation = fields[2]
                impact     = fields[3]
                gene_name  = fields[4]
                gene_id    = fields[5]
                feature    = fields[6]
                feature_id = fields[7]
                biotype    = fields[8]
                rank       = fields[9]
                hgvs_c     = fields[10]
                hgvs_p     = fields[11]

                # 检查: 1) 是靶标基因 2) 是HIGH或MODERATE影响
                if ((impact == "HIGH" || impact == "MODERATE") && gene_id in target_genes) {
                    # 清理HGVS蛋白表示 (去除p.前缀)
                    gsub(/^p\./, "", hgvs_p)
                    print chrom, pos, ref, alt, gene_id, impact, hgvs_p, hgvs_c, feature_id, annotation
                }
            }
        }
    }
    ' "${SCRIPTS_DIR}/${POP}_tmp_raw.tsv" | sort -k1,1V -k2,2n -k6,6 | uniq >> "${OUT_TSV}"

    local high_count=$(awk -F'\t' '$6=="HIGH"' "${OUT_TSV}" | wc -l)
    local mod_count=$(awk -F'\t' '$6=="MODERATE"' "${OUT_TSV}" | wc -l)

    echo ""
    echo "  ${POP} 结果汇总:"
    echo "    HIGH (高影响) 突变:    ${high_count}"
    echo "    MODERATE (中影响) 突变: ${mod_count}"
    echo "    总计:                   $((high_count + mod_count))"
    echo "  输出文件: ${OUT_TSV}"

    # 清理临时文件
    rm -f "${SCRIPTS_DIR}/${POP}_tmp_raw.tsv"
}

process_population "Japonica"
process_population "Indica"

echo ""
echo "=================================================="
echo "Step 3: 合并结果并生成最终汇总"
echo "=================================================="

MERGED_TSV="${RESULTS_DIR}/PME_PMEI_HIGH_MODERATE_combined.tsv"

# 合并两个群体的结果
{
    head -1 "${RESULTS_DIR}/Japonica_PME_PMEI_HIGH_MODERATE.tsv"
    tail -n +2 "${RESULTS_DIR}/Japonica_PME_PMEI_HIGH_MODERATE.tsv"
    tail -n +2 "${RESULTS_DIR}/Indica_PME_PMEI_HIGH_MODERATE.tsv"
} | awk '!seen[$0]++' | sort -k1,1V -k2,2n | \
    awk 'NR==1 || !/^染色体\t/' > "${MERGED_TSV}"

# 实际上上面的sort会打乱表头，重新确保表头正确
{
    head -1 "${RESULTS_DIR}/Japonica_PME_PMEI_HIGH_MODERATE.tsv"
    tail -n +2 "${RESULTS_DIR}/Japonica_PME_PMEI_HIGH_MODERATE.tsv"
    tail -n +2 "${RESULTS_DIR}/Indica_PME_PMEI_HIGH_MODERATE.tsv"
} | awk 'NR==1{print; next} {data[$0]++} END{for(d in data) print d}' | \
    sort -t$'\t' -k1,1V -k2,2n | \
    awk 'NR==1 || /^[0-9]+/' > "${MERGED_TSV}"

echo "合并结果: ${MERGED_TSV}"
echo "合并后突变总数: $(tail -n +2 ${MERGED_TSV} | wc -l)"

echo ""
echo "=================================================="
echo "Step 4: 按基因统计突变分布"
echo "=================================================="

SUMMARY_TSV="${RESULTS_DIR}/PME_PMEI_gene_summary.tsv"
echo -e "基因ID\tHIGH数量\tMODERATE数量\t总计" > "${SUMMARY_TSV}"

tail -n +2 "${MERGED_TSV}" | awk -F'\t' '{
    gene=$5; impact=$6;
    key = gene FS impact
    counts[key]++
    genes[gene]++
}
END {
    for (key in counts) {
        split(key, parts, FS)
        g = parts[1]; imp = parts[2]
        if (imp == "HIGH") high[g] = counts[key]
        if (imp == "MODERATE") mod[g] = counts[key]
    }
    for (g in genes) {
        h = (g in high) ? high[g] : 0
        m = (g in mod) ? mod[g] : 0
        total = h + m
        if (total > 0) printf "%s\t%d\t%d\t%d\n", g, h, m, total
    }
}' | sort -k4,4nr >> "${SUMMARY_TSV}"

echo "基因级别汇总: ${SUMMARY_TSV}"
echo ""
echo "受影响基因及突变分布 (按突变总数降序):"
head -21 "${SUMMARY_TSV}" | column -t -s$'\t' -N 基因ID,HIGH数量,MODERATE数量,总计

# 最终汇总
HIGH_TOTAL=$(tail -n +2 "${MERGED_TSV}" | awk -F'\t' '$6=="HIGH"' | wc -l)
MOD_TOTAL=$(tail -n +2 "${MERGED_TSV}" | awk -F'\t' '$6=="MODERATE"' | wc -l)
AFFECTED_GENES=$(awk 'NR>1 && $4>0' "${SUMMARY_TSV}" | wc -l)

echo ""
echo "╔══════════════════════════════════════════╗"
echo "║          最  终  统  计  结  果          ║"
echo "╠══════════════════════════════════════════╣"
printf "║  HIGH (高影响/毁灭性) 突变:  %4d       ║\n" ${HIGH_TOTAL}
printf "║  MODERATE (中影响) 突变:    %4d       ║\n" ${MOD_TOTAL}
printf "║  合并总计 (去重):           %4d       ║\n" $((HIGH_TOTAL + MOD_TOTAL))
printf "║  受影响基因数:              %4d       ║\n" ${AFFECTED_GENES}
echo "╚══════════════════════════════════════════╝"

echo ""
echo "全部完成! 结果文件位于: ${RESULTS_DIR}/"
echo "  - 合并表:  PME_PMEI_HIGH_MODERATE_combined.tsv"
echo "  - 基因汇总: PME_PMEI_gene_summary.tsv"
echo "  - 粳稻:    Japonica_PME_PMEI_HIGH_MODERATE.tsv"
echo "  - 籼稻:    Indica_PME_PMEI_HIGH_MODERATE.tsv"
