#!/bin/bash
#=============================================================================
# 脚本: 02_run_snpeff_annotation.sh
# 描述: 对 Japonica 和 Indica 的 QC VCF 执行 snpEff 变异注释
#       输出压缩 VCF + tabix 索引
#=============================================================================
set -euo pipefail

CONDA_ENV="rice_annot"
SNPEFF_DB_DIR="/home/XJH/work/data/reference/snpeff_db"
SNPEFF_CONFIG="${SNPEFF_DB_DIR}/snpEff.config"
RESULTS_DIR="/home/XJH/work/results/Annotation"
DATA_DIR="/home/XJH/work/data/processed"

# bgzip/tabix 路径 (base conda)
export PATH="/home/XJH/miniconda3/bin:$PATH"

GENOME="osa1_r7"

echo "=================================================="
echo "SnpEff 变异注释流水线"
echo "=================================================="
mkdir -p "${RESULTS_DIR}"

# --------------------------------------------------
# 函数: 注释单个 VCF
# --------------------------------------------------
annotate_vcf() {
    local POP="$1"          # Japonica or Indica
    local INPUT_VCF="${DATA_DIR}/${POP}/${POP}_QC.vcf.gz"
    local OUTPUT_VCF="${RESULTS_DIR}/${POP}_ANN.vcf"

    echo ""
    echo "--------------------------------------------------"
    echo "注释: ${POP}"
    echo "  输入: ${INPUT_VCF}"
    echo "  输出: ${OUTPUT_VCF}"
    echo "--------------------------------------------------"

    # 运行 snpEff
    echo "[$(date '+%H:%M:%S')] 开始 snpEff 注释..."
    conda run -n "${CONDA_ENV}" snpEff ann \
        -c "${SNPEFF_CONFIG}" \
        -v \
        -stats "${RESULTS_DIR}/${POP}_snpEff_summary.html" \
        "${GENOME}" \
        "${INPUT_VCF}" \
        > "${OUTPUT_VCF}"

    echo "[$(date '+%H:%M:%S')] snpEff 注释完成"

    # 压缩并建索引
    echo "[$(date '+%H:%M:%S')] bgzip 压缩..."
    bgzip -f "${OUTPUT_VCF}"

    echo "[$(date '+%H:%M:%S')] tabix 建索引..."
    tabix -p vcf "${OUTPUT_VCF}.gz"

    echo "[$(date '+%H:%M:%S')] ${POP} 注释完成"
    echo "  输出文件: ${OUTPUT_VCF}.gz"
    echo "  索引文件: ${OUTPUT_VCF}.gz.tbi"
}

# --------------------------------------------------
# 执行注释
# --------------------------------------------------
annotate_vcf "Japonica"
annotate_vcf "Indica"

echo ""
echo "=================================================="
echo "全部注释完成"
echo "=================================================="
ls -lh "${RESULTS_DIR}/"*.vcf.gz
