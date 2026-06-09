#!/bin/bash
#=============================================================================
# 脚本: 01_setup_snpeff_db.sh
# 描述: 构建 SnpEff MSU7 (osa1_r7) 本地注释数据库
#       解决染色体命名不一致问题 (FASTA/GFF用Chr1, VCF用1)
#=============================================================================
set -euo pipefail

# --- 配置变量 ---
CONDA_ENV="rice_annot"
REF_DIR="/home/XJH/work/data/reference"
SNPEFF_DB_DIR="${REF_DIR}/snpeff_db"
DATA_DIR="${SNPEFF_DB_DIR}/data/osa1_r7"
SCRIPTS_DIR="/home/XJH/work/scripts"
RESULTS_DIR="/home/XJH/work/results/Annotation"

FASTA_GZ="${REF_DIR}/osa1_r7.asm.fa.gz"
GFF3_SRC="${REF_DIR}/osa1_r7.all_models.gff3"

echo "=================================================="
echo "Step 1: 创建目录结构"
echo "=================================================="
mkdir -p "${DATA_DIR}"
mkdir -p "${RESULTS_DIR}"

echo ""
echo "=================================================="
echo "Step 2: 准备参考序列（去除Chr前缀以匹配VCF）"
echo "=================================================="
# 解压FASTA并修改染色体名: Chr1→1, ChrUn→Un, ChrSy→Sy
echo "解压并处理参考基因组序列头..."
zcat "${FASTA_GZ}" | sed 's/^>Chr/>/' > "${DATA_DIR}/sequences.fa"
echo "FASTA序列头示例:"
grep '^>' "${DATA_DIR}/sequences.fa" | head -5

echo ""
echo "=================================================="
echo "Step 3: 准备GFF3注释（去除Chr前缀以匹配VCF）"
echo "=================================================="
# 修改GFF第一列的染色体名: Chr1→1
echo "处理GFF3染色体列..."
sed 's/^Chr//' "${GFF3_SRC}" > "${DATA_DIR}/genes.gff"
echo "GFF3染色体列示例:"
cut -f1 "${DATA_DIR}/genes.gff" | sort -u | head -15

echo ""
echo "=================================================="
echo "Step 4: 创建局部 snpEff.config"
echo "=================================================="
cat > "${SNPEFF_DB_DIR}/snpEff.config" << 'EOF'
# SnpEff config for Rice MSU7 (osa1_r7) local database
# 染色体命名已统一为数字格式 (1..12)，与VCF一致

data.dir = ./data/

# Rice MSU7 genome
osa1_r7.genome : Rice MSU7
osa1_r7.reference : osa1_r7
EOF

echo "局部配置文件: ${SNPEFF_DB_DIR}/snpEff.config"
cat "${SNPEFF_DB_DIR}/snpEff.config"

echo ""
echo "=================================================="
echo "Step 5: 使用 snpEff build 构建数据库"
echo "=================================================="
cd "${SNPEFF_DB_DIR}"

conda run -n "${CONDA_ENV}" snpEff build \
    -c "${SNPEFF_DB_DIR}/snpEff.config" \
    -gff3 \
    -noCheckCds \
    -noCheckProtein \
    -v \
    osa1_r7 2>&1 | tee "${SCRIPTS_DIR}/snpEff_build.log"

echo ""
echo "=================================================="
echo "Step 6: 验证数据库构建结果"
echo "=================================================="
echo "数据库目录内容:"
ls -lh "${DATA_DIR}/"

# 检查关键输出文件
echo ""
echo "检查关键文件:"
for f in sequences.fa genes.gff snpEffectPredictor.bin; do
    if [ -f "${DATA_DIR}/${f}" ]; then
        echo "  ✓ ${f} 存在"
    else
        echo "  ✗ ${f} 缺失!"
    fi
done

echo ""
echo "数据库构建完成! 数据库位于: ${SNPEFF_DB_DIR}"
echo "日志文件: ${SCRIPTS_DIR}/snpEff_build.log"
