# SNPEFF_PME_PMEI

水稻 PME/PMEI 基因家族 SnpEff 变异功能注释

## 概述

本项目对水稻（*Oryza sativa*, MSU7 参考基因组）**PME** (Pectin Methylesterase) 和 **PMEI** (PME Inhibitor) 两个基因家族进行了全基因组变异的功能注释。分析范围严格限定于 **CDS 编码区**，与 `05_batch_geneHapR.R` 单倍型分析的 `filter_vcf(type="CDS")` 范围完全对齐。

## 目录结构

```
SNPEFF_PME_PMEI/
├── README.md                              ← 本文件
├── SnpEff_Annotation_Report.txt           ← 完整技术报告（中文）
│
├── results/
│   ├── Japonica/                          ← 粳稻专属结果
│   │   ├── Japonica_PME_PMEI_HIGH_MODERATE.tsv
│   │   ├── Japonica_snpEff_summary.html
│   │   └── Japonica_snpEff_summary.genes.txt
│   ├── Indica/                            ← 籼稻专属结果
│   │   ├── Indica_PME_PMEI_HIGH_MODERATE.tsv
│   │   ├── Indica_snpEff_summary.html
│   │   └── Indica_snpEff_summary.genes.txt
│   ├── Combined/                          ← 跨亚种合并结果
│   │   ├── PME_PMEI_HIGH_MODERATE_combined.tsv
│   │   └── PME_PMEI_gene_summary.tsv
│   └── CDS/                               ← CDS 编码区全量明细
│       ├── PME_variants_details_CDS.csv
│       └── PMEI_variants_details_CDS.csv
│
├── scripts/                               ← 分析脚本
│   ├── 01_setup_snpeff_db.sh
│   ├── 02_run_snpeff_annotation.sh
│   ├── 03_extract_pme_pmei_high_moderate.sh
│   └── 14_extract_snpeff_summary.py
│
├── gene_lists/                            ← 靶标基因清单
│   ├── PMEgenefamily.csv
│   └── PMEIgenefamily.csv
│
└── snpeff_db_config/                      ← SnpEff 数据库配置
    └── snpEff.config
```

## 关键结果摘要

| 影响级别 | PME | PMEI | 合计 |
|----------|:---:|:----:|:----:|
| HIGH (毁灭性) | 10 | 6 | **16** |
| MODERATE (错义等) | 142 | 99 | **241** |
| LOW (同义) | 157 | 90 | **247** |
| **CDS 合计** | **309** | **195** | **504** |

- **受影响基因**: 29 个 PME + 34 个 PMEI = 63 个
- **16 个 HIGH 突变**均为移码 (frameshift) 或终止密码子获得 (stop_gained)
- 分析日期: 2026-06-09

## 分析方法

1. **SnpEff v5.2** 构建 MSU7 (osa1_r7) 本地数据库
2. 对 Japonica (520 份) 和 Indica (~3,000 份) 的 VCF 分别注释
3. Python 脚本逐行解析 `INFO/ANN` 字段，按 CDS 注释类型白名单提取
4. 跨亚种去重，追踪每个变异的群体来源

详细方法见 [SnpEff_Annotation_Report.txt](SnpEff_Annotation_Report.txt)。

## 未上传文件说明

以下文件因超过 GitHub 100 MB 限制未上传：
- `Japonica_ANN.vcf.gz` (116 MB) — 粳稻全量注释 VCF
- `Indica_ANN.vcf.gz` (201 MB) — 籼稻全量注释 VCF
- 对应的 `.tbi` 索引文件
- SnpEff 二进制数据库文件 (`*.bin`)

这些文件存放于服务器 `/home/XJH/work/results/Annotation/` 和 `/home/XJH/work/data/reference/snpeff_db/`。

## 运行环境

- 服务器: 浪潮 NF5280M5 (96 线程, 503 GB RAM)
- 操作系统: Ubuntu 22.04 LTS (Linux 6.8.0-124-generic)
- Conda 环境: `rice_annot` (SnpEff 5.2, bcftools 1.13)
- Python: 3.x (gzip + csv 标准库)
