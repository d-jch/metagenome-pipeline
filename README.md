# 宏基因组分析流程 / Metagenome Analysis Pipeline

临床宏基因组（mNGS）分析流程，支持 Illumina 双端测序数据，输出双语（中英）HTML 报告。

A clinical metagenome (mNGS) analysis pipeline for Illumina paired-end reads, producing a bilingual (Chinese/English) HTML report.

## 分析流程 / Workflow

```
FASTQ (R1 + R2)
    │
    ▼
fastp           — QC + adapter trimming
    │
    ▼
bowtie2         — Human host depletion (hg38)
    │
    ▼
Kraken2         — Taxonomic classification
    │
    ▼
Bracken         — Abundance re-estimation (Species + Genus)
    │
    ▼
KronaTools      — Interactive taxonomy chart
    │
    ▼
generate_report.py  — Self-contained HTML report
```

## 报告内容 / Report Sections

| 模块 | 内容 |
|---|---|
| 整体信息 / Basic Summary | QC 统计、去宿主信息、分类率、物种计数 |
| 识别结果 / Identification | 种/属水平丰度表（可切换） |
| 物种分布 / Taxonomy Chart | Krona 交互式图表 |

## 安装 / Installation

### 1. 安装 Conda 环境

```bash
conda env create -f envs/metagenome.yml
conda activate metagenome
```

### 2. 配置数据库路径

编辑 `config.sh`：

```bash
# Human genome bowtie2 index (hg38)
# Download: https://benlangmead.github.io/aws-indexes/bowtie
HUMAN_BOWTIE2_INDEX="/path/to/hg38/hg38"

# Kraken2 standard database
# Download: https://benlangmead.github.io/aws-indexes/k2
# Or build: kraken2-build --standard --db /path/to/db --threads 16
KRAKEN2_DB="/path/to/kraken2/standard"
```

> **Bracken database** is built automatically from the Kraken2 DB directory.  
> Run once: `bracken-build -d $KRAKEN2_DB -t 16 -l 150`

### 3. 调整参数（可选）

在 `config.sh` 中修改：

```bash
THREADS=16       # 线程数
READ_LEN=150     # 测序读长（用于 Bracken）
MIN_BRACKEN_READS=10  # 最低报告阈值
```

## 运行 / Usage

```bash
conda activate metagenome

bash pipeline.sh \
    -1 /path/to/sample_R1.fastq.gz \
    -2 /path/to/sample_R2.fastq.gz \
    -s SAMPLE_ID \
    -o ./results        # optional, default: ./results
```

### 输出 / Output

```
results/
└── SAMPLE_ID/
    ├── 01_qc/            # fastp QC results
    ├── 02_dehost/        # bowtie2 host depletion
    ├── 03_kraken2/       # Kraken2 classification
    ├── 04_bracken/       # Bracken abundance files
    ├── 05_krona/         # Krona HTML chart
    └── report/
        └── SAMPLE_ID_report.html   ← 最终报告 / Final report
```

## 单独生成报告 / Re-generate Report Only

If pipeline has already run and you only want to regenerate the report:

```bash
python3 report/generate_report.py \
    --sample        SAMPLE_ID \
    --fastp-json    results/SAMPLE_ID/01_qc/SAMPLE_ID_fastp.json \
    --bowtie-log    results/SAMPLE_ID/02_dehost/SAMPLE_ID_bowtie2.log \
    --kraken-log    results/SAMPLE_ID/03_kraken2/SAMPLE_ID_kraken2.log \
    --kraken-report results/SAMPLE_ID/03_kraken2/SAMPLE_ID_kraken2.report \
    --bracken-s     results/SAMPLE_ID/04_bracken/SAMPLE_ID_bracken_S.tsv \
    --bracken-g     results/SAMPLE_ID/04_bracken/SAMPLE_ID_bracken_G.tsv \
    --krona-html    results/SAMPLE_ID/05_krona/SAMPLE_ID_krona.html \
    --output        results/SAMPLE_ID/report/SAMPLE_ID_report.html
```

## 数据库下载参考 / Database References

| 数据库 | 链接 |
|---|---|
| hg38 bowtie2 index | https://benlangmead.github.io/aws-indexes/bowtie |
| Kraken2 standard DB | https://benlangmead.github.io/aws-indexes/k2 |
| Kraken2 PlusPF DB (推荐) | https://benlangmead.github.io/aws-indexes/k2 |

## 文件结构 / File Structure

```
metagenome-pipeline/
├── pipeline.sh           # 主流程脚本
├── config.sh             # 数据库和参数配置
├── envs/
│   └── metagenome.yml    # Conda 环境定义
├── report/
│   ├── generate_report.py   # 报告生成脚本
│   ├── kraken2_to_krona.py  # Kraken2→Krona 格式转换
│   └── template.html        # Jinja2 HTML 模板
└── README.md
```
