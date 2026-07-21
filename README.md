# EvoScope: Comparative Genomics Enrichment & Visualization Toolkit

[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

**EvoScope** 是一个专为比较基因组学设计的 GO (Gene Ontology) 富集分析与多物种趋势可视化工具包。它能够从多个物种的蛋白质组数据出发，进行超几何富集检验，并生成一系列交互式可视化图表，帮助研究者直观比较不同物种在特定生物学通路中的演化趋势。

---

## 目录

- [功能概览](#功能概览)
- [安装](#安装)
- [输入数据准备](#输入数据准备)
- [快速开始](#快速开始)
- [模块详解与工作流](#模块详解与工作流)
  - [Part 1: GO 富集与避离分析](#part-1-go-富集与避离分析)
  - [Part 2: 物种趋势比例柱状图](#part-2-物种趋势比例柱状图)
  - [Part 3: 奇数比分布折线图](#part-3-奇数比分布折线图)
  - [Part 4: GO 通路层次树](#part-4-go-通路层次树)
  - [Part 5: 生物学桑基图](#part-5-生物学桑基图)
  - [Part 6: 多物种雷达图](#part-6-多物种雷达图)
  - [Part 7: 层次聚类分析](#part-7-层次聚类分析)
- [配置文件 conf.py](#配置文件-confpy)
- [一键运行完整流程](#一键运行完整流程)
- [输出文件说明](#输出文件说明)
- [常见问题](#常见问题)
- [引用](#引用)

---

## 功能概览

EvoScope 包含 7 个核心分析模块，覆盖从原始数据到最终可视化的完整流程：

| 模块 | 功能 | 输出格式 |
|------|------|----------|
| **Part 1** | GO 富集/避离超几何检验 + 富集评分 (ES) | CSV |
| **Part 2** | 各物种 enrichment/avoidance 趋势比例柱状图 | HTML (交互式) |
| **Part 3** | 各物种 Odd Ratio 分布折线图 | HTML (交互式) |
| **Part 4** | 基于分类层级的 GO 通路树形图 | HTML / PNG |
| **Part 5** | 物种分类层级间基因流动的桑基图 | HTML (交互式) |
| **Part 6** | 多物种多 GO term 雷达图 | HTML (交互式) |
| **Part 7** | 基于 GO 富集模式的物种层次聚类 | PDF |

---

## 安装

### 环境要求

- Python >= 3.8
- 操作系统: Linux / macOS / Windows (WSL 推荐)

### 从源码安装

```bash
# 克隆仓库
git clone https://github.com/yourusername/evoscope.git
cd evoscope

# 创建虚拟环境 (推荐)
python -m venv venv
source venv/bin/activate  # Linux/macOS
# venv\Scripts\activate  # Windows

# 安装依赖
pip install -r requirements.txt

# 安装 EvoScope 包
pip install -e .
```

### 依赖列表

| 包名 | 版本 | 用途 |
|------|------|------|
| biopython | >=1.81 | FASTA 文件解析 |
| numpy | >=1.24.0 | 数值计算 |
| pandas | >=2.0.0 | 数据处理 |
| pyecharts | >=2.0.0 | 交互式可视化 |
| scipy | >=1.10.0 | 超几何分布检验 |
| scikit-learn | >=1.3.0 | 数据标准化 |
| matplotlib | >=3.7.0 | 静态图表绘制 |
| tqdm | >=4.65.0 | 进度条显示 |

---

## 输入数据准备

在开始分析之前，你需要准备以下 4 类输入文件：

### 1. 物种蛋白质 FASTA 文件 (`pep/` 目录)

每个物种一个 `.fasta` 文件，文件名即为物种名（不含扩展名）。

```
pep/
├── Arabidopsis_thaliana.fasta
├── Oryza_sativa.fasta
├── Zea_mays.fasta
└── ...
```

FASTA 格式示例：

```fasta
>AT1G01010.1 | NAC domain containing protein 1
MAFSGSKSSLFPLHPSAASSVPRPIVTSEA...
>AT1G01020.1 | ARV1 family protein
MVSKIVKQLLQDSIIVSDSNRLVLSDC...
```

**注意**：基因 ID 必须取 `>` 后第一个空格前的字符串（如 `AT1G01010.1`），该 ID 需与注释文件中的 `query` 列严格匹配。

### 2. EggNOG 注释文件 (`eggnog/merge.emapper.annotations`)

由 [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper) 生成的注释结果文件。文件以 `##` 开头的行为注释，以单个 `#` 开头的行为表头，后续为数据行。

**关键列说明**：

| 列名 | 说明 | EvoScope 中使用 |
|------|------|----------------|
| `query` | 基因/蛋白质 ID | ✅ 必需 |
| `GOs` | GO 注释（多个以逗号分隔） | ✅ 默认分析列 |
| `KEGG_ko` | KEGG 同源基因 | 可选 |
| `Description` | 功能描述 | 可选 |

示例片段：

```
## eggNOG-mapper v2.1.12
#query   seed_ortholog   evalue  score   eggNOG_OGs      ...     GOs     KEGG_ko Description
AT1G01010.1     3702.AT1G01010.1        1.8e-289        802.0   ...     GO:0005634,GO:0006355,GO:0003677    ko:K09286       NAC domain containing protein 1
AT1G01020.1     3702.AT1G01020.1        4.1e-245        686.5   ...     GO:0005829,GO:0006629,GO:0016021    ko:K15003       ARV1 family protein
```

### 3. 物种分类信息表 (`info_datadownload.tsv`)

TSV 格式文件，定义物种的分类层级关系。**必须包含以下列**：

| 列名 | 说明 | 示例 |
|------|------|------|
| `species` | 物种名（必须与 FASTA 文件名一致） | `Arabidopsis_thaliana` |
| `family_e_1` | 第一级分类（如：目 Order） | `Brassicales` |
| `family_e_2` | 第二级分类（如：科 Family） | `Brassicaceae` |
| `family_e_3` | 第三级分类（如：属 Genus） | `Arabidopsis` |

可选列：

| 列名 | 说明 |
|------|------|
| `中文名` | 物种中文名（用于 Sankey 图） |
| `family_1` | 第一级分类中文名 |
| `family_2` | 第二级分类中文名 |
| `family_3` | 第三级分类中文名 |
| `分类` | 分类备注 |

### 4. GO 本体文件 (`go-basic.obo`)

从 [Gene Ontology 官网](http://geneontology.org/docs/download-ontology/) 下载的 OBO 格式本体文件，用于将 GO ID 映射为可读的 GO term 名称。

```bash
wget http://purl.obolibrary.org/obo/go/go-basic.obo
```

### 可选：目标 GO Term 列表 (`GO_term.txt`)

每行一个 GO term 名称（用于 Part 6 雷达图）：

```
lignin metabolic process
flavonoid biosynthetic process
response to oxidative stress
```

### 可选：目标物种列表 (`species_term.txt`)

每行一个物种名（用于 Part 6 雷达图）：

```
Arabidopsis_thaliana
Oryza_sativa
Zea_mays
```

---

## 快速开始

### 单步运行

```bash
# Part 1: 富集分析
python -m evoscope.part1_enrichment_analysis \
  --anno eggnog/merge.emapper.annotations \
  --folder_path pep \
  --species_family info_datadownload.tsv \
  --column GOs

# Part 2: 趋势比例柱状图
python -m evoscope.part2_species_trend_bar --path result

# Part 3: Odd Ratio 分布
python -m evoscope.part3_species_trend_line --path result

# Part 4: GO 通路树
python -m evoscope.part4_pathway_tree \
  --path result \
  --obo go-basic.obo \
  --species_info info_datadownload.tsv \
  --go_term "lignin metabolic process"

# Part 5: 桑基图
python -m evoscope.part5_sankey_diagram \
  --path result \
  --obo go-basic.obo \
  --species_info info_datadownload.tsv \
  --go_term "lignin metabolic process"

# Part 6: 雷达图
python -m evoscope.part6_radar_plot \
  --path result \
  --go_term GO_term.txt \
  --species_term species_term.txt \
  --output radar_output.html

# Part 7: 层次聚类
python -m evoscope.part7_hierarchical_clustering \
  --path result \
  --batch species \
  --n_colors 16
```

### 一键运行全部

```bash
python -m evoscope.run_pipeline \
  --anno eggnog/merge.emapper.annotations \
  --folder_path pep \
  --species_family info_datadownload.tsv \
  --obo go-basic.obo \
  --go_term_name "lignin metabolic process" \
  --go_term_file GO_term.txt \
  --species_term_file species_term.txt
```

---

## 模块详解与工作流

### Part 1: GO 富集与避离分析

**脚本**: `part1_enrichment_analysis.py`

**功能**: 这是整个流程的核心分析模块。它执行以下操作：

1. **读取 FASTA 文件**：从 `pep/` 目录中读取所有物种的蛋白质序列，提取基因 ID。
2. **合并物种分类信息**：将基因 ID 与 `info_datadownload.tsv` 中的分类层级关联。
3. **读取注释数据**：解析 EggNOG 注释文件，提取基因与 GO term 的对应关系。
4. **生成分组 GO 表**：按 `family_e_1`, `family_e_2`, `family_e_3`, `species` 四个层级分别生成 GO 统计表。
5. **超几何检验**：对每个分组中的每个 GO term，计算：
   - **富集 (enrichment)**：该 GO term 在目标组中的出现频率是否显著高于背景
   - **避离 (avoidance)**：该 GO term 在目标组中的出现频率是否显著低于背景
   - **不显著 (not significant)**：无显著差异
6. **计算富集评分 (ES)**：综合 p 值、Odds Ratio 和基因支持数计算加权评分。

**统计方法**: 超几何分布检验

```
背景基因总数: N
背景中该 GO term 关联的基因数: M
目标组的基因总数: n
目标组中该 GO term 关联的基因数: m

富集 p 值 = P(X >= m)   (右尾检验)
避离 p 值 = P(X <= m)   (左尾检验)
Odd Ratio = (m/n) / (M/N)
```

**富集评分 (ES) 公式**:

```
Sp     = -log10(p_enrichment + ε)                    # 显著性得分
SOR    = log2(Odd Ratio + ε)                         # 比值比得分
Sg     = log2(m + 1) / log2(max(m) + 1)              # 基因支持得分

ES     = wp × Sp_norm + wOR × SOR_norm + wg × Sg     # 综合富集评分
ES*    = Sp × SOR × log2(m + 1)                      # 简化评分
```

默认权重：`wp=0.5, wOR=0.3, wg=0.2`

**命令行参数**:

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `--anno` | `eggnog/merge.emapper.annotations` | 注释文件路径 |
| `--folder_path` | `pep` | FASTA 文件目录 |
| `--species_family` | `info_datadownload.tsv` | 物种分类文件 |
| `--column` | `GOs` | GO 注释列名 |
| `--wp` | `0.5` | 显著性得分权重 |
| `--wOR` | `0.3` | Odds Ratio 权重 |
| `--wg` | `0.2` | 基因支持数权重 |

**输出文件**:

```
result/
├── family_e_1/
│   └── test.csv          # family_e_1 层级的富集结果
├── family_e_2/
│   └── test.csv
├── family_e_3/
│   └── test.csv
├── species/
│   └── test.csv          # 物种层级的富集结果 (Part 2-7 的输入)
├── family_e_1.csv        # GO 统计中间文件
├── family_e_2.csv
├── family_e_3.csv
└── species.csv
```

`test.csv` 列说明：

| 列名 | 说明 |
|------|------|
| `species` | 分组/物种名 |
| `GO_term` | GO ID (如 GO:0009809) |
| `N_total_genes` | 背景基因总数 |
| `M_total_genes` | 背景中该 GO 关联基因数 |
| `n_species_genes` | 目标组基因总数 |
| `m_species_genes` | 目标组中该 GO 关联基因数 |
| `p_enrichment` | 富集 p 值 |
| `p_avoidance` | 避离 p 值 |
| `trend` | 判定结果: enrichment / avoidance / not significant |
| `Expectation` | 期望基因数 |
| `Odd ratio` | 比值比 |
| `Sp` / `Sp_norm` | 显著性原始分 / 归一化分 |
| `SOR` / `SOR_norm` | OR 原始分 / 归一化分 |
| `Sg` | 基因支持分 |
| `ES` | 综合富集评分 |
| `ES_star` | 简化富集评分 |

---

### Part 2: 物种趋势比例柱状图

**脚本**: `part2_species_trend_bar.py`

**功能**: 读取 Part 1 的物种层级结果，统计每个物种中 `enrichment` / `avoidance` / `not significant` 三种趋势的数量和比例，生成交互式 HTML 柱状图。

**图表特征**:
- 左 Y 轴：GO term 数量（柱状）
- 右 Y 轴：比例（橙色柱状）
- 三个子图分别展示 avoidance、not significant、enrichment
- 支持拖拽布局
- 可导出 PNG（白色背景，3x 分辨率）

**命令行参数**:

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `--path` | `result` | 结果根目录 |

**输出**: `result/species_trend_three_modules_with_ratio.html`

---

### Part 3: 奇数比分布折线图

**脚本**: `part3_species_trend_line.py`

**功能**: 分析各物种 Odd Ratio 的分布特征。将 Odd Ratio 按 0.1 为间隔分箱（0~5.0 以及 >5.0），统计每个区间内的 GO term 数量，生成面积填充折线图。

**同时输出**: `result/species_odd_ratio_distribution_table.csv` — 可用于进一步统计分析的分布表。

**图表特征**:
- 每条线代表一个物种
- X 轴：Odd Ratio 区间
- Y 轴：频数
- 支持数据缩放、还原、视图切换

**命令行参数**:

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `--path` | `result` | 结果根目录 |

**输出**: `result/species_odd_ratio_distribution_white.html`

---

### Part 4: GO 通路层次树

**脚本**: `part4_pathway_tree.py`

**功能**: 针对特定的 GO term（如 "lignin metabolic process"），以该 term 在所有物种中的 `p_avoidance` 值作为节点值，构建从总节点 → 目 → 科 → 属 → 物种的层级树形图。

**节点颜色规则**:
- `p_avoidance > 0.5`：红色渐变（越红表示越显著富集）
- `p_avoidance < 0.5`：蓝色渐变（越蓝表示越显著避离）
- `p_avoidance ≈ 0.5`：灰色（不显著）

**连线颜色规则**:
- 子节点 > 父节点：红色（趋势增强）
- 子节点 < 父节点：蓝色（趋势减弱）
- 差异很小：灰色

**命令行参数**:

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `--path` | `result` | 结果根目录 |
| `--obo` | `go-basic.obo` | GO OBO 文件 |
| `--species_info` | `info_datadownload.tsv` | 物种分类文件 |
| `--go_term` | `lignin metabolic process` | 目标 GO term 名称 |

**输出**:
- `tree_result/(目标GO)_hierarchical_tree.html`
- `tree_result/(目标GO)_hierarchical_tree.png`（需安装 snapshot-selenium）

---

### Part 5: 生物学桑基图

**脚本**: `part5_sankey_diagram.py`

**功能**: 与 Part 4 类似，但使用桑基图（Sankey Diagram）展示特定 GO term 下，基因数量从目 (Order) → 科 (Family) → 属 (Genus) → 种 (Species) 的流动关系。连线的宽度正比于流经该路径的基因数量。

**命令行参数**:

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `--path` | `result` | 结果根目录 |
| `--obo` | `go-basic.obo` | GO OBO 文件 |
| `--species_info` | `info_datadownload.tsv` | 物种分类文件 |
| `--go_term` | `lignin metabolic process` | 目标 GO term 名称 |

**输出**:
- `sankey_result/(目标GO)_biology_sankey.html`
- `species.tsv`（中间文件）

---

### Part 6: 多物种雷达图

**脚本**: `part6_radar_plot.py`

**功能**: 选择多个 GO term 和多个物种，以 `p_avoidance` 值作为雷达图的维度值，直观比较不同物种在多个生物学通路中的富集/避离模式。

**适用场景**:
- 比较关键物种在核心代谢通路中的表现
- 快速识别物种特异性的通路富集模式

**命令行参数**:

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `--path` | `result` | 结果根目录 |
| `--go_term` | `GO_term.txt` | GO term 列表文件 |
| `--species_term` | `species_term.txt` | 物种列表文件 |
| `--output` | `radar_output.html` | 输出 HTML 文件名 |

**输出**: `radar_output.html`

---

### Part 7: 层次聚类分析

**脚本**: `part7_hierarchical_clustering.py`

**功能**: 以物种为列、GO term 为行、`p_enrichment` 为值构建矩阵，对每个物种的 p 值向量进行标准化后，使用 Ward 方法进行层次聚类，生成树状图 (Dendrogram)。

**统计方法**:
- 标准化：`StandardScaler`（按物种方向 z-score 标准化）
- 聚类方法：`Ward` 最小方差法
- 颜色：根据指定聚类数自动从 `tab20` 调色板选取

**命令行参数**:

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `--path` | `result` | 结果根目录 |
| `--batch` | `species` | 分析层级 (species / family_e_1 / family_e_2 / family_e_3) |
| `--n_colors` | `16` | 聚类颜色数 (最大 32) |

**输出**: `result/{batch}/dendrogram.pdf`

---

## 配置文件 conf.py

EvoScope 的所有默认参数集中在 `src/evoscope/conf.py` 中。你可以直接修改该文件，或在命令行中使用参数覆盖。

```python
from evoscope.conf import Config

# 查看所有默认配置
print(Config.RESULT_DIR)        # "result"
print(Config.ES_WEIGHTS)        # {"wp": 0.5, "wOR": 0.3, "wg": 0.2}
print(Config.HYPERGEOM_ALPHA)   # 0.05

# 创建输出目录
Config.ensure_dirs()
```

**重要配置项**:

| 配置项 | 默认值 | 说明 |
|--------|--------|------|
| `RESULT_DIR` | `"result"` | 结果输出目录 |
| `ANNOTATION_FILE` | `"eggnog/merge.emapper.annotations"` | 注释文件路径 |
| `FASTA_DIR` | `"pep"` | FASTA 目录 |
| `SPECIES_INFO` | `"info_datadownload.tsv"` | 物种分类文件 |
| `GO_COLUMN` | `"GOs"` | GO 注释列 |
| `OBO_FILE` | `"go-basic.obo"` | GO 本体文件 |
| `ES_WEIGHTS` | `{"wp": 0.5, ...}` | 富集评分权重 |
| `HYPERGEOM_ALPHA` | `0.05` | 显著性阈值 |
| `CHUNK_SIZE` | `10000` | 大文件分块处理大小 |

---

## 一键运行完整流程

`run_pipeline.py` 封装了 Part 1-7 的完整调用链，自动按顺序执行所有步骤。

```bash
python -m evoscope.run_pipeline \
  --anno eggnog/merge.emapper.annotations \
  --folder_path pep \
  --species_family info_datadownload.tsv \
  --column GOs \
  --obo go-basic.obo \
  --species_info info_datadownload.tsv \
  --go_term_name "lignin metabolic process" \
  --go_term_file GO_term.txt \
  --species_term_file species_term.txt \
  --radar_output radar_output.html \
  --hier_batch species \
  --hier_n_colors 16
```

**参数与 Part 1-7 的对应关系**:

| run_pipeline 参数 | 对应模块 | 原脚本参数 |
|-------------------|----------|------------|
| `--anno` | Part 1 | `--anno` |
| `--folder_path` | Part 1 | `--folder_path` |
| `--species_family` | Part 1 | `--species_family` |
| `--column` | Part 1 | `--column` |
| `--obo` | Part 4, 5 | `--obo` |
| `--species_info` | Part 4, 5 | `--species_info` |
| `--go_term_name` | Part 4, 5 | `--go_term` |
| `--go_term_file` | Part 6 | `--go_term` |
| `--species_term_file` | Part 6 | `--species_term` |
| `--radar_output` | Part 6 | `--output` |
| `--hier_batch` | Part 7 | `--batch` |
| `--hier_n_colors` | Part 7 | `--n_colors` |

---

## 输出文件说明

运行完整流程后，项目目录结构如下：

```
project/
├── result/                           # 核心分析结果
│   ├── family_e_1/
│   │   └── test.csv                  # family_e_1 富集结果
│   ├── family_e_2/
│   │   └── test.csv
│   ├── family_e_3/
│   │   └── test.csv
│   ├── species/
│   │   ├── test.csv                  # 物种富集结果
│   │   └── dendrogram.pdf            # 层次聚类树状图
│   ├── species_trend_three_modules_with_ratio.html    # Part 2
│   ├── species_odd_ratio_distribution_white.html      # Part 3
│   └── species_odd_ratio_distribution_table.csv       # Part 3 数据表
│
├── tree_result/
│   └── (lignin metabolic process)_hierarchical_tree.html   # Part 4
│
├── sankey_result/
│   └── (lignin metabolic process)_biology_sankey.html      # Part 5
│
├── radar_output.html                 # Part 6 雷达图
│
├── merged_df.tsv                     # Part 1 中间文件
└── species.tsv                       # Part 5 中间文件
```

---

## 常见问题

### Q1: Part 1 运行速度很慢怎么办？

**A**: Part 1 的超几何检验需要遍历每个分组中的每个 GO term，计算量较大。可以通过以下方式优化：
- 确保安装了 `tqdm` 以查看进度
- 减少物种数量或 GO term 数量（过滤低频次 GO）
- 使用更高性能的 CPU 或并行计算版本（未来版本将支持）

### Q2: 如何更改富集评分的权重？

**A**: 两种方式：
1. 命令行参数：`--wp 0.6 --wOR 0.2 --wg 0.2`
2. 修改 `conf.py` 中的 `ES_WEIGHTS`

### Q3: Part 4/5 中的 GO term 名称不匹配怎么办？

**A**: 确保：
1. `go-basic.obo` 文件已正确下载
2. `--go_term` 参数中的名称与 OBO 文件中的 `name` 字段完全一致（区分大小写）
3. 该 GO term 确实存在于你的注释数据中

### Q4: 如何分析 KEGG 通路而不是 GO？

**A**: 将 `--column` 参数改为注释文件中的 KEGG 列名（如 `--column KEGG_ko`），同时需要提供 KEGG 通路的本体映射文件替代 `go-basic.obo`。

### Q5: 如何为更多或更少的分类层级做分析？

**A**: 修改 `conf.py` 中的 `FAMILY_COLUMNS` 列表，并确保 `info_datadownload.tsv` 包含相应的列。注意 Part 4/5 的层级逻辑（总节点 → family_e_1 → family_e_2 → family_e_3 → species）是固定的，修改需同步调整相关脚本。

---

## 引用

如果您在研究中使用了 EvoScope，请引用：

```bibtex
@software{evoscope2024,
  title = {EvoScope: Comparative Genomics Enrichment and Visualization Toolkit},
  author = {EvoScope Team},
  year = {2024},
  url = {https://github.com/yourusername/evoscope}
}
```

---

## 许可

本项目采用 [MIT License](LICENSE) 开源许可。

---

## 联系方式

如有问题或建议，欢迎提交 [Issue](https://github.com/yourusername/evoscope/issues) 或 [Pull Request](https://github.com/yourusername/evoscope/pulls)。
