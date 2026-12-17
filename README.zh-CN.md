# TACE-NR-Strat

**TACE Non-response Stratification and Target-Immune Therapeutic Allocation System**

[English](README.md) | **简体中文**

> 研究用原型（research prototype）。所有输出仅为基于表达谱的研究性分层标签，**不估计治疗获益，不构成临床诊断或用药建议**。  
> Research use only. No estimated treatment benefit is provided.

## 安装（Download）

```r
library(devtools)
install_github("qinglong-zhao/tace-nr-strat")
```

也可以通过 `remotes::install_github("qinglong-zhao/tace-nr-strat")` 安装。

## 示例（Example）

```r
library(TACENRStrat)

model <- load_frozen_reference()
expr  <- load_example_expression()

res <- score_expression(expr, model)
print(res)
```

安装后也可以直接读取包内数据：

```r
model <- readRDS(system.file("extdata", "Frozen_Reference.rds", package = "TACENRStrat"))
expr  <- readRDS(system.file("extdata", "Public_Example_Expression.rds", package = "TACENRStrat"))
```

## 概述

本包（`TACENRStrat`）包含一个冻结的发现队列参考模型（`Frozen_Reference.rds`）、一个公开示例表达矩阵（`Public_Example_Expression.rds`）以及单样本打分函数（`score_expression()`）。

`score_expression()` 接受一个基因级 log2 表达谱（与参考模型使用相同的检测平台与表达尺度），返回：

- 主模板（K2）与探索性模板（K3）相关性投影；
- 模板一致性（Compatible / Discordant / Unresolved）与展示亚型；
- 相关性最优值与 margin；
- LEN 耐药表达评分与 ICI 表达评分；
- 两个评分相对参考队列中位数的表达象限（LEN high/low × ICI high/low）。

参考模型元数据：TACE five-gene research prototype 2.0，基于 GSE104580 / GPL570 处理后基因级 log2 尺度数据冻结。

## 仓库结构

| 路径 | 说明 |
| --- | --- |
| `R/score_expression.R` | 打分函数 `score_expression(expression, model)` |
| `R/load_reference.R` | 辅助函数 `load_frozen_reference()` 与 `load_example_expression()` |
| `inst/extdata/Frozen_Reference.rds` | 冻结的发现队列参考模型（基因全集、中心化参数、K2/K3 质心、LEN/ICI 基因集、阈值等） |
| `inst/extdata/Public_Example_Expression.rds` | 公开示例输入：基因级 log2 表达矩阵 |
| `man/` | R 函数文档 |
| `DESCRIPTION`, `NAMESPACE` | R 包元数据与导出声明 |

## 环境要求

- R（>= 3.6.0）；包本身仅使用 base R / `stats`；
- 从 GitHub 安装需要 `devtools`（或 `remotes`）。

## 输入要求

- 数值型矩阵或带名字的数值向量；矩阵必须有行名，且不能有重复基因名；
- 必须覆盖 `model$universe` 中的全部基因，缺失基因会直接报错并返回 `no score returned`（**不做插补**）；
- 所有输入值必须为有限值（不能有 `NA` / `Inf`）；
- 基因级 log2 表达尺度与检测平台需与参考模型一致（GSE104580 / GPL570 处理后基因级 log2 尺度）；**不同平台或原始计数不可直接代入**。

## 输出列

| 列 | 说明 |
| --- | --- |
| `sample` | 样本名 |
| `primary_template` | 主模板（K2：C1 / C2） |
| `exploratory_k3_template` | 探索性模板（K3：C1 / C2a / C2b） |
| `template_compatibility` | 两个层级模板的一致性（Compatible / Discordant / Unresolved） |
| `displayed_subtype` | 嵌套后的展示亚型 |
| `k2_margin`, `k3_margin` | 最优与次优模板相关系数之差（≤ 1e-8 判为不可分辨） |
| `k2_best_correlation`, `k3_best_correlation` | 与最优模板的相关系数 |
| `LEN_resistance_expression_score` | LEN 耐药相关基因集与参考基因集的均值差 |
| `ICI_expression_score` | ICI 相关基因集 z 分数均值差（up − down） |
| `LEN_reference_median`, `ICI_reference_median` | 冻结参考队列阈值（中位数） |
| `expression_quadrant` | LEN high/low × ICI high/low 表达象限 |
| `scope` | 固定说明：`Research only; no estimated treatment benefit` |

## 方法概要

1. 校验输入矩阵并将基因对齐到冻结的 `model$universe`；
2. 使用冻结基因级中心值进行中心化，计算与 K2 / K3 质心的 Pearson 相关，取得最优模板标签；若最优与次优差值 ≤ 1e-8，则标记为不可分辨（`NA`）；
3. 按嵌套规则生成展示亚型，并判断两级模板是否一致；
4. LEN 评分：`len_genes` 与 `len_reference` 两套基因集的平均表达差；
5. ICI 评分：对 `ici_mean` / `ici_sd` 标准化后，计算 up 与 down 基因集均值差；
6. 按冻结参考队列的 LEN / ICI 中位数阈值划入四个表达象限。

## 数据来源与引用

- 参考模型来源于公开数据集 **GSE104580**（平台 **GPL570**）的处理后基因级 log2 表达数据；使用或再分发前请遵守原始数据集的许可与引用要求。
- 仓库中的 `.rds` 文件均为冻结的研究用对象，请勿在未重新验证的情况下替换或重训后继续沿用原有阈值解释。

## 免责声明 / Disclaimer

本仓库代码与模型仅用于科研与方法学研究。输出结果**不是**临床检测结果，**不用于**诊断、预后判断、治疗选择或用药决策；任何临床决策需由具备资质的医疗专业人员结合完整临床信息作出。

部分表达特征可能受版权或数据库使用条款约束，公开传播前请确认数据再分发许可。

## License

MIT（见 `LICENSE`）。
