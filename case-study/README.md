# 真实文献复现：马铃薯叶片离子组

本案例使用自建的 [`soil-tree-nutrient-analysis`](../SKILL.md) Skill，复现真实已发表研究：

> Coulibali Z, Cambouris AN, Parent S-É. **Cultivar-specific nutritional status of potato (*Solanum tuberosum* L.) crops.**
>
> *PLOS ONE* 15(3): e0230458 (2020).
>
> DOI: [10.1371/journal.pone.0230458](https://doi.org/10.1371/journal.pone.0230458)

在线交互报告：[https://guoyy-2026.github.io/digitalskill/](https://guoyy-2026.github.io/digitalskill/)

## 为什么选择这篇论文

1. PLOS 支持信息 S1 真实公开了 12,991 × 26 的样本级原始 CSV，不是只有均值或图片。
2. 原文围绕 N、P、K、Ca、Mg 与填充值构成的六部分叶片离子组，直接使用 CLR、Aitchison 距离和组成扰动。
3. 作者以 MIT 许可公开了 R 代码、插补结果、聚类数据、模型输出和结果表，便于逐项核验。
4. 与自建 Skill 的组成数据分析、排序、置换检验和结论边界高度一致。

## 数据来源与许可

- 原始数据：[PLOS S1 CSV](https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0230458.s001)
- 本地保存路径：[`data/pone.0230458.s001.csv`](data/pone.0230458.s001.csv)
- 原文代码仓库：[rgoals/2019_Potatocrop-nutritional-status](https://github.com/rgoals/2019_Potatocrop-nutritional-status)
- 对照代码提交：`f1199ecb127896dfd1688ca74e27f6213c60167c`
- 作者仓库许可：[MIT](source/author-repro/LICENSE)
- 论文全文与支持文件保存在 [`source/`](source/)。

## 分析设计

### 独立复现部分

1. 统计五元素缺失组合，并按原文规则对缺失不超过 3 项的记录执行 Aitchison-KNN 插补（`k=6`，随机种子 `628125`）。
2. 用 `Fv = 100 - (N + P + K + Ca + Mg)` 闭合为六部分组成，计算 CLR；校验 `vegan::decostand(method="rclr")` 与原文 CLR 的等价性。
3. 按品种计算可销售产量 65% 分位数，划分高产 `HY` 与低产 `LY`。
4. 筛选盛花初期 10%、完整离子组并排除试验 2 的记录，得到论文分析集。
5. 对高产品种样本执行 `sign1` 多变量离群点审计（`qcrit=0.975`，仅品种样本数 ≥20）。
6. 复现品种 CLR 中位数、S2/S3 对照、DBSCAN（`eps=0.3`, `minPts=5`）与 PCA。
7. 使用作者公开模型输出审计 true negatives 和扰动示例，并将模型输出与论文正文的差异标为来源版本差异。

### 自建 Skill 扩展部分

原文没有报告成熟期分组的 PERMANOVA。案例按照 [`SKILL.md`](../SKILL.md) 的规则增加：

- `vegan::vegdist(method="robust.aitchison")`；
- 以 47 个高产期品种中心为独立单元、`Maturity5` 为分组的 `adonis2()`，避免把试验内重复样本当作独立观测；
- `betadisper()` 与 `permutest()`；
- 固定随机种子 `20261214`，999 次置换。

数据中没有独立土壤或环境协变量块，因此没有虚构 `varpart()` 或 `envfit()` 结果。

## 关键复现结果

### 与原文或作者公开基准一致

- 原始数据 12,991 行；插补后保留 8,131 行；论文分析集 3,382 条、47 个品种。
- 高产样本 1,334 条；多变量离群点 144 条；剩余 1,190 条。
- Aitchison-KNN 插补与作者公开中间结果最大绝对差为 0。
- CLR 与作者公开坐标最大绝对差约 `10^-15`；严格正值子集上 `vegan::rclr` 与原文 CLR 等价。
- 47 个品种高产样本的 CLR 中位数与作者 S2/基准表一致。
- DBSCAN 检测到 33 个品种组成的 1 个非噪声簇和 14 个噪声品种，没有形成多个可分区。
- PCA 前两轴解释率为 39.34% 与 31.73%，累计 71.07%；PC1 主要由 K 与 Mg 反向驱动，PC2 主要由 P 与 Ca 反向驱动。

### 明确保留的来源版本差异

论文正文与作者当前公开仓库的数据版本存在以下不一致：

| 项目 | 论文正文 | 作者当前公开输出 |
| --- | ---: | ---: |
| 分析集试验编号数 | 151 | 201 |
| 低产组平均可销售产量 | 24.8 Mg ha⁻¹ | 25.8 Mg ha⁻¹ |
| kNN true negatives | 783 | 778 |
| 扰动示例 Aitchison 距离 | 1.135 | 1.346 |

因此，本案例没有把模型依赖的扰动示例伪装成精确一致；原始论文数值、当前公开输出与独立重算结果均在 [`results/reproduction_checklist.csv`](results/reproduction_checklist.csv) 中列明。

### Skill 扩展结果

- 成熟期 PERMANOVA：`R² = 0.0989`，`F = 1.15`，`p = 0.313`。
- 组内离散度检验：`F = 0.33`，`p = 0.867`。
- 解释：以品种中心为独立单元时，没有发现成熟期类别之间的组成中心或组内离散度差异，与原文未发现明确品种聚类结构的结论一致。阴性结果不是“证明无差异”的充分证据，也不能据此给出元素缺乏或施肥建议。

## 如何复跑

需要 R 4.6 或兼容版本。在 `case-study/` 目录运行：

```powershell
Rscript scripts/install_dependencies.R
Rscript scripts/reproduce_potato_study.R
Rscript scripts/build_web_data.R
```

如使用国内 CRAN 镜像：

```powershell
$env:CRAN_MIRROR = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"
Rscript scripts/install_dependencies.R
```

脚本会重新执行插补、统计检验和绘图，预计需要数分钟。`build_web_data.R` 只从已保存结果重建网页数据包，不重复耗时计算。

## 目录

```text
case-study/
├── README.md
├── WORKFLOW_LOG.md
├── data/
│   └── pone.0230458.s001.csv
├── source/
│   ├── pone.0230458.xml / .pdf / s002.docx / s003.docx
│   └── author-repro/
├── scripts/
│   ├── install_dependencies.R
│   ├── reproduce_potato_study.R
│   └── build_web_data.R
└── results/
    ├── figures/
    ├── reproduction_checklist.csv
    ├── reproduction_summary.json
    ├── analysis_manifest.txt
    └── sessionInfo.txt
```

## 结论边界

本复现验证的是软件流程、数据预处理、组成几何和原文明确报告的离子组统计结果。它不使用真实云南芒果数据，也不提供 DRIS/CND、元素临界值、养分缺乏诊断或施肥推荐。
