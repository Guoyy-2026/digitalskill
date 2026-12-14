# 2026-12-14 工作笔记：土壤与树体养分分析技能

## 1. 今日目标

围绕云南怒江流域芒果土壤与树体养分数据分析，整理方法学资源，创建可复用的 Codex 技能，并在没有真实项目数据的情况下，使用 `vegan` 官方示例数据完成整套演示流程和官方复现验证。

本日成果最终部署在仓库根目录：

- 技能入口：[SKILL.md](../../SKILL.md)
- 完整工作流说明：[references/workflow.md](../../references/workflow.md)
- 官方方法映射：[references/vegan-official-method-map.md](../../references/vegan-official-method-map.md)
- 一键分析脚本：[scripts/analyze_nutrients.R](../../scripts/analyze_nutrients.R)
- 官方示例验证脚本：[scripts/verify_vegan_examples.R](../../scripts/verify_vegan_examples.R)

## 2. 资料与方法学结论

### 区域和芒果营养诊断资料

- `T/YNRZ 010—2022《怒江流域芒果栽培技术规程》`：适合提供怒江流域的种植、土壤和水肥管理背景，但不能代替检测标准和区域营养标准。
- 康专苗等，2017，《帕拉英达芒果叶片养分变化规律及营养诊断》：云南保山连续三年数据，提出在当地每年 1 月采集第 1 蓬叶进行营养诊断，并给出 N、P、K、Ca、Mg、S 的参考范围。其采样时期设计值得借鉴，但不能不加验证地移植到其他品种或海拔。
- 黄超等，2022，`Nutritional Diagnosis of the Mineral Elements in Tainong Mango Leaves during Flowering in Karst Areas`：同时分析土壤和叶片，比较 DRIS、M-DRIS 和 DOP，是土壤—叶片联合诊断的实用范例。
- Walworth & Sumner，1987；Parent & Dafir，1992；Parent 等，2013、2019、2025：构成 DRIS、CND、clr/ilr 和组成数据分析的核心方法学文献链。
- Politi 等，2013；Tullio & Rozane，2022：提供芒果 DRIS 与 CND 比较及区域标准建立与验证的直接案例。

### 采样、检测和数据管理

- `GB/T 36197—2018`：土壤采样技术指南。
- 第三次全国土壤普查技术规程规范（修订版）：包括外业调查、样品制备与检测、全程质量控制、数据库和专题图编制。
- `LY/T 1268—2026`：森林植物及凋落物化学指标测定，2026 年实施并替代多项 1999 年旧标准。
- FAO《植物营养分析实验室指南》和 GLOSOLAN SOP：适合构建样品前处理、分析和 QA/QC 记录。
- Springer Nature 的 ICP 多元素植物组织分析 protocol：适合 ICP-OES/ICP-MS 消解和多元素测定。

### 统计与可重复分析

- Zuur 等，2010：数据探索 protocol，用于检查缺失、离群值、共线性、方差异质和变量关系。
- Harrison 等，2018：混合效应模型与多模型推断，用于处理果园、树、年份和重复采样造成的嵌套结构。
- 组成数据应进行 clr/ilr 或稳健 Aitchison 分析，避免直接对原始多元素浓度做普通 PCA/相关而产生伪相关。
- DRIS/CND 的参照群体必须按品种、生育期、树龄、管理方式和区域高产园重新建立；其他产区的适宜范围不能直接照搬。

## 3. 已创建并验证的 Codex 技能

技能名称：`soil-tree-nutrient-analysis`

个人安装位置：

`C:\Users\116机房教师端\.codex\skills\soil-tree-nutrient-analysis`

覆盖流程：

1. 样本 ID、单位、分类变量和数值变量检查。
2. 缺失、零值、负值、常量列和样本自由度审计。
3. `rclr` 稳健中心对数比转换。
4. 稳健 Aitchison 距离。
5. PCA、约束 RDA、环境变量拟合。
6. PERMANOVA 与组内离散度检验。
7. 土壤和协变量块的调整变异分解。
8. 排序图、碎石图、箱线图和离散度图。
9. 自动生成清洗审计、结果表、RDS 对象和受限研究结论。

重要边界：`vegan` 不提供 DRIS、CND、临界营养范围或施肥推荐。技能会明确禁止把排序结果直接解释为养分缺乏、过量或因果效应。

## 4. 官方文档与示例数据

- `vegan` 文档网站：https://vegandevs.github.io/vegan/
- GitHub 源码：https://github.com/vegandevs/vegan
- 克隆的 `gh-pages` 文档提交：`67dddb1721ccdb59216794dec0d8312c886e77a2`
- 对应开发源码提交：`29d863aa0995c0d563dabffd55a72d1dffe5044d`
- 本地实际执行版本：CRAN `vegan 2.7-8`

由于当前项目没有真实芒果数据，演示使用：

- `dune`：20 个样地、30 个物种的覆盖度矩阵，仅作为多变量响应矩阵的结构替代物。
- `dune.env`：A1 土层厚度、Moisture、Management、Use、Manure。
- `varespec` 和 `varechem`：官方组成转换、CCA 和环境拟合示例。
- `mite`、`mite.env`、`mite.pcnm`：官方变异分解示例。

`dune` 不是树体养分数据，因此演示结果不能解释为芒果营养诊断结论。

## 5. 完整分析流程结果

### 预处理和数据探索

- 20 个完整样本，0 个剔除。
- 响应矩阵 30 列、600 个单元，其中 403 个零值（67.17%）。
- 使用 `decostand(method = "rclr", impute = TRUE)`。
- 使用 `vegdist(method = "robust.aitchison")`。
- 随机种子：20261214；置换次数：999。
- PCA：PC1 解释 55.43%，PC2 解释 26.63%，累计 82.06%。
- 稳健 Aitchison 距离与“rclr + 欧氏距离”的最大绝对差为 0。

### 约束排序

约束变量：A1、Moisture、Use、Manure。

- 整体约束 RDA：调整 R² = 0.3800，F = 2.1645，p = 0.0350。
- Moisture：F = 2.9410，p = 0.0230。
- A1：F = 0.5897，p = 0.6090。
- Use：F = 0.3839，p = 0.8970。
- Manure：F = 1.5299，p = 0.1830。

### Management 分组

- PERMANOVA：F = 2.3528，R² = 0.3061，p = 0.0400。
- 组内离散度检验：p = 0.1020。
- 当前结果支持 Management 分组与多变量响应中心相关；没有明显离散度差异证据。

### 变异分解

- A1 调整唯一解释：-2.54%。负值表示惩罚模型复杂度后没有可辨识的独立增量贡献，不能改写为正效应。
- Moisture/Use/Manure 协变量块调整唯一解释：25.27%。
- 两块共享调整解释：15.27%。
- 残差：62.00%。

### 排序空间环境关联

经 Benjamini-Hochberg 多重校正：

| 变量 | R² | 原始 p | BH 调整 p |
|---|---:|---:|---:|
| Moisture | 0.38765 | 0.009 | 0.024 |
| A1 | 0.36917 | 0.012 | 0.024 |
| Manure | 0.19208 | 0.559 | 0.631 |
| Use | 0.07192 | 0.631 | 0.631 |

## 6. 官方文档复现比较

完整报告：[analysis/official_reproduction/official_reproduction_report.md](analysis/official_reproduction/official_reproduction_report.md)

比较结果：

- 30 项与官方保存输出可比较的确定性指标全部通过。
- 0 项失败。
- 4/4 项固定种子重复运行完全一致。
- `adonis2`、`betadisper`、`varpart` 的平方和、R²、F、距离和调整解释比例与官方结果一致。

### 已知版本差异

1. 克隆文档对应开发版 `vegan 2.8-0`，本地实际执行的是 CRAN `2.7-8`。
2. CCA 的显示汇总值一致，但首个非约束特征值在开发文档中为 0.3834，在 2.7-8 中为 0.2758。该差异以 `VERSION_DIFFERENCE` 明确保留，没有伪装成通过。
3. 稳定版 `adonis2()` 默认输出整体模型，复现时显式指定 `by = "terms"`，从而与开发文档中的逐项表一致。
4. 官方保存输出没有记录随机种子，因此历史置换 p 值不能逐位比较；固定种子后重复运行完全一致。

## 7. 有证据支持的演示结论

1. 官方组成转换、稳健 Aitchison 距离和变异分解流程能够被复现。
2. Management 与演示响应矩阵的多变量中心相关。
3. Moisture 具有约束 RDA 边际关联，并和 A1 在 PCA 排序空间中相关。
4. Moisture/Use/Manure 协变量块提供了调整后的独立解释；A1 单独没有可辨识增量贡献。
5. 上述结论仅属于软件示例数据，不能转换为芒果营养或施肥结论。

## 8. 不能支持的结论

- 不能判断芒果元素缺乏、过量或限制顺序。
- 不能给出施肥量。
- 不能把排序或 PERMANOVA 关联解释为因果效应。
- 不能把 `dune` 物种覆盖度结果写成树体养分结果。
- 不能声称 `vegan` 原生提供 DRIS/CND。

## 9. 报告和证据文件

- 中文总报告：[analysis/final_report.md](analysis/final_report.md)
- 自包含 HTML 报告：[analysis/final_report.html](analysis/final_report.html)
- 技能原始输出：[analysis/skill_workflow_results/nutrient_run_20261214_172040/analysis_report.md](analysis/skill_workflow_results/nutrient_run_20261214_172040/analysis_report.md)
- 官方复现对比表：[analysis/official_reproduction/official_example_comparison.csv](analysis/official_reproduction/official_example_comparison.csv)
- 固定种子重复性表：[analysis/official_reproduction/fixed_seed_reproducibility.csv](analysis/official_reproduction/fixed_seed_reproducibility.csv)
- 方法清单：[analysis/skill_workflow_results/nutrient_run_20261214_172040/analysis_manifest.txt](analysis/skill_workflow_results/nutrient_run_20261214_172040/analysis_manifest.txt)
- R 会话信息：[analysis/skill_workflow_results/nutrient_run_20261214_172040/sessionInfo.txt](analysis/skill_workflow_results/nutrient_run_20261214_172040/sessionInfo.txt)

## 10. 本次修复

- 修复稳定版 `vegan 2.7-8` 单变量 `envfit` 置换 p 值没有名称时的兼容性问题。
- 修正技能中克隆文档根目录的路径说明。
- 上述修复已同步到个人技能目录，并随本次笔记部署到仓库。
