# 土壤与树体养分分析技能：官方示例完整流程与复现报告

## 1. 数据边界

当前项目没有真实的芒果土壤与树体养分数据，因此本报告使用 `vegan` 软件自带数据：

- `dune`：20 个样地、30 个物种的覆盖度矩阵，在本技能流程中仅作为“响应组成矩阵”的结构替代物。
- `dune.env`：A1 土层厚度、水分、管理方式、土地利用和施肥等级。

`dune` 不是树体养分数据，A1 也不是完整的土壤养分指标集。因此，以下数值结果证明的是软件工作流能够完整运行并给出受结果约束的统计推断；它们不能解释为芒果养分丰缺、限制因子或施肥建议。

## 2. 软件与官方基准

- R：4.6.1
- 已安装并实际运行的 vegan：2.7-8（CRAN 稳定版）
- 克隆的官方文档：`gh-pages` 提交 `67dddb1721ccdb59216794dec0d8312c886e77a2`
- 该文档对应开发源码提交：`29d863aa0995c0d563dabffd55a72d1dffe5044d`
- 官方示例基准：克隆文档中的 `tests/Examples/vegan-Ex.Rout.save`

独立复现检验得到：

- 30 项可与官方文档比较的确定性指标全部通过。
- 0 项比较失败。
- 4/4 项固定随机种子的运行完全一致，包括置换检验 p 值。
- 1 项明确的版本差异：开发文档对应的 vegan 2.8-0 与本地 CRAN 2.7-8 对 CCA 的非约束特征向量分解不同。

具体比较见 [official_reproduction_report.md](official_reproduction/official_reproduction_report.md) 和 [official_example_comparison.csv](official_reproduction/official_example_comparison.csv)。

### 版本差异处理

1. 官方开发文档中的 `adonis2()` 示例默认输出逐项表；稳定版 2.7-8 默认输出整体模型。复现脚本显式设置 `by = "terms"`，所得平方和、R² 和 F 值与官方保存输出一致。
2. CCA 示例的总惯量、约束惯量、非约束惯量、约束比例和约束秩与文档显示值一致；首个非约束特征值在 2.8-0 文档输出中为 0.3834，在 2.7-8 中为 0.2758，因此在比较表中标为 `VERSION_DIFFERENCE`，没有把它伪装成通过。
3. 官方保存输出未记录随机种子，置换检验 p 值不应要求与历史输出逐位相同。本项目固定种子 `20261214` 后，完整重跑两次得到完全相同的表。

## 3. 数据预处理

技能运行了以下预处理并保留审计记录：

- 样本数：20；分析列完整，缺失剔除 0 个样本。
- 响应矩阵：30 列、600 个单元，其中 403 个零值（67.17%）。
- 土壤数值变量：A1。
- 分类协变量：Moisture、Use、Manure。
- 分组变量：Management，共 4 个水平。
- 为避免 CSV 把有序标签误读为整数，演示 CSV 中的 Moisture 和 Manure 使用了带前缀的标签。
- 响应矩阵采用官方 `vegan::decostand(method = "rclr", impute = TRUE)` 稳健中心对数比转换。
- 样本间距离采用官方 `vegan::vegdist(method = "robust.aitchison")`。
- 随机种子：20261214；置换次数：999。

预处理证据见 [cleaning_audit.csv](skill_workflow_results/nutrient_run_20261214_172040/cleaning_audit.csv)、[exploration_summary.csv](skill_workflow_results/nutrient_run_20261214_172040/exploration_summary.csv) 和 [tree_rclr.csv](skill_workflow_results/nutrient_run_20261214_172040/tree_rclr.csv)。

## 4. 数据探索

rclr 转换后进行 PCA：

- PC1 解释 55.43% 的总变异。
- PC2 解释 26.63%。
- 前两轴累计解释 82.06%。

稳健 Aitchison 距离与“rclr 转换后计算欧氏距离”的最大绝对差为 0，与官方 `vegdist()` 文档声明完全一致。

PCA 排序图与环境关联向量：

![PCA 排序图与环境变量拟合向量](skill_workflow_results/nutrient_run_20261214_172040/01_pca_ordination.png)

碎石图：

![PCA 碎石图](skill_workflow_results/nutrient_run_20261214_172040/02_pca_screeplot.png)

rclr 转换后的响应变量分布：

![rclr 转换后的响应变量箱线图](skill_workflow_results/nutrient_run_20261214_172040/03_tree_rclr_boxplot.png)

## 5. 统计分析与证据

### 5.1 约束排序

以 rclr 响应矩阵为因变量，以 A1、Moisture、Use、Manure 为约束变量：

- 整体约束 RDA：F = 2.1645，p = 0.0350，调整 R² = 0.3800。
- 边际项检验：
  - Moisture：F = 2.9410，p = 0.0230。
  - A1：F = 0.5897，p = 0.6090。
  - Use：F = 0.3839，p = 0.8970。
  - Manure：F = 1.5299，p = 0.1830。

约束模型整体与 Moisture 的置换检验通过当前 alpha = 0.05；A1、Use 和 Manure 在控制其他项后没有独立证据。

证据文件：[constrained_rda_global_test.csv](skill_workflow_results/nutrient_run_20261214_172040/constrained_rda_global_test.csv)、[constrained_rda_marginal_terms.csv](skill_workflow_results/nutrient_run_20261214_172040/constrained_rda_marginal_terms.csv)。

![约束 RDA 排序图](skill_workflow_results/nutrient_run_20261214_172040/04_constrained_rda.png)

### 5.2 管理分组与离散度

以 robust Aitchison 距离检验 Management：

- PERMANOVA：F = 2.3528，R² = 0.3061，p = 0.0400。
- `betadisper` 组内离散度置换检验：p = 0.1020。

Management 组间的多变量中心存在置换检验证据，且未发现组内离散度不同的证据。R² = 0.3061 表示 Management 解释当前响应距离平方和的约 30.61%，不代表因果效应。

证据文件：[permanova_group.csv](skill_workflow_results/nutrient_run_20261214_172040/permanova_group.csv)、[dispersion_test.csv](skill_workflow_results/nutrient_run_20261214_172040/dispersion_test.csv)。

![Management 组内离散度图](skill_workflow_results/nutrient_run_20261214_172040/06_betadisper.png)

![各 Management 组到组中心的距离箱线图](skill_workflow_results/nutrient_run_20261214_172040/07_betadisper_boxplot.png)

### 5.3 变异分解

将 A1 与 Moisture、Use、Manure 作为两个解释块：

- A1 的调整唯一解释比例：-2.54%。负的调整比例表示在惩罚模型复杂度后没有证据表明 A1 有独立增量解释，应按模型诊断处理，不能改写成正的生态效应。
- Moisture、Use、Manure 协变量块的调整唯一解释比例：25.27%。
- 两块共享的调整比例：15.27%。
- 残差：62.00%。

证据文件：[variation_partition.csv](skill_workflow_results/nutrient_run_20261214_172040/variation_partition.csv)。

![A1 与环境协变量块的调整变异分解](skill_workflow_results/nutrient_run_20261214_172040/05_variation_partition.png)

### 5.4 排序空间中的环境关联

`envfit` 经 Benjamini-Hochberg 多重校正后：

| 变量 | R² | 原始 p | BH 调整 p |
|---|---:|---:|---:|
| Moisture | 0.38765 | 0.009 | 0.024 |
| A1 | 0.36917 | 0.012 | 0.024 |
| Manure | 0.19208 | 0.559 | 0.631 |
| Use | 0.07192 | 0.631 | 0.631 |

Moisture 和 A1 与 PCA 排序空间存在校正后关联；该结果属于排序空间中的线性方向摘要，不等同于独立效应或因果效应。

证据文件：[ordination_environment_fit.csv](skill_workflow_results/nutrient_run_20261214_172040/ordination_environment_fit.csv)。

## 6. 有证据支持的研究结论

在本演示数据和分析设计内，可以支持以下结论：

1. 官方 `decostand`/`vegdist` 的稳健组成转换与稳健 Aitchison 距离等价关系被精确复现。
2. Management 分组与多变量响应组成相关：PERMANOVA F = 2.3528，p = 0.0400，R² = 0.3061。
3. 组内离散度没有显著差异的证据：p = 0.1020，因此当前 PERMANOVA 结果没有明显被离散度差异混淆。
4. 约束 RDA 整体显著：调整 R² = 0.3800，p = 0.0350；其中 Moisture 的边际项检验显著（p = 0.0230）。
5. 变异分解显示 Moisture、Use、Manure 协变量块有 25.27% 的调整唯一解释，且与 A1 共享 15.27% 的调整解释；A1 单独没有可辨识的调整唯一解释。
6. Moisture 和 A1 在 PCA 排序空间中与响应组成相关，BH 校正后 p 均为 0.024。

## 7. 不能支持的结论

- 不能从本轮结果判断任何树体元素的缺乏、过量或限制顺序。
- 不能给出芒果施肥量。
- 不能把 Management、Moisture 或 A1 的关联解释为因果效应。
- 不能把 `dune` 的物种覆盖度结论写成芒果养分结论。
- `vegan` 不提供 DRIS、CND、临界营养范围或肥料推荐功能，本报告未虚构这些结果。

## 8. 可重复性文件

- 技能原始完整输出：[analysis_report.md](skill_workflow_results/nutrient_run_20261214_172040/analysis_report.md)
- 方法清单：[analysis_manifest.txt](skill_workflow_results/nutrient_run_20261214_172040/analysis_manifest.txt)
- R 会话信息：[sessionInfo.txt](skill_workflow_results/nutrient_run_20261214_172040/sessionInfo.txt)
- 可供后续复用的 R 对象：[analysis_objects.rds](skill_workflow_results/nutrient_run_20261214_172040/analysis_objects.rds)
- 官方示例复现脚本：[reproduce_official_examples.R](scripts/reproduce_official_examples.R)
