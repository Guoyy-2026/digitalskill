# Skill 工作流调用记录

## 调用信息

- 日期：2026-12-15
- Skill：`soil-tree-nutrient-analysis`
- Skill 定义：`../SKILL.md`
- 任务：使用一篇公开提供真实数据的已发表研究复现多变量叶片养分分析
- 目标论文：Coulibali et al. (2020), PLOS ONE, DOI `10.1371/journal.pone.0230458`
- 论文作者代码提交：`f1199ecb127896dfd1688ca74e27f6213c60167c`

## 输入边界

- 每行一个样本：是。
- 唯一键：`NoEssai-NoBloc-NoTraitement`。
- 响应变量块：N、P、K、Ca、Mg 与填充值 Fv。
- 分组变量：`Cultivar`、`Maturity5`、`yieldClass`。
- 重复层级：同一品种在多个试验/区组中有重复叶片观测；PERMANOVA 前聚合为品种中心，避免伪重复。
- 土壤或环境协变量块：无，因此不运行 `varpart()` 与 `envfit()`。

## 实际执行步骤

1. **数据审计**：统计五元素缺失模式，记录原始 12,991 行、候选插补 8,131 行。
2. **缺失插补**：`robCompositions::impKNNa(metric="Aitchison", k=6, normknn=TRUE, adj="median")`，种子 `628125`。
3. **组成闭合**：按 `100 - Σ(N,P,K,Ca,Mg)` 构造 `Fv`。
4. **组成转换**：使用 `compositions::clr(acomp())` 复现原文 CLR，并用 `vegan::decostand(method="rclr")` 校验。
5. **产量分层**：按品种计算 `RendVendable` 的 65% 分位数；`>=` 阈值记为 `HY`。
6. **研究样本界定**：`AnalyseFoliaireStade == "10% fleur"`、完整离子组、`NoEssai != 2`。
7. **离群点审计**：对样本数 ≥20 的品种运行 `mvoutlier::sign1(qcrit=0.975)`。
8. **无监督聚类**：品种中位 CLR 上运行 `dbscan::dbscan(eps=0.3, minPts=5)`。
9. **排序**：`vegan::rda()` 对高产品种样本 CLR 坐标做 PCA，提取特征值、样本得分与变量载荷。
10. **Skill 扩展检验**：以 47 个高产期品种中位 CLR 对应的几何平均组成为独立单元，在 `vegan::vegdist(method="robust.aitchison")` 距离上运行：
    - `vegan::adonis2(distance ~ Maturity5, by="terms", permutations=999)`；
    - `vegan::betadisper(type="median")`；
    - `vegan::permutest(permutations=999)`。
11. **预测输出审计**：从作者公开 `train_df.csv` 提取 kNN true negatives，重算 S3 均值和最近参考/扰动向量。
12. **证据生成**：输出 CSV、PNG、JSON、manifest、sessionInfo 和交互网页数据包。

## 未执行方法及原因

| 方法 | 是否执行 | 原因 |
| --- | --- | --- |
| `varpart()` | 否 | 数据没有两个独立的土壤/环境解释块 |
| `envfit()` | 否 | 没有外部土壤或气候协变量矩阵 |
| DRIS/CND | 否 | `vegan` 与当前 Skill 均不提供，需单独验证的方法 |
| 施肥推荐 | 否 | 观测性组成数据不能直接产生因果或农艺处方 |

## 结论审查

- PERMANOVA 与 `betadisper` 必须同时报告。
- 品种中心层面 PERMANOVA `R²=0.0989, F=1.15, p=0.313`，离散度 `p=0.867`；未检出成熟期差异。
- 任何关联均不写成加工、管理或成熟期的因果效应。
- 原文数值与作者当前公开输出不一致处没有被隐藏或强行修正。
