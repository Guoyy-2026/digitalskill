# digitalskill

土壤与树体养分数据分析 Skill 与真实文献复现案例。

## 在线报告

[打开交互式复现报告](https://guoyy-2026.github.io/digitalskill/)

报告使用 PLOS ONE 公开真实数据，复现马铃薯叶片离子组研究，并提供可筛选 PCA、47 个品种 CLR 中位数查询、复现核对表和全部可下载证据。

## 自建 Skill

- 定义：[`SKILL.md`](SKILL.md)
- 工作流：[`references/workflow.md`](references/workflow.md)
- 官方方法映射：[`references/vegan-official-method-map.md`](references/vegan-official-method-map.md)
- 通用分析脚本：[`scripts/analyze_nutrients.R`](scripts/analyze_nutrients.R)

## 真实论文复现

论文：Coulibali Z, Cambouris AN, Parent S-É. *Cultivar-specific nutritional status of potato (Solanum tuberosum L.) crops.* PLOS ONE 15(3): e0230458 (2020). [DOI](https://doi.org/10.1371/journal.pone.0230458)

案例材料：

- [案例说明](case-study/README.md)
- [Skill 工作流调用记录](case-study/WORKFLOW_LOG.md)
- [原始数据](case-study/data/pone.0230458.s001.csv)
- [独立复现脚本](case-study/scripts/reproduce_potato_study.R)
- [复现核对表](case-study/results/reproduction_checklist.csv)
- [复现摘要 JSON](case-study/results/reproduction_summary.json)
- [运行环境](case-study/results/sessionInfo.txt)

复现内容包括 Aitchison-KNN 插补、CLR/Fv 构造、品种内 65% 产量分层、多变量离群点审计、DBSCAN、PCA、true-negative 扰动审计，以及基于自建 Skill 的品种中心成熟期 PERMANOVA 和离散度检验。

论文正文与作者当前公开仓库之间存在若干版本差异，例如试验编号数、低产均值、true-negative 数量和扰动距离。这些差异均在复现核对表中保留，没有伪装成完全一致。
