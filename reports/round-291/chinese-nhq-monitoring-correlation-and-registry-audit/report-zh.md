# NHQ 出版链：原开发摘要的相关检验与中国成人队列的登记对照

1. **原开发摘要列25对和两个相关结果。** 摘要在客观测量部分列出25对，结果依次给 **r＝−0.41／P＝0.04** 与 **r＝−0.44／P＝0.02**。瑞金医院等团队的综述表1以对应引文逐项转载。[^orig][^review]
2. **两组数值在常规双侧 Pearson 口径下有不同舍入结果。** 以每对最多贡献一个独立分析单位、n≤25为条件，**−0.44** 的常规两位舍入对应绝对值区间 **[0.435, 0.445]**（含两端的保守界），双侧 P 最小 **0.025813**；印载 **0.02** 的最近两位数窗口为 **[0.015, 0.025)**。同取 n＝25 时，**−0.41** 的双侧 **P＝0.041797**，对应印载 **0.04**。[^orig]

## 原刊检验条件和中文出版链

[原开发作者摘要](https://pubmed.ncbi.nlm.nih.gov/30314847/)的25对是测量参与规模；下式检验以同一结局的一次普通双侧 Pearson 检验为条件。使用 `t=|r|√((n−2)/(1−r²))`，自由度 `n−2`，遍历 n＝3至25并检验系数四舍五入区间。[结果](results.json)另列截尾对照：按中心值 −0.44、n＝25，P＝0.027733，截尾两位显示为 0.02。

[瑞金等的综述表1](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2023.1264143/full)与[原开发摘要](https://pubmed.ncbi.nlm.nih.gov/30314847/)的两个所列 r/P 配对一致。另一个正式中国成人多中心应用在[原刊表3](https://onlinelibrary.wiley.com/doi/10.1155/2021/8834950)和[登记结果 Outcome 2](https://clinicaltrials.gov/study/NCT03521635?tab=results)给出同一研究的两个人员来源；稿件明确患者年龄下限30岁，患者自评分析数 **45、43**，照护者代评分析数 **13、11**；两个来源的两组调整后变化均值与 SE 均逐项相合。[^ch] [录入](inputs.json)、[复算](verify.js)及[来源](sources.json)附后。

[^orig]: Bhidayasiri 等，*Parkinsonism & Related Disorders* 61:219–223。[原开发作者摘要](https://pubmed.ncbi.nlm.nih.gov/30314847/)，DOI `10.1016/j.parkreldis.2018.09.023`。
[^review]: Li 等，*Frontiers in Aging Neuroscience* 15:1264143。[综述原刊 Table 1 与引文](https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2023.1264143/full)，DOI `10.3389/fnagi.2023.1264143`。
[^ch]: Zhou 等，[中国成人研究正式原刊](https://onlinelibrary.wiley.com/doi/10.1155/2021/8834950)，DOI `10.1155/2021/8834950`；[同一研究登记结果](https://clinicaltrials.gov/study/NCT03521635?tab=results)。

## 范围与限制

25对仅是公开摘要的参与规模；独立分析行数、双侧或单侧、相关检验类别及展示规则均未从原摘要确定。区间对照不是对原分析过程、正确数值或研究意图的认定。原开发只对读刊面，成人年龄下限在中国 Zhou 稿中才明确到患者纳入；照护者年龄未由此界定。原刊与登记是同一项中国研究的发布对照，不是独立验证或疗效再评价。去重仅涵盖[固定仓库和公开检索范围](prior-checks.json)。
