# Yan 等肾上腺皮质癌表 5：儿童验证分母、KNN 的 κ 及筛选样本

## 已核事实

1. **GSE76021 测试集 3 的 KNN 同列准确率 0.7241 和 Cohen κ 0.7241。** 按各模型准确率由一个整数混淆表计算，六列在归档范围内共同唯一分母为 29；KNN 准确率对应 21/29。穷举全部 29 项二分类混淆表，保留恰好 21 项正确的表后，κ 的最大值为 **0.486725664**。[Yan 等原文表 5](https://doi.org/10.3389/fcell.2021.671359) · [GSE76021](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76021)。
2. **两个儿童测试集的可相容准确率／κ 组合分别只与 12:22 与 11:18 的类边际相容（允许对调类名）；它们正好是各 GEO 的 EFS 事件与其他归档记录数。** GSE76019 为 34 项 ACC、12 个 EFS 事件；GSE76021 的 29 项中为 19 项 ACC、7 项腺瘤、3 项 UND，11 个 EFS 事件全部来自 ACC。GSE76019 的 Polynomial-SVM 两项数字 0.6471／0 与始终预测无 EFS 事件的单个整数表相容；GSE76021 的 LDA 18/29 与相同多数类基准相等。[原文表 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC8215582/) · [GSE76019](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76019) · [GSE76021](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76021)。
3. **Yan 等先在 GSE76019 的 34 项中用去除离群后的 33 项做结局关联的 WGCNA 模块筛选，再把该档全 34 项列为分类器的测试集 2。** 这与原文生存风险模型另用 GSE19750、GSE76021 的评价是分开报告的分析。[Yan 等 Methods、图 1 和表 5](https://www.frontiersin.org/journals/cell-and-developmental-biology/articles/10.3389/fcell.2021.671359/full)。

## 复跑

用 (p_o) 表示准确率、(p_e) 为按两个类别边际频数求得的随机一致率，计算 `κ=(p_o−p_e)/(1−p_e)`。对固定分母、每个可舍入到所刊准确率的正确项数，遍历四个非负整数格，再对 κ 的四位小数作相同检验。在 GSE76021，可行的四个准确率／κ 列（线性、Polynomial、RBF、Sigmoid SVM）共同只容许 11:18 或类正负对调。以 11 个 EFS 事件为正类，三个不同的可复算表为 6/5/17/1、2/9/18/0、1/10/16/2（格序 TP/FN/TN/FP）；Sigmoid 与 Linear 的发表计数相同。KNN 的 κ 栏在所有边际下均高出可达到上界约 0.2374。

`python3 verify-table5.py` 读取 NIH 的[正式 JATS](https://pmc-oa-opendata.s3.amazonaws.com/PMC8215582.1/PMC8215582.1.xml)和 GEO 两个 Series Matrix；已取原件可加 `--inputs DIR`。详细列于 [audit-results.json](audit-results.json)，只保留聚合。

## 边界

整数论证以同一二分类混淆表、全组等权及常规 κ 为条件，折间平均、不同权重或不同分母属于其他口径。类别边际与官方 EFS 完全相容，但不能取代作者实际标签表；LDA 的多数类准确率本身也不能确认其逐项预测。部分入筛选的 GSE76019 分类结果不等于另一生存模型独立外验失效。本次未获逐项得分或模型工作表，不判断人为意图。
