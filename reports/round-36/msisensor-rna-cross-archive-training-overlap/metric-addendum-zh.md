# MSIsensor-RNA：主刊比较混合两种 AUC，并互换多个指标标签

1. **主刊图 2A/2B 所引 S7/S9 中，PreMSIm 的 38/38 项 AUC 精确复现为两级判定的排序面积，MSIsensor-RNA 的 26/26 项精确复现为连续分数的排序面积。** 微阵列的原表比较给 MSIsensor-RNA 和 PreMSIm-split 分别 0.951942、0.912620。两者统一使用公开的二元判定后，分别为 **0.905761、0.912620**，排序交换。
2. **正文把微阵列两个 PreMSIm 模式的 AUC 对调。** 正文把约 0.628 给 split、约 0.912 给 all；表 S7 及 S6 逐标本复算为 **split 0.912620、all 0.628622**。
3. **正文对调灵敏度与特异度。** 以微阵列队列等权平均，MSIsensor-RNA 的灵敏度 **0.843272**、特异度 **0.968250**；PreMSIm-all 的灵敏度 **0.873111**、特异度 **0.384133**。正文按相反顺序叙述。Bulk RNA-seq 的四种方法在正文中均有这项互换，表 S9 及 S8 逐标本数值支持下表。

| Bulk RNA-seq，S9 外部四层等权宏平均 | 复算灵敏度 | 复算特异度 | 正文灵敏度 | 正文特异度 |
|---|---:|---:|---:|---:|
| MSIsensor-RNA 癌种专用 | 1.000000 | 0.951419 | 0.951 | 1.000 |
| MSIsensor-RNA 通用 | 0.923295 | 0.973077 | 0.973 | 0.923 |
| PreMSIm-split | 0.906250 | 0.834135 | 0.834 | 0.906 |
| PreMSIm-all | 0.750000 | 0.250000 | 0.250 | 0.750 |

## 复算定位

- [GPB 正文](https://academic.oup.com/gpb/article/22/3/qzae004/7515254)，结果的微阵列和 bulk RNA-seq 两段，图 2A/2B 和图注。[原刊附件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12016039.1/qzae004_supplementary_data.zip)：S6 D 为参照标签，G 为 MSIsensor-RNA 分数，H 至 J 是三种决策；S8 E 为参照标签，G/I 为 MSIsensor-RNA 分数，H/J 为其决策，K/L 为 PreMSIm 决策。S7 E4:E39、S9 E4:E31 是逐队列/分层 AUC；相应 H/I 为特异度/灵敏度。
- AUC 用正负对比较计算：分数较高计 1、相等计 0.5。只有两种可能分数时，结果恰等于 (灵敏度 + 特异度) / 2。复算在 10⁻¹² 内匹配 S7 的 12 连续与 24 二元项、S9 的 14 连续与 14 二元项；各分层的 F1、准确率、特异度、灵敏度与精确率也同样匹配。S7 总结对 12 个 GEO 系列等权；S9 总结对 ICGC 三个癌种和 CPTAC 一个癌种等权。统一二元后，S9 的 MSIsensor-RNA 两种模型仍领先。把已有公开共源线索涉及的 GSE39084 整系列移除后，S7 二元均值仍是 split 0.904676 高于 MSIsensor-RNA 0.902875，该重算是剔除敏感性检查。
- PreMSIm 原作者的[发文前冻结源码](https://github.com/WangX-Lab/PreMSIm/blob/0f67934545033eaabe1908806274afc1a3056960/R/msi_pre.R#L35-L38)调用 `class::knn` 时指定 `prob=TRUE`，返回表的显式预测列为离散的 `MSI_status`。[R 官方说明](https://cran.r-project.org/web/packages/class/refman/class.html)把票数比例定义为底层结果的属性。二元复算与 GPB 数值的对应依据来自已发表工作簿本身。

[指标结果](metric-results.json) · [原件及哈希](metric-sources.json) · [独立脚本](verify_metrics.py)。Python 3.9+ 和 `openpyxl`；运行 `python verify_metrics.py | cmp - metric-results.json`。输出仅含聚合。

## 核查边界

同口径的二元比较是发表判定水平的比较，不是两个连续评分器的排序比较。PreMSIm 的逐标本投票强度未出现在 S6/S8 数值列，故不能由本附录推断可比连续 AUC 或更改模型优劣。剔除 GSE39084 沿用[另篇研究已披露的共源线索](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan)，不把这一先例算作本报告的新发现。该附录记录发表值和方法定义，不能判断形成过程或意图。
