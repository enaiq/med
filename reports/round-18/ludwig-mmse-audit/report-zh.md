# 循环 miRNA 痴呆检测研究：MMSE 样本口径与显著性复核

## 查证事实

1. **补表 S2 的 MMSE 系数来自全病种 292 人的可用池，正文指定 AD＋MCI。** 表 S1 的 MMSE 有效池包含 AD 144 人、MCI 17 人、健康对照 113 人及其他神经疾病 18 人。逐人中心化、取 2 的幂，再逐标记用有限配对计算，可复现刊表 21/21 个 Pearson 和 21/21 个 Spearman 系数。正文所述 AD＋MCI 在附件中共有 161 人具备 MMSE，每标记的有限配对为 82–160 人。
2. **同一补表的 42 个年龄原始 P 可配对重算，42 个 MMSE 原始 P 与其系数在实际配对人数下分别给出不同值。** 以 let-7d-3p 为例，S2!H6:I6:J6 的 Pearson 系数、原始 P 和 BH P 分别为 0.0601685218、0.0172304844、0.0364453541。这个系数在 S1 的 291 个有限配对中精确重现，双侧原始 P 为 0.30635160。即使采用 465 名参与者的总上限，这个系数给出的原始 P 约 0.19526952。主刊表 1 的 21 组 MMSE 原始/BH P 共 42 个数字均是 S2 对应 Pearson P 的刊印舍入值。
3. **按正文的 AD＋MCI 限定重算，Pearson、Spearman 和保留并列秩的 Spearman 两侧置换检验，BH <0.05 均为 0/21 项。** 用刊表系数实际对应的全病种池按同法重算，Pearson 为 9/21、Spearman 为 7/21；全病种 Pearson 和刊表的十项显著标记共有四项。正文的三个 Cluster B 标记中，miR-26a-5p、miR-26b-5p 的 Pearson 方向在两种人群口径下均为正；在 AD＋MCI 内的 BH P 分别为 0.620781 和 0.736349。

## 原件与复算范围

Ludwig 等，*Genomics, Proteomics & Bioinformatics* 17(4), 430–440 (2019)，DOI [10.1016/j.gpb.2019.09.004](https://doi.org/10.1016/j.gpb.2019.09.004)，[版本正式 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC6943763.1/PMC6943763.1.pdf)，[出版全文](https://www.sciencedirect.com/science/article/pii/S1672022919301573)。摘要和 *miRNAs are highly significantly correlated with neurodegeneration* 节报告十项与 MMSE 显著相关。正文明确将 MMSE 相关性分析描述为 AD 与 MCI，主刊表 1（印刷页 434）的脚注指定 Pearson 和 BH 校正。[表 S1（mmc2.xls）](https://pmc-oa-opendata.s3.amazonaws.com/PMC6943763.1/mmc2.xls)含测量与诊断类别；[表 S2（mmc3.xls）](https://pmc-oa-opendata.s3.amazonaws.com/PMC6943763.1/mmc3.xls)含两种相关系数和对应原始、校正 P 值。[主刊表转录](table1-mmse-print.csv)只录入两列公开统计量。

德国和美国的 AD 各有 65/66 和 79/79 例具备 MMSE；德国 MCI 为 0/21，美国 MCI 为 17/17。全病种纳入的健康对照和其他神经疾病共 131 人。最小分析单位是附件的一行参与者记录；每个标记单独取有表达值及有 MMSE 的配对。

### 定量复算

对每位参与者，先在 21 个标记的有值项目中减去该人均值，计算 $2^{\Delta Cq}$；每标记逐项 Pearson 或 Spearman，后对各 21 个原始 P 作 BH。在全病种池，21 个 Pearson 系数与刊表最大差小于 10⁻¹¹，Spearman 最大差亦小于 10⁻¹¹。用每个标记的真实有限配对数重新计算 P，两套 MMSE 原始 P 都逐项偏离刊值。与此对照，年龄列可从刊载 r 配合附件确切的年龄有效配对人数（288–461）条件重算 42/42 个年龄原始 P，最大误差 1.7×10⁻¹⁵；年龄对照使用刊载系数，MMSE 则从表 S1 原矩阵同时重算系数和 P。

| 口径 | 有 MMSE 人数 | 逐标记配对人数 | Pearson BH <.05 | Spearman BH <.05 | 固定秩置换 BH <.05 |
|---|---:|---:|---:|---:|---:|
| 刊表 S2 | — | — | 10 | 10 | — |
| 全病种有值 | 292 | 162–291 | 9 | 7 | 7 |
| AD＋MCI 有值 | 161 | 82–160 | 0 | 0 | 0 |
| 全病种、21 标记与 MMSE 均完整 | 54 | 54 | 4 | 0 | 0 |
| AD＋MCI、21 标记与 MMSE 均完整 | 22 | 22 | 0 | 0 | 0 |

全病种 Pearson 的九项为 miR-103a-3p、miR-107、miR-17-3p、miR-26a-5p、miR-26b-5p、miR-345-5p、miR-361-5p、miR-4482-3p 和 miR-532-5p。与原文十项交集为 miR-26a-5p、miR-26b-5p、miR-345-5p、miR-4482-3p。miR-26a-5p、miR-26b-5p 在全病种 Pearson 的 BH P 为 .005221 和 .010611；切换到 AD＋MCI 后系数为 .124888 和 .080094、方向仍为正。全病种 Spearman 中仅 miR-26a-5p 也是刊表原十项中的标记。以刊载 Pearson r 与原始 P 反解常规双侧 t 公式，let-7d-3p 所需的形式样本量为约 1566.61，这一数值说明两项的统计组合，与实际人数分开。

[验证脚本](verify_mmse.py)锁定 PMC v1 原件 SHA-256、提取逐项分母，重现 BH 校正，并以同一公式算在实际人数和假设 465 人时的双侧 P；10 个 Pearson 项的刊载原始 P 低于该 465 人条件下限。同一 t 近似下，Spearman 为 13 项。稳健性检查在每标记有效人群中固定 MMSE 平均秩及其并列结构，只随机置换秩与表达值的对应，执行 99,999 次双侧置换，使用加一平滑并对 21 项再次作 BH。[逐标记输出](comparisons.csv)和[统计汇总及锁定源文件](results.json)只保留聚合结果。复算需 Python、NumPy、pandas、SciPy 与 xlrd。

~~~sh
python3 verify_mmse.py --comparisons recomputed.csv > recomputed.json
~~~

另见[诊断 AUC 附录](auc-addendum-zh.md)：公开表可近似重现混合队列内部 AUC，国别留出是另一个评估。

## 边界

P 值错误的来源尚未确定。年龄的精确对照支持采用上述推断方式理解该工作簿的 P 值。Spearman 的 465 人下界基于常用 t 近似，它不代替有并列秩时的精确抽样分布；这里的置换检验分别使用附件中真实的有值配对。反推的非整数 n 不是实际样本数。结论限于这项 MMSE 显著性主张，不能由此推翻诊断 AUC 或共同表型相关性，亦不能推断作者意图。后续研究例如 [一项七 miRNA 血清面板研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC13320530/)援引本刊诊断 AUC、另行评估 MMSE；这种引用并非复验本案的 MMSE 原始 P。[公开先例检索](prior-checks.json)在所查范围未发现针对这些具体数值的既有公开更正，不能代表未公开通信或未索引记录。
