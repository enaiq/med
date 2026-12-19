# eTumorMetastasis：验证病例标签参与类中心重拟合

1. **两组验证的单签名指标，均由合并 495 名验证病例、利用其余 494 人的真实复发标签拟合类中心的留一法逐项复现。** 对公开基因列表完整的 17 个签名，各验证组的 34 个类别命中整数全部吻合 S11 百分比所对应的最近整数。分别检查训练、阈值、Nature、CPTAC 四组所形成的 15 种非空中心来源，只有合并两验证组的方案达到这一结果。固定 200 例训练中心时，两组各为 0/17 个签名同时吻合两类命中数。训练组 17/17 则由本组 200 例留一复现。[原文图 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/gr3.jpg)；[表 S5 传播分数](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/mmc6.xlsx)；[表 S11 单签名指标](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/mmc12.docx)。
2. **图 3 和 S11 记载 18 个签名，S10 公布 17 个基因列表。** S10 到 Q 列 `Prolif2` 为止，每列 30 个基因；PMC 与[原出版社附件](https://ars.els-cdn.com/content/image/1-s2.0-S1672022921000085-mmc11.xlsx)逐字节相同。S11 的训练、Nature 和 CPTAC 三组均另外列出 Cell Proliferation 3 的指标。按复现的 17 张票和图 3 的低风险≥9、高风险≥15规则，令第 18 张票对每位病例自由取值，训练、Nature、CPTAC 中分别仍至少有 38、39、46 个 S7 组合标签与票数相异。[S10 基因清单](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/mmc11.xlsx)；[S7 组合预测原表](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/mmc8.xlsx)。
3. **原文签名筛选描述采用 log-rank、门槛 0.05；作者发布的示例脚本采用 Fisher、初始门槛 0.005。** `MSS_modify.r` 第 20 行定义门槛，第 58–68 行建立类别计数表并运行 Fisher，第 69 行计入满足门槛的重抽样。归档指南将此脚本列作使用传播分数辨识基因签名的程序。[正文筛选方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC9402585/)；[固定 GitHub 软件归档](https://github.com/WangEdwinLab/eTumorMetastasis/blob/258b10b5254bcbbe125ec4a91e73283201878a8d/Software_code.zip)。

论文：Milanese 等，*eTumorMetastasis: A Network-based Algorithm Predicts Clinical Outcomes Using Whole-exome Sequencing Data of Cancer Patients*，*Genomics, Proteomics & Bioinformatics*，DOI [10.1016/j.gpb.2020.06.009](https://doi.org/10.1016/j.gpb.2020.06.009)。

## 病例口径与拟合复现

S7 的训练组、TCGA-Nature、TCGA-CPTAC 分别有 200、200、295 个不同的 TCGA 病例键，三组交集大小为 0。以 [S3 临床数据](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/mmc4.xlsx) 补齐 S7 外的 60 个病例（51 无复发、9 复发），与 [S2 样本筛选表](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/mmc3.docx) 中的 cutoff 计数吻合。S5 有 773 个传播分数病例列，其中 755 个连接到 S3，其余 18 个在本次比较之外。两个验证组真实标签合计为 54 个复发、441 个无复发。

对照图 3，按每个签名的 S5 分数，用零收缩（算术均值）这一类中心特例，分别为两类构造中心；目标病例若位于中心来源中，先将目标本身移出，再比较目标分数向量与两个中心的 Pearson 相关。用 S11 的组别样本总数和已刊召回百分比反推最近整数；刊载百分比与复算的最大差为 0.2294 个百分点，10 格超过标准一位小数的四舍五入区间。

| S11 目标组 | 唯一全匹配的中心来源 | 两类均吻合的签名 | 例：Apoptosis 1，正确判为无复发 / 复发 | 同一例，固定训练来源 |
|---|---|---:|---:|---:|
| Training（200） | 训练组内留一 | 17/17 | 98 / 8 | 98 / 8（留一） |
| TCGA-Nature（200） | Nature + CPTAC 内留一 | 17/17 | 49 / 19 | 122 / 9 |
| TCGA-CPTAC（295） | Nature + CPTAC 内留一 | 17/17 | 175 / 21 | 96 / 14 |

验证中 8,415 个组件×病例判断，改用固定训练中心后有 4,619 个改变。控制试验将每个验证组的真实标签各固定轮转一行，保留组内标签总数和病例特征：合并验证组留一改变 2,254 个判断，固定训练中心改变 0 个。这个干预分别验证了研究式留一和以训练组中心直接推断的区别。

## 第 18 个签名与组合输出

S11 三处的 Cell Proliferation 3 都有预测指标；两份公开表之间的差在于这一整组基因列表。S7 患者级分类可直接复算 S12 各风险组的精准率和召回率，最大舍入差约 0.0463 个百分点；因此 S7 供核对的已公布组合输出具有独立的表间读回。

票数核查采用上述吻合 S11 的组件重建。对每病例设 17 个公开组件中的复发票数为 $h$，缺失票为 0 或 1；低风险要求总复发票数≤9，高风险要求≥15。训练、Nature、CPTAC 最少差异分别 38/200、39/200、46/295；同时约束缺签的 S11 两类命中总数时，下界保持不变。在 171 对互斥整数阈值中允许各队列分别择优，以上下界仍分别为 22、23、35。以上是已复现组件下的组合规则一致性检查。以 Nature 为例，S7 有 42 个低风险、54 个高风险；若冻结训练中心并允许第 18 票自由取值，公开组件可形成 108–136 个低风险、2–5 个高风险。

## 可复核文件与公开来源

- `python3 verify_centroids.py` 读取原文的 [S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/mmc4.xlsx)、[S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/mmc6.xlsx)、[S7](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/mmc8.xlsx)、[S10](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/mmc11.xlsx)、[S11](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/mmc12.docx) 和 [S12](https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/mmc13.docx)，输出匿名汇总 [centroids-results.json](centroids-results.json)，含所有拟合对照和原件哈希。
- `python3 verify_sources.py` 验证原文、图 3、S6、S10、S11 及 [作者固定代码树](https://github.com/WangEdwinLab/eTumorMetastasis/tree/258b10b5254bcbbe125ec4a91e73283201878a8d) 的下载归档。用两组各 11 事件加 1 删失的合成数据对照：调整事件时间后，Fisher P 仍为 1，log-rank P 从 1 改为 0.00459。[源码对照和控制结果](sources-results.json)。
- [公开查重](prior-checks.json)列出 DOI、准确方法与补表范围的检索记录。

## 证据边界

训练与验证病例键相互独立；本结论针对 S11 计算中心所用的结局标签。留一法移出了目标病例自己的标签，可用于评估在目标人群内有标注资料时的重拟合；其结果不能当作在目标队列完全冻结模型的外部检验。零收缩是在公开输入上精确重建组件汇总的一种实现，聚合一致并不能唯一还原作者的逐例预测。组合差异是在该公开重建下的条件结果：缺失的签名、当时使用的训练和校准日志，以及融合环节均需作者公开才可判明原因。GitHub 示例归档早于终稿，指南允许更改阈值；Fisher 与 log-rank 的差异仅据两个已公开版本，无法确定生产运行时选用的统计量或作者意图。
