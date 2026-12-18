# 肝癌空间识别基准：公开代码的点位错配与期刊图的版本差异

## 核实的问题

1. **公开基准把多数 CopyKAT 预测与另一点位的病理标签比较。** [作者脚本](https://github.com/valerychu/SCTP_iMETA/blob/dbd4880a4e558214f99fc90a44a2f619e678e248/Fig1/Fig1.Rmd#L84-L113)先按点位键合并并排序预测，随后按行号与另一文件中原顺序的标签配对。四张组织切片中 **15,884** 个有预测的点位，只有 **5,698** 个在原算法配对的两边编号相同。按编号连接重新计算，HCC1/HCC2/HCC4 的 CopyKAT AUC 分别从 **0.548866／0.907716／0.564525** 变为 **0.844814／0.983778／0.797552**。[复算结果](results.json)
2. **期刊图 1I 与作者仓库图是两个数值版本。** [期刊原图](https://pmc-oa-opendata.s3.amazonaws.com/PMC13854112.1/IMT2-4-e70068-g001.webp)中 HCC3 的 SCTP AUC 红柱约为 **0.76**；[作者仓库的绘图数据与 PDF](https://github.com/valerychu/SCTP_iMETA/tree/dbd4880a4e558214f99fc90a44a2f619e678e248/Fig1)为 **0.446598**，由公开预测逐行复得。原刊红柱四条像素扫描线的高度与原始分辨率见[定位资料](results.json)。
3. **作者预计算指标的类别和量纲可直接查证。** [指标代码](https://github.com/valerychu/SCTP_iMETA/blob/dbd4880a4e558214f99fc90a44a2f619e678e248/Fig1/Eval_func.R)与原文件的全部 **16** 组 F1 数值均对应把**非恶性**作为阳性类；`Brier` 栏等于 **1−常规 Brier 误差**。作者[缓存表](https://github.com/valerychu/SCTP_iMETA/blob/dbd4880a4e558214f99fc90a44a2f619e678e248/Fig1/DF_plot_eval.RData)的 HCC2 `AUCPR` 栏另有 **1.128803、1.109630、1.074389** 三个数值，大于精确率–召回率面积上界 **1**。[指标核对](results.json)

## 原件与匹配方法

Zhu 等，*iMeta*，4:e70068（2025），[DOI](https://doi.org/10.1002/imt2.70068)，[PubMed](https://pubmed.ncbi.nlm.nih.gov/43169521/)。[NLM 目录](https://www.ncbi.nlm.nih.gov/nlmcatalog/?term=9918350383706676)载明期刊由中国科学院科研人员发起、由 Wiley 澳大利亚出版。正文将 HCC1–4 的四张组织切片用作独立肝癌验证数据，并在[图 1I](https://pmc.ncbi.nlm.nih.gov/articles/PMC13854112/#imt270068-fig-0001)比较 SCTP、CancerFinder、METI、CopyKAT。这里核查的是空间测序点位，而非逐患者诊断。

作者将 CopyKAT 表与 METI 表按点位名外连接，按合并键对输出排序。金标准从 `ST_liver*_true_labels.csv` 另行读取，并保留原行序。[`Eval_func.R`](https://github.com/valerychu/SCTP_iMETA/blob/dbd4880a4e558214f99fc90a44a2f619e678e248/Fig1/Eval_func.R#L12-L27)先从预测向量移除缺值，再用更新后的预测向量生成索引选取金标准。因此公开脚本将排序后的有效预测与原标签文件的前 n 行成对传入指标。独立 Python 复算以这一路径复得[作者缓存](https://github.com/valerychu/SCTP_iMETA/blob/dbd4880a4e558214f99fc90a44a2f619e678e248/Fig1/DF_plot_eval.RData)中 4 种方法 × 4 张切片的 AUC、ACC、F1 和 `Brier`（最大绝对误差 <10⁻¹²）。

按编号重算时，将各有效预测与相同点位的病理标签一对一连接。四张切片分别有 4、2、3、7 个点位缺 CopyKAT 预测，其他预测均有唯一可对应的病理键。METI 和 CancerFinder 的公开文件在四张切片均与病理标签文件点位顺序一致，是关键正对照。[方法、分母与差值](results.json)

| 切片 | CopyKAT 有预测点位 | 原行号配对中同编号 | 作者缓存 AUC → 按键重算 AUC | 作者缓存准确率 → 按键重算准确率 |
|---|---:|---:|---:|---:|
| HCC1 | 3,822 | 462 | 0.548866 → 0.844814 | 56.46% → 85.66% |
| HCC2 | 4,656 | 3,950 | 0.907716 → 0.983778 | 90.91% → 98.45% |
| HCC3 | 3,692 | 447 | 0.500000 → 0.500000 | 87.68% → 87.76% |
| HCC4 | 3,714 | 839 | 0.564525 → 0.797552 | 55.33% → 75.31% |

在 HCC2 的 4,656 个有 CopyKAT 预测的点位上，按作者脚本给出的 SCTP 行序取对应分数，SCTP 准确率复得 **97.06%**；重新按键连接的 CopyKAT 为 **98.45%**。这一比较的 SCTP 部分依赖作者提供的行序，因为公开 SCTP 分数文件以行号作索引。HCC3 的 CopyKAT 全部判为非恶性，故恶性作为阳性类的 F1 为 0；作者缓存的 0.934334 对应非恶性作为阳性类时的 F1。

## 复现与排重

运行 `python verify.py --output results.json`（`numpy`、`pandas`、`scikit-learn`、`rdata`、`Pillow`），或加 `--source-dir 路径` 使用现有原件。[脚本](verify.py)仅输出汇总，点位编号留在原发布处；每件文件的 SHA-256 与固定提交位置见[复算结果](results.json)。[排重清单](prior-checks.json)记录原 DOI 的新闻/勘误检索、PubMed、Crossref、Blacklight 和 Metascience Observatory 的整表检查。

## 证据边界

已确认的是公开脚本和缓存版本的点位错配以及缓存与期刊画面不同。上述按编号的复算不是正式刊图的替代数据；正式图所用的预测、点位顺序、缺值策略与代码仍需正式版分析清单确定。这里不能推及其他组织或模型版本，也不能确定作者动机。`AUCPR` 异常来自作者仓库的缓存表，期刊图 1I 本身没有此项。公开查重覆盖有限，不主张全球首报。
