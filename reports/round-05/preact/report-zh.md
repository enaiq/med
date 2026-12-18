# PREACT 胃癌 III 期试验：切缘和病理分期的比较对象

## 核实的问题

1. **R0 切除率的刊载 P=0.052 同时出现在正文的二分类比较和表 3 的三分类标题。** 正文比较 81/100 与 70/94；以同一人群做双侧 Fisher 得 **0.30255**，限定病理切除集得 **0.12106**。按表注在同一切除集完整比较 R0/R1/R2，双侧 Fisher–Freeman–Halton 得 **0.004312**。[正文第 4 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC12857758.1/PMC12857758.1.pdf#page=4)｜[表 3 第 7 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC12857758.1/PMC12857758.1.pdf#page=7)｜[仓内数据与计算](evidence.json)
2. **刊载 P=0.339 分别标给正文的 ypT0–T1 和表 3 的完整肿瘤分期。** 根据表 3，正文的合并类别是 25/100 对 11/94，双侧 Fisher 得 **0.02570**；按表注取实际切除的 84、78 人，完整比较 ypT0 至 ypT4 的双侧 Fisher–Freeman–Halton 得 **0.14841**。这两个分析分别检验低分期合并比例及五档分布。[正文](https://pmc-oa-opendata.s3.amazonaws.com/PMC12857758.1/PMC12857758.1.pdf#page=4)｜[表 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12857758.1/PMC12857758.1.pdf#page=7)｜[复算](verify.py)
3. **首发方案与论文说明的检验有明确时间差。** [2019 年方案](https://pmc.ncbi.nlm.nih.gov/articles/PMC6585119/#Sec16)列次要终点使用 χ²；[正式论文方法](https://pmc-oa-opendata.s3.amazonaws.com/PMC12857758.1/PMC12857758.1.pdf#page=4)说明提前终止后改用双侧 Fisher。[注册记录](https://clinicaltrials.gov/study/NCT03013010)把 R0 手术完整切除率和病理缓解率分列为次要终点。

## 原始资料与分母沿革

Liu 等，*Cancer Communications* 2026，[DOI 10.34133/cancomm.0006](https://doi.org/10.34133/cancomm.0006)，[注册 NCT03013010](https://clinicaltrials.gov/study/NCT03013010)。[期刊简介](https://spj.science.org/page/cancomm/about)列明期刊与中山大学肿瘤防治中心的办刊关系。试验于中国四家医院比较胃癌及胃食管结合部癌的术前放化疗与术前化疗。试验按 Lauren 分类进行随机分层；原方案目标 682 人，提前终止后随机分组共 204 人。

原刊[图 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12857758.1/cancomm.0006.fig.001.jpg)逐层给出全随机组 **106/98**、实际开始治疗的 mITT **100/94** 和接受手术 **90/84**。表 3 脚注给出实际切除、纳入切缘与病理分期的 **84/78**；表中切缘三档以及 ypT、ypN 各档计数均加总到 84、78。表列百分数以 100、94 为分母。[图 3 的 R0 生存图](https://pmc-oa-opendata.s3.amazonaws.com/PMC12857758.1/cancomm.0006.fig.003.jpg)起点风险人数又直接核对了两组 R0 分子 81、70。

## 复算一：固定病例数，逐一比较四种明示人群

对“是否 R0”“是否 ypT0–T1”“是否 ypN0”均采用病例数和其余人数作两列。手术前退出与其余未列到该病理项的人员，在含这些人员的分析中按“未记录到该结局”处理，目的是区分出版使用的分母，而非估计其未观察病理状态。

| 病例比较 | 原刊正文并列 P | mITT 100、94 | 手术 90、84 | 切除 84、78 | 全随机 106、98 |
|---|---:|---:|---:|---:|---:|
| R0：81、70 | 0.052 | 0.30255 | 0.26298 | 0.12106 | 0.42934 |
| ypT0–T1：25、11 | 0.339 | 0.02570 | 0.02389 | 0.02267 | 0.02686 |
| ypN0：42、20 | 0.005 | 0.00214 | 0.00248 | 0.00202 | 0.00368 |
| 病理完全缓解 pCR：12、2 | 0.011 | 0.01052 | 0.01032 | 0.01019 | 0.01098 |

另将表 3 各完整分类作为列，以表注切除人群复算双侧精确检验：切缘三档 **0.004312**，完整 ypT 五档 **0.148409**，完整 ypN 四档 **0.009328**。对应 Pearson 的 P 分别为 **0.01363、0.14677、0.00983**。代码也列出把其余人数作为单独一档补入各队列的结果。正文把一个类别比例和分类表标题的 P 并在一句会改变其含义；pCR 行按刊载分母可重建原刊 0.011，作为同一表内的校验。

## 复算二：有条件地检验 Lauren 分层的替代解释

[表 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12857758.1/PMC12857758.1.pdf#page=5)的 mITT Lauren 分层总人数，按肠型、弥漫型、混合型、不确定四档分别是 32、29、25、14 对 33、20、26、15。扫描每组总人数和二分类病例数允许的整数分配。计算双侧 Cochran–Mantel–Haenszel（CMH）得分检验，以比较在四层中控制 Lauren 分类后的二分类结局。

- **R0：**在 mITT 明示边际下，合成病例分配 32、12、24、13 对 28、9、21、12 保持 81、70 的总数，CMH P 为 **0.051993**，与原刊显示相同。
- **ypT0–T1：**对 mITT 四层合计保持 25、11 的全部 **1,088,360** 种分配，CMH P 的最大值为 **0.04223**；用连续性校正则最大 **0.06990**。若改为切除集、允许术后 Lauren 各档人数随切除情况变化，则存在 P 为 **0.339204** 的合成例。计数和分母均保存在仓库。
- **ypN0：**在 mITT 边际下存在 CMH 打印为 0.005 的合成分配。因此，这项正文比较同样需要说明具体模型。

这些例子检验在公开边际下的数学可行性。各例构造独立；纳入切除人群、对 Lauren 分层，以及把分期全分布或某一类别作为比较，是三项分别需要明确的决定。主文方法列出 Fisher，未列出上述 CMH。对照同类试验：[Neo-CRAG 原大会摘要](https://doi.org/10.1200/JCO.2026.44.17_suppl.LBA4075)将全随机组、病理手术组和 R0 后复发分析的分母分别置于自己的结局旁，病理完全缓解用 223、225，R0 后局部复发用 213、208；它是分母披露对照，而非 PREACT 复现数据。

## 仓内复现与排重

[evidence.json](evidence.json)保存出版计数、图表定位、试验注册、方案及原始文件哈希。运行 `python verify.py` 计算二分类、全分类 P 及两个合成例；加 `--strata` 穷举 mITT Lauren 分配（需 NumPy、SciPy），加 `--scipy` 独立对照常规二分类及 Pearson 值，加 `--sources` 校验六份来源及 XML 正文和方案字段。

截至 2026-12-18 UTC，按 DOI、PMCID、注册号及具体数字核对了[期刊](https://spj.science.org/doi/10.34133/cancomm.0006)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/41625476/)、[Crossref](https://api.crossref.org/works?filter=updates:10.34133%2Fcancomm.0006&rows=5)、[Blacklight](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv)、[Handmer](https://science.caseyhandmer.com/alzheimers/)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)及 [Evidence Guide](https://evidence.guide/paper-checks?scheme=doi&value=10.34133%2Fcancomm.0006)。检索词和命中范围见[证据清单](evidence.json)。

## 证据边界

跨中心交叉表、切除集的真实分层人数及程序输出尚需原始分析确认，合成例不代表真实患者。mITT 穷举只覆盖使用这四个分层边际的二分类 CMH，不适用于不同人群、一般多分类分层模型或其他模型。若正文的 P 是多分类总体检验，应标清比较对象；如果是校正后类别比较，应给出对应人群、分层和算法。此处的名义 P 不作多重性结论，不复算主要生存终点，也不能判定动机。公开检索覆盖有限，PubPeer 仅得到网页外壳。
