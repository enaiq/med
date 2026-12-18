# STRATEGIC-1 结直肠癌 III 期试验：应答区间、二线分母及随访区间

## 核实的问题

1. **同段中两项重新引入初始方案后的客观缓解率，四个区间端点均由精确泊松计数区间重建。** 两组是 27/46 和 19/60，刊载区间分别为 **38.7–85.4%** 和 **19.1–49.5%**，与计数的精确泊松区间除以组内人数逐端一致。按患者有无缓解的二项 Clopper–Pearson 区间则为 **43.2–73.0%** 和 **20.3–45.0%**。同期报告的六个常规一、二线缓解比例恰好符合二项区间。[正文第 3 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13079909.1/PMC13079909.1.pdf#page=3)｜[表 2 第 6 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13079909.1/PMC13079909.1.pdf#page=6)｜[仓内复算](verify.py)
2. **表 2 左侧肿瘤二线 A 组标为 n=61，围绕 16.7% 的区间和组间 OR 对应另一个分母。** 固定 n=61，最接近的整数病例数是 10 与 11，比例分别为 16.4% 与 18.0%。在 61 人以内，按二项精确区间，**10/60** 唯一同时重建 16.7% 和二项区间 **8.3–28.5%**；以 10/60 对 B 组 11/56，又重建原刊 OR=1.22、95% CI 0.47–3.15、P=0.678。[表 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13079909.1/PMC13079909.1.pdf#page=6)｜[分母穷举](verify.py)
3. **正文的随访中位数为 68.4 个月，紧随的 95% 区间为 76.45–97.97 个月。** 区间下限比所列点值高 **8.05** 个月；图 2 的图注也标 68.4 个月。[正文与图 2 图注](https://pmc-oa-opendata.s3.amazonaws.com/PMC13079909.1/PMC13079909.1.pdf#page=3)｜[随访计算方案第 94 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13079909.1/41392_2026_2639_MOESM2_ESM.pdf#page=94)

## 原始资料和比较对象

Chibaudel 等，*Signal Transduction and Targeted Therapy* 2026，11:133，[DOI 10.1038/s41392-026-02639-y](https://doi.org/10.1038/s41392-026-02639-y)。[注册 NCT01910610](https://clinicaltrials.gov/study/NCT01910610)，由法国 GERCOR 主导；期刊[官网](https://www.nature.com/sigtrans/journal-information)列国内刊号 CN 51-1758/R 和四川大学华西医院关联。[流程图](https://pmc-oa-opendata.s3.amazonaws.com/PMC13079909.1/41392_2026_2639_Fig1_HTML.jpg)对应登记的 464 人，424 人经随机分组，按分子条件构成主要分析集的 263 人分为 131、132 人。其一线重新引入初始方案人数为 46、60。

## 区间的完整数值核对

二项模型以每位患者是否缓解为一个结果。精确泊松区间以缓解数作为计数，以组内人数作固定分母。这两个模型的概率抽样对象不同。[R 二项区间文档](https://stat.ethz.ch/R-manual/R-patched/library/stats/html/binom.test.html)｜[R 泊松区间文档](https://www.stat.math.ethz.ch/R-manual/R-devel/library/stats/html/poisson.test.html)

| 病例／人数 | 条目 | 原刊 95% CI | 二项 Clopper–Pearson | 精确泊松区间除以人数 |
|---|---|---:|---:|---:|
| 27/46 | 重新引入初始方案 A | 38.7–85.4% | 43.2–73.0% | 38.7–85.4% |
| 19/60 | 重新引入初始方案 B | 19.1–49.5% | 20.3–45.0% | 19.1–49.5% |
| 103/125 | 一线全体 A | 74.6–88.6% | 74.6–88.6% | 67.3–99.9% |
| 85/130 | 一线全体 B | 56.5–73.5% | 56.5–73.5% | 52.2–80.8% |
| 82/92 | 一线左侧 A | 80.9–94.7% | 80.9–94.7% | 70.9–110.6% |
| 73/110 | 一线左侧 B | 56.7–75.1% | 56.7–75.1% | 52.0–83.4% |
| 17/82 | 二线全体 A | 12.6–31.1% | 12.6–31.1% | 12.1–33.2% |
| 11/67 | 二线全体 B | 8.5–27.5% | 8.5–27.5% | 8.2–29.4% |

一线分子由正文直接列出，二线全组分子由印刷比例和分母唯一回算。为了区分真正的置信区间机制与相近舍入，表内按同一精度逐端比对；泊松结果按其原始计算列出。

左侧肿瘤二线的另一种人数口径可供核对：A 组 **10/60**，B 组 **11/56**，按普通 2×2 对数 Wald 法得到 B 对 A 的 OR **1.22222**、区间约 **0.474–3.149**、P 约 **0.678**。假设 A 组病例仍为 10，而把表列 n=61 用作分母，则百分率为 **16.4%**、二项区间为 **8.2–28.1%**。这提示应分别列出二线治疗人数及缓解可评估人数。

## 随访区间的对应关系

[发表论文统计方法](https://pmc-oa-opendata.s3.amazonaws.com/PMC13079909.1/PMC13079909.1.pdf#page=7)及[随文方案](https://pmc-oa-opendata.s3.amazonaws.com/PMC13079909.1/41392_2026_2639_MOESM2_ESM.pdf#page=94)均说明随访以反向 Kaplan–Meier 中位数汇报。对常用的曲线点置信带反演，若下界曲线始终在估计曲线下方、上界始终在上方，则三条曲线越过 50% 的时间也依次排序：中位数在由两界得出的区间内。原文的 68.4 和 76.45–97.97 由同一句指向同一指标。2022 年[作者会议初稿](https://doi.org/10.1200/JCO.2022.40.16_suppl.3504)另报告 51.2 个月、区间 43.3–57.4；它属于较早的分析，不替代本次点值或区间。

## 仓内复现和公开排重

[evidence.json](evidence.json)保存字段、出处、原版字节数与 SHA-256。`python verify.py` 反解二项与泊松尾概率、穷举分母并重算 OR；`--scipy` 用另一实现交叉确认，`--sources` 核验六件原始载体并复取正文、表 2 和方案文本（需 `pdftotext`）。

截至 2026-12-18 UTC，按 DOI、注册号及数值核对了[期刊](https://doi.org/10.1038/s41392-026-02639-y)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/41980919/)、[Crossref](https://api.crossref.org/works?filter=updates:10.1038%2Fs41392-026-02639-y&rows=5)、[Blacklight](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv)、[Handmer](https://science.caseyhandmer.com/alzheimers/)、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)及 [Evidence Guide](https://evidence.guide/paper-checks?scheme=doi&value=10.1038%2Fs41392-026-02639-y)。检索词与结果见[仓内记录](evidence.json)。

## 证据边界

区间逐端相符提示可能的计算口径，不能从成文数据判定实际程序或解释为何选用两种模型。左侧二线 n=60 是按已列区间与 OR 方法对印刷值的重建；若 n=61 指接受二线治疗人数，两者可以并存，但列内需要标明。常用曲线反演性质不决定真实点值或上、下限，未知替代方法需作者说明。主要疾病控制终点与上述比例不是同一个估计，也不能据此判断动机。公开检索有覆盖边界，PubPeer 仅取得网页外壳。
