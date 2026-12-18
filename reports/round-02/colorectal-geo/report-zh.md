# 结肠腺癌 11 基因复发模型：训练与验证队列的样本重叠

## 核实的问题

1. **标作独立验证的 GEO 子系列属于开发所用母系列。** [正文方法、表 1 和图 1](https://academic.oup.com/gastro/article/9/5/451/6357316)从 GSE17538 取 187 份样本、划分训练 93 份与测试 94 份，再将 GSE17536 的 145 份单列为独立验证。[GEO 子系列记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17536&targ=self&form=text&view=quick)标明 GSE17536 属于 GSE17538；两份库文件中，**177 个共有样本编号各自对应相同的 54,675 个表达数值**。[逐列核验输出](results.json)
2. **训练集与这项验证集有可计算的重叠下界。** 按论文所列数据来源，以明确的分期、复发状态及随访时间重建分组：纳入零随访时，按训练组四个分期的人数，至少 **47/93** 条训练记录也在这项验证内；以随访时间大于零重建时，样本量和[表 1](https://academic.oup.com/gastro/article/9/5/451/6357316)的各项汇总逐项吻合，且至少 **51/93** 条训练记录也进入验证。[推导和复算](verify_geo_overlap.py)
3. **摘要的 GEO 总数是两个角色的相加。** [摘要](https://pubmed.ncbi.nlm.nih.gov/34733531/)列 GEO 样本数 332；按正随访重建，187＋145＝332，按 GEO 样本编号去重则为 **187**。摘要将 145 与另一组 431 并列为外部验证；正文称 145 组为“independent internal validation set”。431 组来自另一数据源 TCGA。[摘要与正文 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC8560041.1/PMC8560041.1.xml)

4. **图 2C 的图注与事件色条：**[出版 PDF 第 5 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC8560041.1/PMC8560041.1.pdf#page=5)将图 2C 标作训练集；[表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8560041/#goab023-T1)给训练组 23 次复发。图中标记 Event=1 的颜色形成 **28 个**由 Event=0 颜色隔开的区段。在 187 个等距列中心取样时，42 个中心为事件色，与 187 人组的 42 次复发相符。[图版计数](figure2c-results.json)


5. **正文所指的 Cox 分析组与图 6B 所列人数和事件数。** [正文结果](https://pmc-oa-opendata.s3.amazonaws.com/PMC8560041.1/PMC8560041.1.pdf#page=5)将表 3 的 Cox 分析归于训练组，[表 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC8560041.1/PMC8560041.1.pdf#page=4)列该组 93 人、23 次复发；[图 6B](https://pmc-oa-opendata.s3.amazonaws.com/PMC8560041.1/PMC8560041.1.pdf#page=7)三行均标 187 人，图底列 42 次复发，与表 1 的 GEO 处理全集人数和事件数一致。图 6B 的三项调整后 HR 和 95% CI 与表 3 逐项相同。图列 AIC **355.02**；按常规单位权重 Cox 部分似然、三个系数计算，训练组 AIC 上界为 **214.50**。[原图转录与复算参数](figure6b-results.json)

## 文章、图表与公共数据

Cai 等，*Gastroenterology Report* 2021，9:451–460，[DOI 10.1093/gastro/goab023](https://doi.org/10.1093/gastro/goab023)。[中山大学](https://www.sysu.edu.cn/sysuen/info/1012/6461.htm)记载期刊由该校与牛津大学出版社联合出版；[PubMed](https://pubmed.ncbi.nlm.nih.gov/34733531/)列出版国为英国。本案是国内大学联合办刊论文对既有国外队列的再分析。

[母系列说明](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17538&targ=self&form=text&view=quick)列明下属系列。本次读取人源 Affymetrix GPL570 平台的三个 Series Matrix：GSE17538 的 238 条包含 Moffitt 子系列 GSE17536 的 177 条、Vanderbilt 子系列 GSE17537 的 55 条，以及 6 条标记为腺瘤的人源记录。GEO 记录的数值语义是经 RMA 处理的微阵列表达强度，样本身份取 GSM 编号，临床结局来自相同编号的元数据。

[三个下载地址、文件字节数及 SHA-256](results.json)和[复算脚本](verify_geo_overlap.py)在仓库中。原刊 [PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC8560041.1/PMC8560041.1.pdf)与 [XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC8560041.1/PMC8560041.1.xml)分别提供排版和可检索的结果；XML 文件 84,852 字节，SHA-256 `d98ec7d79174ff5bc9e508156dce773814fb48026ed1ab315f6014e4d6a7b8d7`。作者的[一页补件](https://pmc-oa-opendata.s3.amazonaws.com/PMC8560041.1/goab023_supplementary_data.pdf)为风险分与通路分相关图。

## 复算一：完整探针向量对照

先固定取数规则：按原探针顺序，对每份样本的全部表达数值文本逐行计算 SHA-256；另校验探针顺序的 SHA-256、唯一 GSM 及其临床特征。同一 GSM 在母、子系列的成对精确比较为正对照。两家机构的子系列全交叉配对作为对照。结果来自[同一次运行](results.json)：

| 数据集对 | 全部表达谱配对 | 完整数值列相同 | 共有 GSM |
|---|---:|---:|---:|
| GSE17538 × GSE17536 | 42,126 | 177 | 177 |
| GSE17538 × GSE17537 | 13,090 | 55 | 55 |
| GSE17536 × GSE17537 | 9,735 | 0 | 0 |

母子系列间完全匹配的每一列均对应同一 GSM；GSE17536 的 177 组临床字段也逐一相同。这里重复出现的是**同一次公共测定的两处目录呈现**，是数据仓库预定结构。

## 复算二：训练重叠的两个下界

GEO 临床字段为 `ajcc_stage`、`dfs_event (disease free survival; cancer recurrence)` 和 `dfs_time`。以分期 I–IV、复发事件有明确记录且时间可解析为基础资格：

| 队列与随访时间规则 | 条数 | I / II / III / IV 期 | 复发 | 男性 | 年龄 <65 |
|---|---:|---|---:|---:|---:|
| GSE17538，时间 ≥0 | 200 | 28 / 70 / 75 / 27 | 55 | 102 | 94 |
| GSE17538，时间 >0 | 187 | 28 / 70 / 75 / 14 | 42 | 99 | 85 |
| GSE17536，两种规则相同 | 145 | 24 / 55 / 56 / 10 | 36 | 76 | 62 |
| GSE17537，时间 ≥0 | 55 | 4 / 15 / 19 / 17 | 19 | 26 | 32 |
| GSE17537，时间 >0 | 42 | 4 / 15 / 19 / 4 | 6 | 23 | 23 |

**保留零随访。** GSE17536 满足基础资格的样本恰有 145 条；在公开数据及论文的分期和 RFS 完整性条件下，145 条验证记录即这个集合。来自该集合之外的合格样本，按分期最多为 4、15、19、17 条。[表 1](https://academic.oup.com/gastro/article/9/5/451/6357316)的训练组分期为 14、33、38、8 条。因此训练组至少与 GSE17536 重叠 max(0,14−4)＋max(0,33−15)＋max(0,38−19)＋max(0,8−17)＝**47 条**。

**正随访重建。** 排除 13 个记录为复发、随访时间为零的样本后，母集 187 条、子集 145 条。两组的分期、复发数、性别和年龄低于 65 岁的人数，与原表各列均相符。187 条内仅有 42 条在 GSE17536 之外，故 93 人训练组与该验证组的交集至少为 **93−42＝51**。这是集合下界，独立于 100 次随机划分中最终选取的那一次。

## 图 2C：直接计数图例中的事件色

[原刊图版](https://pmc-oa-opendata.s3.amazonaws.com/PMC8560041.1/goab023f2.jpg)以横向色条标注 Event=1（粉红）和 Event=0（黄绿）。从 PDF 的嵌入图和 PMC 的单幅 JPG **分别解码同一张图**。在预定色条范围，对四条或五条水平扫描线用 R−G>0 与 >10 两种规则分类，18 种载体／扫描线／阈值组合皆得 28 个粉红区段。主分析对所选扫描线取列均值，以 R−G>10 分类，两种载体均出现 54 次颜色转换：色条首尾均为事件色，所以粉红区段数是 28。

一人一列时，23 次事件最多形成 23 个分离的事件色区段，即使相邻事件合并。对固定绘图区按表 1 的样本量分别划等宽列：原刊 PDF 中 54 个颜色边界到最近列界的平均像素距离在 93 列时为 2.091、187 列时为 0.324；PMC 单幅 JPG 分别为 1.652 和 0.406。按 187 个列中心取色，两种载体都读到 42 个事件色中心。公开数字见[表 1 与图 2C](https://pmc.ncbi.nlm.nih.gov/articles/PMC8560041/)；脚本见 [verify_figure2c.py](verify_figure2c.py)，运行 `python verify_figure2c.py`（PyMuPDF、Pillow、NumPy；可用 `--pdf`、`--jpg` 传入本地原件）。坐标、原件哈希和完整栅格对照输出见[结果](figure2c-results.json)。

## 图 6B：直接核对 Cox 分析所标人群

在[同一原刊 PDF 第 7 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC8560041.1/PMC8560041.1.pdf#page=7)逐项对读表 3 与图 6B：TNM 分期 2.083（1.394–3.112）、性别 0.944（0.509–1.751）、风险分 1.480（1.300–1.690）。这是与图 2C 色条计数分开的证据。

在常规单位权重 Cox 模型中，零系数处各事件的风险集分母至多为 93，同一时点事件的 Breslow 或 Efron 分母也满足这一上界。部分似然最大值至少达到零系数处的取值，因此最大值对应的负对数部分似然至多为 23×ln(93)。计三个参数，AIC 上界为 2×[23×ln(93)＋3]＝214.4995767；图中的 355.02 对应负对数部分似然 174.51。可运行 `python -c 'import math; print(2*(23*math.log(93)+3))'`。[原图转录](figure6b-results.json) · [R survival：logLik.coxph](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/logLik.coxph.html)

按前述正随访重建，处理全集 42 次复发，其中 GSE17536 有 36 次，集外只剩 6 次；故训练组 23 次复发至少有 **17 次**落在此验证组内，测试组 19 次至少有 **13 次**。[重建输出](results.json)

## 对预测结果的具体影响

[结果和图 3D/E](https://academic.oup.com/gastro/article/9/5/451/6357316)分别报告 GSE17536 面板的 1、3、5 年 AUC 为 0.880、0.788、0.816；TCGA 的三项为 0.541、0.672、0.704。按上述重建，前者的验证组含开发样本；后者是论文另行报告的跨来源结果。

## 复现与既有记录

运行 `python verify_geo_overlap.py`（Python 3 标准库，约下载 139 MB）；也可运行 `python verify_geo_overlap.py --directory 本地目录`，读取三个原名的压缩文件。比较[结果文件](results.json)中的分母、临床汇总、哈希和下界。报告仅展示汇总值。

[既有综述 §4.3](https://www.mdpi.com/2673-7426/6/6/134)已提醒 GSE17538 与 GSE17536/37 的包含关系及独立性风险。[2016 年的样本重复研究](https://www.oncotarget.com/article/7956/text/)也讨论结直肠癌 GEO 数据的技术重复。这里独立核对的是 Cai 2021 论文的具体 145/187 条目、训练重叠下界以及相应 AUC 面板。按 DOI、PMID、PMCID 与题名检索 [Blacklight 数据表](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv)、[Handmer 原调查](https://science.caseyhandmer.com/alzheimers/)、[Crossref](https://api.crossref.org/works/10.1093/gastro/goab023)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/34733531/) 及 [Evidence Guide](https://evidence.guide/paper-checks?scheme=doi&value=10.1093%2Fgastro%2Fgoab023)，查询记录见[排重与版本清单](prior-checks.json)。


[2018 年另一组团队](https://pmc.ncbi.nlm.nih.gov/articles/PMC6175542/)在各自的研究中主动处理了这一 GEO 系列族的重复记录。另按本案 DOI、题名和图 6B 组别词查找公开质疑；PubPeer 页面在所用环境返回空白。

## 证据边界与说明

GSM 标识一次公开测定。逐列一致支持同一表达谱被两个 accession 收录；不能推及两个不同 GSM 是否来自同一人，也不表示原数据制作方伪造测量。样本数下界以公开矩阵对应论文所述数据来源为前提。文中未明确说明零随访规则，51 及并集 187 是与各公开汇总相符的重建；47 使用较宽时间规则。实际训练交集人数与每一条训练分配仍需作者使用的清单确认。不能从这里推出 AUC 偏差的具体幅度、推翻 TCGA 分析或判断作者动机。公开检索不覆盖所有讨论，本文不主张全球首报。

图版关系以 Event 对应表 1 的复发、一列表示一份样本为条件。若图中另用结局或重复绘列，需要图例或作图记录说明。187 列、42 事件的对应关系支持核实图注和作图子集，不足以鉴别某个样本的身份、确认训练分配或推断实际拟合使用的病例。两种图版是同一出版图的两个载体，并非两次独立实验。

图 6B 的 AIC 核对以图底统计量为该三系数模型的通常部分似然 AIC 为条件；如采用权重、不同似然或独立作图数据，需要核对拟合对象和绘图输入。图表直接支持核对所标分析人群，实际拟合样本仍需原模型框架确认。
