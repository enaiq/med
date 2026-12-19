# 肝癌仑伐替尼耐药：转录组来源登记、成瘤模型和临床补表核查

## 发现

1. **图2的 HuH-7 转录组项目中，8 个运行同时带有 DNBSEQ-G400 平台标签和 `ONT_…_clean.fq.gz` 文件别名。** [NCBI BioProject PRJNA1131297](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1131297) 的四个亲本、四个耐药运行全部登记为 `SINGLE`，每个 spot 平均 **929.12–1,036.98 个碱基**；[DNBSEQ-G400RS 厂家手册](https://en.mgi-tech.com/Uploads/Temp/file/20191223/5e007f7f6da8c.pdf#page=5) 的标准单端最长档为 **400** 个碱基。期刊正文 p.12 Methods 写 `PRJNA11397`，p.13 Data availability 写 `PRJNA1131297`。
2. **图1j把组间检验和置信区间填在同一行。** 两个分母 **2,237,898**、**251,142** 是成瘤起始频率的倒数点估计，`95% CI` 行填的是 `p value 0.00217`。从图示计数复算，组间单击模型检验 **P=0.00217034**；同时将剂量斜率由固定 1 改为估计共同斜率时，斜率为 **0.4421、P=0.01127**；耐药组单独诊断 **P=0.00456**。
3. **临床补表两格偏离同表的对数 Wald 数值组合。** S6 病理分化校正后 HR 与 P 均印为 **0.553**，95% CI 为 **0.300–1.018**；由该效应和区间宽度反推约 **P=0.05736**。S7 年龄单变量 HR **0.459**、区间 **0.269–0.813**、P **0.008**；由该点估计和上界反推对称下界 **0.25914**。补表共有 24 组 HR、CI、P，22 组在原印舍入精度内与同一系数的双侧 Wald 推断相容。

## 1. 图2：项目、登记平台和量纲

[Shan 等，*Signal Transduction and Targeted Therapy* 9:249（2024），DOI 10.1038/s41392-024-01963-5](https://www.nature.com/articles/s41392-024-01963-5) 图2a–b以 HuH-7-LR 对 HuH-7 和 SNU-387-LR 对 SNU-387 两个 RNA-seq 比较共同上调的 156 个基因为通路分析入口。正式 [PDF](https://www.nature.com/articles/s41392-024-01963-5.pdf#page=12) p.12 右栏 RNA-seq 段为 `PRJNA11397`；[p.13 数据可得性段](https://www.nature.com/articles/s41392-024-01963-5.pdf#page=13) 印出 `PRJNA1131297`。NLM JATS 同样分别保留这两个拼法；同篇 [PRIDE 蛋白质组归档 PXD054805](https://www.ebi.ac.uk/pride/archive/projects/PXD054805) 的关联组学栏同时列出短号和长号。用 SRA 项目号按运行核对，ENA 表的 `read_count` 在这 14 行与 NCBI RunInfo 的 `spots` 完全一致。

| HuH-7 运行 | 组 | spots | bases | bases/spot | [ENA 运行 XML](https://www.ebi.ac.uk/ena/browser/view/PRJNA1131297) |
|---|---|---:|---:|---:|---|
| SRR29689292 | len-4 | 6,980,840 | 6,710,509,750 | 961.28 | [`ONT_…010008_clean.fq.gz`](https://www.ebi.ac.uk/ena/browser/api/xml/SRR29689292) |
| SRR29689293 | len-3 | 6,909,427 | 6,799,342,157 | 984.07 | [`ONT_…010007_clean.fq.gz`](https://www.ebi.ac.uk/ena/browser/api/xml/SRR29689293) |
| SRR29689294 | len-2 | 7,178,318 | 6,911,694,306 | 962.86 | [`ONT_…010006_clean.fq.gz`](https://www.ebi.ac.uk/ena/browser/api/xml/SRR29689294) |
| SRR29689295 | len-1 | 9,512,561 | 8,838,270,077 | 929.12 | [`ONT_…010005_clean.fq.gz`](https://www.ebi.ac.uk/ena/browser/api/xml/SRR29689295) |
| SRR29689296 | wt-4 | 6,991,976 | 7,250,542,882 | 1,036.98 | [`ONT_…010004_clean.fq.gz`](https://www.ebi.ac.uk/ena/browser/api/xml/SRR29689296) |
| SRR29689297 | wt-3 | 7,277,293 | 7,341,952,781 | 1,008.89 | [`ONT_…010003_clean.fq.gz`](https://www.ebi.ac.uk/ena/browser/api/xml/SRR29689297) |
| SRR29689298 | wt-2 | 7,175,083 | 6,783,220,484 | 945.39 | [`ONT_…010002_clean.fq.gz`](https://www.ebi.ac.uk/ena/browser/api/xml/SRR29689298) |
| SRR29689299 | wt-1 | 8,024,937 | 7,935,486,444 | 988.85 | [`ONT_…010001_clean.fq.gz`](https://www.ebi.ac.uk/ena/browser/api/xml/SRR29689299) |

ENA XML 将文件名同时记为运行别名和提交者标识；[NCBI 对 len-4 的正式记录](https://www.ncbi.nlm.nih.gov/sra/SRX25192439) 同样写 DNBSEQ-G400、SINGLE。Oxford Nanopore Technologies 的 [厂商资料](https://nanoporetech.com/about/quality-assurance-policy) 使用简称 ONT。**对照：**同一论文 [SNU-387 的 PRJNA1130017](https://www.ebi.ac.uk/ena/browser/view/PRJNA1130017) 有三个亲本、三个耐药运行，均登记 BGISEQ-500、PAIRED，平均 **296.99–298.09 bases/spot**，按两个生物学读端理解约为每端 148.49–149.04 bases。复现图2的关键是确认 HuH-7 实际平台、归档文件的处理层级以及生成 156 基因入口所用的分析输入。向编辑部核对的材料为仪器运行单、归档文件映射、基因计数矩阵和共同基因清单。

## 2. 图1：频率模型复核

[原刊 PDF p.3 图1i–j](https://www.nature.com/articles/s41392-024-01963-5.pdf#page=3) 的阳性计数，按剂量 10,000、100,000、1,000,000 从小到大排列，分别是 HuH-7 的 **0/5、0/5、2/5** 和 HuH-7-LR 的 **1/5、4/5、4/5**。图1i 的离体肿瘤照片中分别可数到 2 件和 9 件，和图1j 计数一致。按 [ELDA 作者文档](https://bioinf.wehi.edu.au/software/elda/) 的 Poisson 单击模型拟合，组间 P 值重现；耐药组拟合概率从小至大是 **3.90%、32.85%、98.13%**，图示比例是 **20%、80%、80%**。耐药组模型与按剂量分别拟合的饱和模型比较为 **P=0.00819**，两组整体比较为 **P=0.03821**。

把每个剂量的阳性总数固定，用超几何分布枚举同剂量的 5:5 分配，再比较两组总阳性数，得到独立于剂量斜率的双侧条件精确检验 **P=0.01247**。这项计数对照保留了组间方向；约 **8.91** 的频率倍数来自固定斜率单击模型。按该模型的轮廓似然 95% 区间，频率倒数分别约为 **712,172–13,551,928** 和 **121,559–585,600**。

## 3. 临床补表、图版筛查和复现

- [Springer 原补件](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41392-024-01963-5/MediaObjects/41392_2024_1963_MOESM1_ESM.docx) 与 [NLM OA 镜像](https://pmc-oa-opendata.s3.amazonaws.com/PMC11412978.1/41392_2024_1963_MOESM1_ESM.docx) 字节一致。S6/S7 为 DOCX 原生 `word/media/image9.png`、`image10.png`。S6对应原文手术队列（两组 80+91，共 171），S7对应仑伐替尼队列（32+38，共 70）。假定同一个 Cox 系数和标准误，`log(HR) ± 1.96 SE` 得到区间，双侧正态尾概率得到 P。脚本将每个数字的印刷末位转换成舍入区间并求联合可行性。靶标自身的校正后行作对照：OS **2.825（1.454–5.487），P=.002**，PFS **2.030（1.131–3.642），P=.018**，两行均通过舍入检验。
- 图版分母：六篇的 **61 个图版表示**，其中锚点 7 份 PDF 内嵌、7 份 NLM 对应图和 10 份补件内嵌图，陪同论文 37 份 NLM 图。筛查 **888 次跨篇图版对**和锚点 **300 次同篇（含自比）**。同图不同编码正对照（图5）得 383 个内点，合格窗口 120 个。图像筛查新增正式跨条件重合记录 **0**；统计和归档发现独立于宏观筛图。
- 复现：`python -m pip install scipy pymupdf` 后运行 `python verify.py cache > reproduced.json`。脚本只下载开放论文/附件和**测序元数据**。原 PDF 页码、对象号及哈希，完整 14 项交叉核对、图1j手录计数和补表全 24 行均在 [results.json](results.json)。[prior-checks.json](prior-checks.json) 留存 DOI、项目号、原图哈希、检索式、Blacklight、Metascience Observatory、PubPeer、Crossref、Retraction Watch 和 PubMed 的检查范围。沿用 [Casey Handmer](https://science.caseyhandmer.com/alzheimers/) 的源图、相似度和人工语义复核顺序。

## 适用边界

ENA 与 NCBI 交换 INSDC 记录，数值一致不是两次独立测序。仪器标签、文件别名和归档平均长度支持核对来源，不能单凭登记确定真实仪器、文库形态、后处理路径或分析输入；前处理产物及登记误填均待厘清。小样本单击诊断用渐近参考，部分组的批次差异也可造成斜率偏离。补表的反推以同一双侧对数 Wald 为条件，其他推断方法须以原始输出为准。公开排重有覆盖边界；本报告不判定科研不端、原始数据真伪或个人意图。
