# 第八轮｜胃癌验证所用细胞型与 TCGA 对照分母

## 核查发现

1. **国内原刊：缺氧与药敏验证使用的同一货号带有 HeLa 分型。** 南京医科大学期刊 *Journal of Biomedical Research* 的 Cheng 等研究（2026）在第 630 页将 UbiGene **YC-C055** 写为 STR 鉴定的人胃癌细胞，用它完成图 1H 的 CA12 缺氧验证和补图 S5B/C 的两种药物对照。该货号官方手册的样本与 ATCC HeLa 的 **8/8 个核心常染色体位点**全型相同，17/18 个共同报告位点相同；手册将该产品列为 HeLa 污染。其 20/20 个共同位点也逐格复现武汉大学中国典型培养物保藏中心 2017 年发表的 SGC-7901a1 型。[原刊 §Cell culture、图 1H、药敏结果](https://doi.org/10.7555/JBR.39.20250238)；[产品手册第 1–2 页](https://www.ubigene.com/instruction/product/Cell%20Use%20Instruction%20-%20SGC-7901%20Cell%20Line.pdf)；[ATCC CCL-2](https://www.atcc.org/products/ccl-2)；[Huang 等表 3](https://doi.org/10.1371/journal.pone.0170384)。
2. **同篇图中亚洲正常组为 17，两个公开 RNA 档案的同名分层分别为 8 和 7。** 原版 PDF 补图 S1C 的 14 行均画出 **17** 个正常组织列及 **64** 个肿瘤列；图 1E 将亚洲、白人组分别与各自正常组织比较。以 GDC 病例记录的 race 字段连结原刊指定门户 UCSC Xena 的 TCGA-STAD HiSeqV2 公开表达档案，共 **8** 个亚洲正常样本；GDC 开放 STAR RNA 表达档案为 **7** 个。改用独立发布的东亚或东亚加南亚祖源，在 50%、80% 阈值下计数同为 **8、7**；90% 阈值下，保留同一病例不同材料的分歧，范围为 **6–8、5–7**。各计入唯一缺少祖源的正常样本后，宽口径上界分别是 **9、8**。[原刊图 1E](https://pmc.ncbi.nlm.nih.gov/articles/PMC13851467/)；[原版补图 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13851467.1/jbr-40-6-628-S1.pdf#page=2)；[Xena HiSeqV2 元数据](https://tcga.xenahubs.net/download/TCGA.STAD.sampleMap/HiSeqV2.json)；[NCI GDC 祖源数据](https://gdc.cancer.gov/about-data/publications/CCG-AIM-2020)。
3. **国际对照：期刊报告表与正文列出的三种细胞来源、登记状态相冲。** Wu 等 *Nature Communications*（2025）的 Reporting Summary 第 3 页在来源栏填 ATCC、在常见误识别栏填 0 项；其正式 PDF 第 11 页列出六条细胞系，三条来自 ATCC，另三条为 UbiGene YC-C055、UbiGene YC-C081 与 Beyotime C6123。三个名称均列于 ICLAC v13：SGC-7901 和 BGC-823 列 HeLa，MGC-803 列 HeLa 与未知细胞的杂合系。YC-C081 的 20/20 个共同位点复现 2017 年的 MGC-803b1，其中 Penta E 有四个等位型 7、10、16、17；C6123 供应商峰图与 ATCC HeLa 的 **7/8** 个核心位点全型相同。[正式正文](https://doi.org/10.1038/s41467-025-66319-1)；[Reporting Summary 第 3 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC12749498.1/41467_2025_66319_MOESM2_ESM.pdf#page=3)；[ICLAC v13](https://iclac.org/wp-content/uploads/Cross-Contaminations_v13_distribution.xlsx)；[YC-C081 手册第 1–2 页](https://www.ubigene.com/instruction/product/Cell%20Use%20Instruction%20-%20MGC-803%20Cell%20Line.pdf)；[C6123 手册第 1–3 页](https://www.beyotime.com/Manual/C6123%20BGC-823%20%28Human%20Gastric%20Cancer%20Cells%29.pdf)。

## 可复算的原件对照

### 第 1、3 项：STR 与实验角色

STR 是用于比较样本身份的一组遗传标记。比对按位点取等位值集合，统一 12.0 与 12 等格式。AMEL 独列，核心分母为八个常染色体 STR 位点。UbiGene 中国与美国域名的 YC-C055 PDF 下载件字节相同。两份 UbiGene 手册各有 21 个样本位点，脚本逐行读取**样本列**，另外从 Huang 等出版商 XML 读取原始表 3，并核对原 PDF。C6123 的九个位点由中文说明书第 2–3 页电泳峰直接转录。

| 原始料与对照 | 共同核心位点：全型相同 / 可比较 | 扩展对照 |
| --- | ---: | --- |
| YC-C055 与 ATCC HeLa CCL-2 | 8/8 | 17/18；FGA 为 21 对 18,21 |
| YC-C055 与公认胃癌系 ATCC AGS CRL-1739 | 0/8 | 同一读表和比较流程的异型对照 |
| YC-C055 与 Huang 2017 SGC-7901a1 | 8/8 | 20/20；两份资料各独有一项位点 |
| YC-C081 与 Huang 2017 MGC-803b1 | 8/8 | 20/20；杂合身份另见 [Cao 等](https://doi.org/10.1002/ijc.34677)和 [Yang 等](https://doi.org/10.1007/s13577-023-01011-4) |
| C6123 与 ATCC HeLa CCL-2 | 7/8 | 差异位置 D13S317：12,14 对 12,13.3；含 AMEL 为 8/9 |

Cheng 图 1H 的细胞验证与同篇图 1G 的患者组织定位属两种材料。补图 S5B/C 以该细胞系的两种药物反应支持模型预测。原生图中的浓度点数量与方法记载分别相符。这明确了身份问题落在哪一部分实验。

Wu 论文将 **AGS-R 与 MGC-803-R** 并列用于顺铂耐药机制和动物验证：主图 2/4 与补图 S2/S5 是对应实验，补图 S8E–K 另列 BGC-823、MGC-803-R 的体内项目。公开同行评议原 PDF 第 2、13 页也按两种胃癌细胞系表述此对照。独立胃癌系 AGS、患者来源类器官和患者组织/移植结果具有各自的证据来源。正文说由 Mayo Clinic MGF 做 STR；填表说各商业来源提供 STR 信息。两种流程可以并存，填表的来源与误识别字段有可逐项核对的出版差异。[Wu 正文图 2/4/7](https://pmc.ncbi.nlm.nih.gov/articles/PMC12749498/)；[补图 S2、S5、S8](https://pmc-oa-opendata.s3.amazonaws.com/PMC12749498.1/41467_2025_66319_MOESM1_ESM.pdf)；[公开同行评议原件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12749498.1/41467_2025_66319_MOESM3_ESM.pdf)。

### 第 2 项：RNA 档案和同篇阳性对照

| 样本口径 | 亚洲正常 | 亚洲肿瘤 | 白人正常 | 白人肿瘤 |
| --- | ---: | ---: | ---: | ---: |
| Cheng 补图 S1 对照列、图注 | 17 | 64 | 17 | 238 |
| Xena HiSeqV2，450 个表达样本列 | 8 | 87 | 19 | 260 |
| GDC STAR - Counts，448 个开放 RNA 文件 | 7 | 87 | 21 | 260 |

样本由病例键连接报告种族，分 Solid Tissue Normal、Primary Tumor，逐组按独立样本键去重。两个公开版本也按独立病例计数，表中四组的病例数等于样本数。GDC 的**全部生物样本**有 21 个亚洲正常样本；上表考察同时具备公开 RNA 表达文件的子集。遗传祖源敏感性使用 Carrot-Zhang 等公开的 [Admixture_by_sample](https://api.gdc.cancer.gov/data/1300fae0-278d-4c73-8218-c140eee4f7fc)，独立于病例表型。相同病例有多个公开祖源值时逐病例取阈值判定的上下界。[GDC 两个请求的完整地址](results.json)；[祖源原始论文](https://doi.org/10.1016/j.ccell.2020.04.012)。

同篇临床图 6 作为阳性对照：从出版 PDF 原生线段恢复汉族 20 例、蒙古族 14 例的整人数台阶，以及 0、5、10、15、20、25 月共 12 个风险格。两组自同一整人数序列计算的 log-rank **P=0.0420969**，与图中标值 0.042 同精度吻合。此队列与图 1E 的公共表达分层分开。[原版第 642 页图 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC13851467.1/PMC13851467.1.pdf#page=15)。

## 复算与排重

运行 `python verify.py originals --download > check.json`，需要 Poppler、PyMuPDF 和 openpyxl。[脚本](verify.py)处理论文定稿 PDF/JATS、补图、手册、原始 STR 表及索引。复算记录包含原始链接、SHA-256、样本全型对照、各档案分母和图形台阶，仓库只公开汇总数据。[本次复算](results.json)；[核查排重记录](prior.json)；[排重脚本](verify_prior.py)。

## 范围与待验证材料

ICLAC、Huang 等及两个 MGC-803 原始验证已报告通用细胞身份；本轮新增的是逐货号、逐原表、逐发表验证及报告表字段的核对，以及公开 TCGA RNA 分母和祖源敏感性。Blacklight、Metascience Observatory、Handmer 及 Evidence Guide 的已查索引未匹配两个被核 DOI；公开题名、DOI 及更正检索未检得同项核查，PubPeer 直接覆盖范围未能确认。

供应商现行手册及既有公开图谱无法替代论文所用冻存批次的完整电泳数据，不能据此推断批次历史、操作动机或期刊处理结论。TCGA 论文只给通用 Xena 入口，未列图 S1 的样本条码、表型版本、RNA 数据发布版本或外部补入规则；本文结果为两个明确定义快照及其公开祖源口径，不排除作者使用另一版有来源的矩阵或分组。待核原始材料为两篇的实际细胞批次与电泳记录、JBR 的图 S1 纳入清单及分组规则；患者材料和临床疗效估计均有各自的证据限定。
