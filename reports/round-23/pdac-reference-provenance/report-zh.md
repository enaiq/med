# 胰腺癌转移图谱：22份“健康供者”组的取样来源与两个跨组标签

1. **Liu 等 2025 图1将22份胰腺组织列为健康供者组（HD）。按补图1m与原刊取样说明的类别（本地2份按 Liu 等 Methods 归类），这22份对应三种外科来源：9份来自确诊胰腺导管腺癌患者的配对癌旁，3份来自其他器官肿瘤患者，10份来自非恶性胰腺肿瘤手术患者。** 10份由 Peng 队列的8份和本地2份组成。 [Liu 等原刊图1](https://www.nature.com/articles/s41392-025-02265-0/figures/1)；[补图1原件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12146409.1/41392_2025_2265_MOESM1_ESM.docx)；[GSE205049](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205049)；[Peng 等原刊取样](https://pmc.ncbi.nlm.nih.gov/articles/PMC6796938/#:~:text=PDAC%20patient%20samples)
2. **补图1m的同两个本地代码各出现两次（列12与29、列13与30），分别列入 HD 和无转移 PDAC 原发组（Primary_NM）。** 同文取样方法把本地 HD 组织归于非恶性胰腺肿瘤手术患者，把 Primary_NM 归于 PDAC 患者。补图按同代码合并得到34个供者标签；把这两个本地 HD/Primary_NM 对视为四名不同供者、其余配对照原图，则合计36名。 [Liu 等 Methods](https://www.nature.com/articles/s41392-025-02265-0#Sec14)；[原刊补图1e、1m](https://pmc-oa-opendata.s3.amazonaws.com/PMC12146409.1/41392_2025_2265_MOESM1_ESM.docx)
3. **GSE205049 的9个癌旁标签在 HD 与 Primary_NM 两组之间逐一对应。** GEO 的18条登记构成9名 PDAC 受试者各一份癌旁和一份肿瘤；两种组织的细胞登记均注明 CD45+。图中以两类组织展示的是同一批供者的两次组织取样。 [原始登记及18条样本记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205049)；[GSE205049 原始论文](https://doi.org/10.1053/j.gastro.2023.05.036)；[Liu 等补图1m](https://pmc-oa-opendata.s3.amazonaws.com/PMC12146409.1/41392_2025_2265_MOESM1_ESM.docx)

## 核查对象与图例

Liu 等，*Single-cell transcriptional dissection illuminates an evolution of immunosuppressive microenvironment during pancreatic ductal adenocarcinoma metastasis*，*Signal Transduction and Targeted Therapy* 10:182（2025），[10.1038/s41392-025-02265-0](https://doi.org/10.1038/s41392-025-02265-0)。图1a列出组织层分组，图1b以 healthy donors 全称标健康基线并计数各组细胞。其中国主办来源和比较框架见[期刊信息](https://www.nature.com/sigtrans/about)。

| 图1a、1b 组 | 组织数 | 细胞数 |
|---|---:|---:|
| HD | 22 | 26,786 |
| Primary_NM，无转移原发 | 17 | 43,928 |
| Primary_HM，伴肝转移的原发 | 6 | 26,281 |
| HM，肝转移 | 6 | 35,120 |
| 合计 | 51 | 132,115 |

图1分组与 Methods 的51份组织相符。Fig. S1c区分不同技术和来源，Fig. S1e按供者代码着色，Fig. S1m在每根柱下同时印供者代码和组织类型。复现以 NLM 归档的**原始补件 DOCX**为底本，直接从 `word/media/image1.jpeg` 解出补图；原图大小1,296 × 1,978 px。[results.json](results.json) 提供该 JPEG 摘要和核对窗，[panel-map.csv](panel-map.csv) 为按从左到右顺序读出的分段。 [正式 PDF 第2页结果、第4页图注](https://pmc-oa-opendata.s3.amazonaws.com/PMC12146409.1/PMC12146409.1.pdf#page=2)；[正式图注 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12146409.1/PMC12146409.1.xml)

## 1. 22份 HD 来自哪些组织

| 补图1m列序（从1开始） | 进入 HD 的组织 | 原始采样定义 | 同图中的另一组织组 |
|---|---:|---|---|
| 1–11 | 11，Peng／CRA001160 | PUMCH 病理选取无可见炎症的外科胰腺对照：3名其他器官肿瘤患者、8名非恶性胰腺肿瘤患者 | 同来源另有6份 PDAC 肿瘤被归入 Primary_NM，列23–28 |
| 12–13 | 2，本地 | 本文取样 Methods 写为非恶性胰腺肿瘤手术组织 | 两个图上代码又见 Primary_NM 列29–30 |
| 14–22 | 9，GSE205049 | 9名 PDAC 患者各自的癌旁正常组织 | 同样9个公开编号的原发肿瘤在 Primary_NM 列31–39 |
| 合计 | 22 | HD 是下游共同标签 | 各来源保持不同的供者和取样定义 |

Peng 等发表于中国主办的 *Cell Research*，2019，DOI [10.1038/s41422-019-0195-y](https://doi.org/10.1038/s41422-019-0195-y)。其 Methods 明载3＋8的组成；原始[表 S1（XLS）](https://static-content.springer.com/esm/art%3A10.1038%2Fs41422-019-0195-y/MediaObjects/41422_2019_195_MOESM7_ESM.xls) 的 `sheet1!A27:B37` 中，11条胰腺对照均注明相应的手术病理类别；`A3:B26` 是24条原始 PDAC 肿瘤记录。程序只对这些诊断类型作分组计数。另一项公开重分析也逐项列明3＋8，作为来源阳性对照。 [Peng 等原始 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6796938/#:~:text=PDAC%20patient%20samples)；[独立引用对照](https://www.nature.com/articles/s41467-025-56894-8)

GSE205049 的原始论文题为 *Spatially Resolved Multi-Omics Single-Cell Analyses Inform Mechanisms of Immune Dysfunction in Pancreatic Cancer*。在 GEO 的 series SOFT 中设计注明9组 PDAC／癌旁配对；sample SOFT 中每个公开序号均有一条 `PDAC` 和记为 `Adjacent Normal Tissue` 的一条，病理字段与标题一致。补图1m公开标签正好将这9对的两臂画在两个组。这个分区与“独立健康供者 vs 患者”是两个不同的比较定义。 [GSE205049 原登记](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205049)；[原论文](https://doi.org/10.1053/j.gastro.2023.05.036)

## 2. 两个本地代码与51份组织／34人

补图1e有34个供者图例代码：Peng 来源17个（11个参考、6个肿瘤），GSE205049 9个，本地8个。以补图1m的组织标签核算，得到 **51 − 9 − 6 − 2 = 34**：

* 9个 GSE205049 代码在癌旁与原发各出现一次，原始登记明确配对。
* 6个本地肝转移病例代码在 Primary_HM 与 HM 各出现一次；原刊同样明确两份病灶配对。
* 最后2个合并来自本地 HD 和 Primary_NM 中重复使用的代码，具体定位为列12与29、列13与30。

前两类是明示的配对阳性对照。最后一类需按取样归属核对：Methods 的取样段把 HD 写为非恶性胰腺肿瘤手术患者，同时将 NM 等组织组写为 PDAC 患者。34是实际公开代码的总数，“代码相同”与“组织来自同一人”在此处是两个待对齐的声明。 [Methods：取样、数据汇总](https://pmc-oa-opendata.s3.amazonaws.com/PMC12146409.1/PMC12146409.1.pdf#page=14)；[补图1e、1m原件](https://pmc-oa-opendata.s3.amazonaws.com/PMC12146409.1/41392_2025_2265_MOESM1_ESM.docx)

## 3. 复现与既有记录

```bash
python -m pip install pillow xlrd pymupdf
python verify.py --cache source --output recheck.json --figure-dir review-figures
cmp results.json recheck.json
```

[sources.json](sources.json) 给出图版、补件、病理补表和 GEO 元数据原件地址、字节数与 SHA-256。程序自动读取原始 XLS 诊断总数、18条 GEO 元数据的配对和主文数值；左到右的柱标签由原始像素人工读出，脚本按 [panel-map.csv](panel-map.csv) 重算。图像窗本地生成。2026-12-19 UTC 的已刊更正、PubPeer、PubMed、Crossref、Retraction Watch、Blacklight 与 Metascience Observatory 对照与检索式见 [prior-checks.json](prior-checks.json)。Peng 原文已刊[作者署名更正](https://www.nature.com/articles/s41422-019-0212-1)，更正范围为作者贡献标注。

## 解释边界

手术取得的组织学正常区域仍可用作既定比较的参照；把它称为独立健康供者基线会改变读者对比较对象的理解。两个本地重复代码可能对应配对组织、代码复用或可澄清的临床分类情形；仅凭成图无法判定真实身份。即使36的反事实标签数成立，也以保持其他配对结构并假定各来源无额外人员交叠为条件。原刊对免疫和非免疫细胞分别呈现若干比例；CD45+来源事实不能直接推出具体效应变化。此文只核对取样标签、配对和计数，未据此判断作用机制或主观行为。登记搜索本身有覆盖边界；上游组织来源和公开配对为原作者已披露，本轮新核对的是这两批来源与该下游图例及本地编号的对应。
