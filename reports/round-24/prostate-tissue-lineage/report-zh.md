# 前列腺癌谱系图谱：两株模型的取材部位与来源、状态的共线关系

1. **Ding 等把 VCaP 的取材部位标为淋巴结，把 22Rv1 标为骨。** 正式建系记录将 VCaP 追溯到椎骨转移灶，将 22Rv1 追溯到异种移植模型 CWR22R，其人源亲代 CWR22 来自原发前列腺癌。两株均用于补表 S7 支撑分子亚型的模型对照。 [原刊表 S7](https://pmc.ncbi.nlm.nih.gov/articles/PMC11893346/#:~:text=Table%20S7.)；[VCaP 建系](https://pubmed.ncbi.nlm.nih.gov/11317522/)；[22Rv1 建系](https://pubmed.ncbi.nlm.nih.gov/10462204/)；[CWR22 建系](https://pubmed.ncbi.nlm.nih.gov/7525052/)
2. **Ding 等图2–3的三个临床状态由数据来源完全划分。** 6个去势抵抗癌（CRPC）全部来自 D1，12个初治癌来自 D2、D3，3位正常供者全部来自 D4。来源与状态同时建模时，21个供者、6列设计矩阵的秩为 **4**。D4 的16个公开文库来自3人，其中10库按特定细胞类别富集。 [原刊 Methods、图1–3、表 S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11893346/)；[正常源 GSE117403](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117403)
3. **独立的 Li 等治疗前后图谱有6人、9件组织和2名真正前后配对者。** 4件治疗前组织均为穿刺活检，5件治疗后组织均为前列腺切除标本；其中一名配对者贡献两件治疗后组织。以供者分层后，“取样方法”和“治疗时点”仍为同一列。 [Cell Research 图1及正文](https://www.nature.com/articles/s41422-024-01025-z/figures/1)；[正式表 S1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41422-024-01025-z/MediaObjects/41422_2024_1025_MOESM10_ESM.xlsx)

## 一、模型的原始组织来源

Ding 等，《Chinese Journal of Cancer Research》37:90–114（2025），[10.21147/j.issn.1000-9604.2025.01.07](https://doi.org/10.21147/j.issn.1000-9604.2025.01.07)。该刊由[中国抗癌协会主办](https://www.cjcrcn.org/about.html)。其结果段把 CCLE 模型的分子分型用作分类体系的外部比较，表 S7 的字段名为 `Sample site`。 [该刊原文及表 S7](https://pmc.ncbi.nlm.nih.gov/articles/PMC11893346/#:~:text=Assigned%20molecular%20subtype%20and%20basic%20characteristics)

| 模型 | 补表 S7 的 `Sample site` | 原始来源 |
|---|---|---|
| VCaP | Lymph node | 椎骨转移病灶。[原始建系](https://pubmed.ncbi.nlm.nih.gov/11317522/)；[ATCC CRL-2876](https://www.atcc.org/products/crl-2876)；[Cellosaurus CVCL_2235](https://www.cellosaurus.org/CVCL_2235) |
| 22Rv1 | Bone | CWR22R 衍生模型，亲代人源材料为原发前列腺肿瘤。[22Rv1 原始建系](https://pubmed.ncbi.nlm.nih.gov/10462204/)；[CWR22 原始建系](https://pubmed.ncbi.nlm.nih.gov/7525052/)；[Cellosaurus 模型记录](https://www.cellosaurus.org/CVCL_1045) |
| PC-3 | Bone | 骨转移病灶，来源同字段阳性对照。[CVCL_0035](https://www.cellosaurus.org/CVCL_0035) |
| LNCaP-Clone-FGC | Lymph node | 左锁骨上淋巴结，来源同字段阳性对照。[CVCL_1379](https://www.cellosaurus.org/CVCL_1379) |

在 22Rv1 的材料链中，患者疾病传播范围、供给亲代的取材部位、现用细胞模型的直接出处是不同记录。这里比较的是表头指定的**取材部位**。VCaP 的原始建系、人类细胞资源目录与保藏编号对此字段一致。

## 二、病例来源、细胞分选与可分离的比较

| 来源（论文分组） | 正常 | 初治癌 | CRPC |
|---|---:|---:|---:|
| D1，[GSE137829](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137829) | 0 | 0 | 6 |
| D2，[GSE157703](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157703) | 0 | 2 | 0 |
| D3，本地样本 | 0 | 10 | 0 |
| D4，[GSE117403](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117403) | 3 | 0 | 0 |

图2E 比较各细胞亚型按临床组的观察数/期望数，图3B–I显示12件初治癌与6件 CRPC 的细胞状态及拟时序。将模型设为截距、D2/D3/D4 来源指示、初治和正常状态指示，则逐行有 `初治 = D2 + D3` 与 `正常 = D4`。精确有理数消元给出秩4；让一条模拟观测在同一来源内改属另一状态时，秩上升至5，作为检查。两类状态与来源共享解释自由度。图3B–I若仅取18件肿瘤，去掉正常来源和正常状态后，4列设计矩阵的秩为3。 [原刊图2–3与表 S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11893346/)

表 S2 列出 D4 的16条库记录；按原始 GEO 供者前缀，各人对应2、6、8库。其中6库面向混合活细胞，10库面向指定上皮或间质类别。参照设计中的分选会影响进入图2E比例的细胞构成。表 S5 是另一个单位：D3 本地10人的合格细胞合计57,802，细胞数最多的三位贡献37,065（64.12%）。两类数字分别重算自公开表或 GEO。 [表 S2、S5 原件正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11893346/)；[Henry 等正常人体图谱](https://pubmed.ncbi.nlm.nih.gov/30566875/)

图3J的外部 bulk 证据是另外的设计。官方 GSE70768 里确登记13份 CRPC、113份原发肿瘤与73份良性组织。补图2H 的 GSE6811 则注明25份难治组织来自18人，宜保留组织层与供者层的差别。 [GSE70768](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70768)；[GSE6811](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE6811)

## 三、纵向与图像阳性对照

Li 等 [10.1038/s41422-024-01025-z](https://doi.org/10.1038/s41422-024-01025-z) 的表 S1 `Sheet1!Q4:Q9` 每行对应一名供者，分号分隔其标本。四人有治疗前标本、四人有治疗后标本，交集两人；其中一人有两件治疗后标本。原刊图1、Results 与表 S1 对时点和取样方法的对应一致。把6列供者指示与2列完全相同的时点、取样方法并列，秩为7。 [原刊 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11701123.1/PMC11701123.1.pdf)；[表 S1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41422-024-01025-z/MediaObjects/41422_2024_1025_MOESM10_ESM.xlsx)

图3d 同一视野的合并图与 DAPI 通道为图像阳性对照。脚本从原始 PDF 第4页 xref 192 以原像素裁取比较窗，同视野合并图与 DAPI 的灰度相关为 .9103，跨组视野的相同窗作对照为 .0256。已刊[作者更正](https://www.nature.com/articles/s41422-025-01097-5)涉及图6b散点与图6j一张复用图，列为既有事项。原刊坐标、度量与源 PDF 校验和见 [results.json](results.json)、[sources.json](sources.json)。

## 四、复现

```bash
python -m pip install openpyxl pillow pymupdf numpy
python verify.py --cache source --output recheck.json --panel-dir control
cmp results.json recheck.json
```

[原件清单](sources.json)列可下载的出版、建系及登记来源；Ding 的 S2、S5、S7 在 NLM 排版全文中核对，所用汇总及模型字段（S5 仅保留合计）列入 [published-tables.json](published-tables.json)。程序复核源库、注册部位、工作簿、图版与数学计算。2026-12-19 UTC 的 PubPeer、Crossref、PubMed、Retraction Watch、Blacklight 和 Metascience Observatory 检索见 [prior-checks.json](prior-checks.json)。

## 解释边界

命名不符限于表 S7 取材字段；核查没有重新检验表达谱亚型、模型激素反应或治疗疗效。来源—状态与程序—时点的代数重合是对指定单细胞图谱比较的限制，不能排除由其他设计支持的关联。细胞分选可服务于细胞图谱建立，公开比例不提供未分选的供者总体频率。著录与可识别性证据不能据此确定主观行为；查重覆盖以所列范围为限。
