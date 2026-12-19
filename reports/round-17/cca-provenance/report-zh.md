# 肝内胆管癌巨噬细胞图谱：分期分母、病例单位与配对检验

1. **图 1E 图注的四个分期人数逐项对应外部 262 名患者；同面板淋巴结柱计数合计 39。** Li 等图注并列记载 39 份 ICC 组织及 I/II/III/IV 期 83/81/85/13。其外部 FuDan-ICC 队列 Dong 等原始表 S1A 按期汇总恰为 **83/81/85/13**。Li 图内分期横轴列 I–III，右栏的四项计数是 **1、18、6、14**。同篇补充表 S1 的本地 IHC 有 39 行和 35 个不同患者编码；4 个重复编码在年龄字段各有两个值，其中 3 个在性别字段各有两个值。
2. **正文的 24 个单细胞病例由 16 个本地患者和 8 条公共库记录相加；8 条记录对应 5 个外部病例码。** [GEO GSE138709](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138709) 中，两名供者各有癌与癌旁记录，一名供者有两条肿瘤记录。两个来源的病例上限为 **21**，有癌/癌旁双类记录的完整病例上限为 **18**。正文另列的 **21 肿瘤记录、19 癌旁记录**从补表可逐项复得。
3. **图 1L 的 5 对流式结果全部同向；图上标 P＝0.012，图注指定 Wilcoxon 符号秩检验。** 同一组 5 个独立配对下，双侧精确符号秩 P＝**0.0625**；原图连线读得的配对 t 近似 P＝**0.01167**，三位小数为 **0.012**。两套数值对应不同检验。
4. **同一公共库在另外两篇论文出现不同样本定义。** Xi Li 等将库里 3 条癌旁记录写为健康组织；[2025 年 ICD 风险模型论文](https://doi.org/10.1038/s41598-025-08602-1) 将 8 条总记录分为 5 条肿瘤和 8 条癌旁。源库登记 **5 条肿瘤、3 条癌旁**。

## 原刊图、原始表和计数

主核对象为 Yao Li 等，[《Cancer Communications》2026，10.34133/cancomm.0056](https://spj.science.org/doi/abs/10.34133/cancomm.0056)。使用 [NLM 归档原刊 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC13650241.1/PMC13650241.1.pdf)（图注 p.9）、[归档图 1 全幅](https://pmc-oa-opendata.s3.amazonaws.com/PMC13650241.1/cancomm.0056.fig.001.webp)（1600×2265 px）和[归档补件](https://pmc-oa-opendata.s3.amazonaws.com/PMC13650241.1/cancomm.0056.f1.zip)中的 `25-00088-Supplementary Tables-final.xlsx`。图 1E 的图版查验范围为 `[400,725,733,949]`，图 1L 右侧点图为 `[1363,2004,1540,2230]`，以左上为原点的像素坐标。

### 图 1E：外部 262 的分期人数与本地 39 的 IHC 记录

Li 原文 p.8 将临床 IHC 验证描述为 39 名 ICC 患者；图 1B–D 另标 FuDan-ICC。Li 补表 S6 行 4 以 PMID 34971568 标明 FuDan-ICC 来源，链接到 [Dong 等 *Cancer Cell* 原著（DOI 10.1016/j.ccell.2021.12.006）](https://pubmed.ncbi.nlm.nih.gov/34971568/)。从 [Dong 原出版社 Table S1](https://ars.els-cdn.com/content/image/1-s2.0-S1535610821006590-mmc2.xlsx) 的 `S1A. Clinical info` 表读取 A3:U264：A 列 `Patient_ID` 有内容即计行；忽略前两行，U2 字段为 `TNM stage`，合并字母亚期。

| TNM 分期 | Dong 原书细分类 | Dong 合并人数 | Li 图 1E 图注 |
|---|---|---:|---:|
| I | IA 50 + IB 33 | 83 | 83 |
| II | II 81 | 81 | 81 |
| III | IIIA 5 + IIIB 80 | 85 | 85 |
| IV | IV 13 | 13 | 13 |
| 合计 |  | 262 | 262 |

图 1E 中，左侧 H-score 散点仅绘 I、II、III。右侧淋巴结转移柱：低组 1 有、18 无；高组 6 有、14 无，共 39。Li 补表 S1 的 IHC 为工作表第 38–76 行（含端点）；B 列标题 `Patient`。四个重复编码行对是 **38/48、42/57、44/58、54/69**。D 列年龄在四对都不同；C 列性别在 38/48、44/58、54/69 不同。这里记录行号和相异字段，省去患者代码和具体值。S1 全部本地项目计 100 条记录、70 个不同编码，后者与 Methods p.2 的 70 个本地患者数字相同。

**同稿的本地分期正对照。** Li 原刊 PDF 第 15 页图 4F（TREM2）的图注将 I、II、III 期列为 **24、7、8**，合计 39；图内右栏同为低组转移 1、无转移 18，高组转移 6、无转移 14。相邻的图 1E 分析的是 CD68。本对照用于确认稿内本地 39 记录的另一处口径，四格计数相同本身只表示汇总一致。[图 4 全幅原件](https://pmc-oa-opendata.s3.amazonaws.com/PMC13650241.1/cancomm.0056.fig.004.webp)为 1600×2255 px，F 区为 `[1256,943,1599,1202]`（左上原点），SHA-256 `2286e2fa72244ff6003e32dbd1fabb05881202e6f24f3abb6b57a47970996abf`。

### 单细胞图谱：8 个 GSE 登录、5 个原始供者码

Li p.2 与 p.8 都按 16 + 8 表述病例，S6 行 3 列 GSE138709。S1 第 22–29 行将公开 GSM 写入 `Patient` 栏，覆盖公开库八条记录。病例映射读取 [GEO 各登录题名](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138709&targ=gsm&form=text&view=brief)，以 [Zhang 原发表](https://doi.org/10.1016/j.jhep.2020.05.039) 的[出版社补表](https://ars.els-cdn.com/content/image/1-s2.0-S0168827820303603-mmc1.pdf) pp.24–25（尤其病例 24 的两个 24T 条目）及 [ENA PRJNA576876 元信息](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA576876&result=read_run&fields=run_accession,sample_accession,experiment_accession,sample_title,library_layout,instrument_model&format=tsv) 的 45 个 runs / 8 个实验交叉核对。ENA 八种题名分组与 GEO 一致。

| 源库病例码 | 肿瘤 GSM | 癌旁 GSM |
|---|---|---|
| 18 | 4116580 | 4116579 |
| 20 | 4116581 |  |
| 23 | 4116583 | 4116582 |
| 24 | 4116584、4116585 |  |
| 25 |  | 4116586 |

本地 16 个编码各有肿瘤、癌旁记录。与公开 5 个肿瘤库和 3 个癌旁库相加，正好是原文 p.10 的 21、19。按来源间参与者互异计算，16+5 得到患者上限 21；完整病例配对上限 16+2＝18。图 1I 图注对应配对比较，故患者映射、病例 24 两库的合并方法，以及纳入检验的具体配对分母决定该图如何重跑。另见 p.3 线粒体阈值 10%/264,155 个细胞与 p.8 阈值 15%/320,143 个细胞两处说明；对应阶段差额 55,988 个细胞。

### 图 1L：精确符号秩边界和替代算法核验

原文 p.8 指定双侧统计，p.9 图注指定 `n=5` 的配对 Wilcoxon；图右侧呈 5 条连线并印 P＝0.012。按独立符号等概率分配，(2^5=32) 种符号，所有差值同向时两个尾端各一组，精确双侧 P＝2/32＝0.0625。单侧精确下限为 1/32＝0.03125。在无连续性校正的标准正态近似中，$|z|=\sum_i r_i/\sqrt{\sum_i r_i^2}\le\sqrt{5}$，因此允许并列秩时双侧 P 的理论下限为 0.025347；本图像素估出的五个差值排序互异，采用无并列秩得到 0.043114。

在归档图中以右侧五个着色点为锚，沿灰色连线寻找左侧中心，读得肿瘤减癌旁的纵向差为 89、74.25、62.25、26.75、26.25 px。两侧比例共享同一线性纵轴，计算配对 t 时比例因子抵消，(t_4=4.40258)、P≈0.01167；将各差值分别扰动 ±1 px 的 32 个角点给出 P≈0.01030–0.01318。正文 p.8 的流式统计段也列配对 t 检验为选项。这项复算确定了出版所写检验、所画点与所列 P 的对应关系。

## 同源数据的跨文章核验

- [Xi Li 等 *Translational Oncology* 2026](https://doi.org/10.1016/j.tranon.2026.102675)，原刊 PDF pp.2–3，将 GSE138709 的 3 条组织条目称为健康组织。GEO 的三条源记录标作癌旁，两个患者在同一公开库还有肿瘤记录。本文 p.2 还把 [GSE107943](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107943) 写成包括 31 条健康样本；GEO 登录为 30 条 T、27 条相邻 N。该文列 [GSE89749](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89749) 共 120 条 iCCA 组织，对应两批次 [GSE89747](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89747) 与 [GSE89748](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89748) 的 GEO 说明为 118 条肿瘤、2 条正常；具体入模清单属于另一个核查问题。
- [2025 年 ICD 风险模型 *Scientific Reports*](https://doi.org/10.1038/s41598-025-08602-1) 原刊 PDF p.11 同一句写总数 8、子类 5 肿瘤和 8 癌旁，相加得到 13；同库 3 条癌旁的标签可从源文件核对。[另一 *Scientific Reports* 原文](https://doi.org/10.1038/s41598-025-32764-7) p.14 同时正确陈述 5 条肿瘤记录和 3 条癌旁记录，作为陈述校准。
- **独立病例/样本对照。** 中国主办 [Wang 等 *Cell Discovery* 胆囊癌图谱](https://doi.org/10.1038/s41421-022-00445-8) 的补表 S1 明列 12 个癌病例码、6 个慢性胆囊炎病例码，S2 的 24 条样本记录合计恰为 140,870 个细胞，支持将记录数与患者数分开计。同时，Li 的 Fig.3A 标明自 [GSE136103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136103) 抽取健康供者巨噬细胞，该母系列明列 5 个健康肝供者，另列其他样本组。

## 复查材料

运行 `python verify.py --cache ./source-cache --output ./results.local.json --figure-crops ./crops`。脚本读取官方来源、重算聚合并可输出两个图 1 核查窗口；[复算结果](results.json)保存源链接、全幅 SHA-256、工作表行号和测量细节。关键文件 SHA-256：

| 原件 | SHA-256 |
|---|---|
| Li 归档 PDF | `48c06bc347357a9aff077cf60f61c6eb4f9ca12fa120e70af7189a0d0d6eeb3d` |
| Li 图 1 全幅 WebP | `a28806824507401cd826738fe8e01a0db004e85e5a470c30c34649bacc2fb13c` |
| Li 补表工作簿 | `cee7c69249aec8a7df5d47c2063ca2d990d96d3f31e0382c33bbe589e7c52c1f` |
| Dong 原出版社 S1 工作簿 | `edf369d6c4fc618d66cd285fae570f0c4425d563fcf0e862f8eac28b6aaccabd` |
| Zhang 原出版社补件 | `8a52cb713602b617a58bbe0f6b6cf54dd9ec0915e0dba558964fe4d6672096fd` |

## 边界与排重

2026-12-19 UTC 对目标 DOI 查 PubPeer、PubMed 关联更正、Crossref Retraction Watch；另按 DOI/登录号对 Blacklight 和 Metascience Observatory 公开样本作精确查询并配置命中正对照，详见[先例核对](prior-checks.json)。登记覆盖和网页索引有边界，Crossref 个别接口限流；这些结果不能排除线下或较新的核查。原始 GEO 已披露癌旁及研究设计；本报告的新核查是逐条配对后比较后续出版病例、标签、分期分母和检验陈述。

图 1E 的分期向量与外部原表逐项相同，图注归属错置是可检验解释，图文也可能混排不同分析单位；同编码的多行也可能来自编号复用或表格填录，不代表底层受试者数据或图像造假。5 对流式测试的读数为图版估计而非原始流式结果，近似重现支持配对 t 是可行解释，不确认作者实用算法。技术重复、具名 QC 子集、原始实验数据和队列重叠仍需样本映射或代码才能区分。以上记录支持修正分母、来源、统计方法及公开对照定义，不能据此判定，或为任一作者推断，蓄意动机；跨文章生物结论及疗法证据不由本报告评估。
