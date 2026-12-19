# R41｜睾丸生殖细胞肿瘤：分期标签、剪接结果和外部验证来源

## 已核事实

1. **一篇国内原刊把 46 名 TCGA 的 IS 期病例列为“In situ”。** [Zhang 等，Asian Journal of Andrology，补表 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC8152425.1/PMC8152425.1.pdf#page=9)的 134 人病理分组以 TCGA 原发标本重建后，46 名恰对应归档的 IS：T1 26、T2 19、T3 1。[AJCC 第 7 版分期表](https://staging.seer.cancer.gov/tnm/input/2.1/testis/path_stage_group_direct/)分别列 IS 与原位的 0 期。原表的年龄、分期、TNM、存活和进展合计 **23 个计数格**可一并复算。
2. **同原刊图 1 总数刊 422,415 个剪接事件，正文七类合计 42,433。图 2a 多一根包含全部七类的计数为 1 的柱。** 补表 4 的 300 个事件、268 个基因精确复现图 2a 其余十根柱；图 2c 的六类事件数也逐项复现。图 2b 的原始红点延伸到约 P=0.022–0.036，图注给 P<0.001，正文筛选给 P<0.01。
3. **两个外部 GEO 队列存在整列描述重合。** 新队列 [GSE10783](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE10783)前 34 列全部样本描述，依原顺序逐字等于旧队列 [GSE3218](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3218)前 34 列；其中八个位置含旧组织及同供者交叉指向，在两芯片平台重复出现。核查分别比较了原始描述、同批组织学字段、按组织标题和按分子表达数值定义的匹配。
4. **国内期刊五基因模型的 GEO 外部验证同时标 OS 和 DFS；三幅子图 P 大于 0.05，正文将五项全称显著。** [Zeng 等，Translational Andrology and Urology](https://tau.amegroups.org/article/view/65173/html)的出版 PDF 第 8 页把 GEO 分组生存称 OS，图 6C 标复发、图 6E–H 对应正文所称 DFS。图 6I–K 刊 P=0.054、0.13、0.056。

## 1. 归档重建：46 是 IS 病例

用 [UCSC Xena TGCT 临床旧版](https://tcga.xenahubs.net/download/TCGA.TGCT.sampleMap/TGCT_clinicalMatrix)的样本编号对接 [TCGA-CDR 的 Xena 样本版](https://pancanatlas.xenahubs.net/download/Survival_SupplementalTable_S1_20171025_xena_sp)，保留 TCGA-TGCT、样本类型 01（原发肿瘤）。临床表列 156 份标本，150 份为 01、6 份为 05（另一个原发肿瘤）；CDR 联表为 139 份，其中 134 份 01 是 134 名病例，另有 5 份 05。在 [NCI 的 TCGA-CDR 原工作簿](https://gdc.cancer.gov/about-data/publications/PanCan-Clinical-2018)按供者核对，134 名的 OS、DSS、DFI、PFI 各自的状态与时间两列均逐格匹配 Xena 版。CDR 使用不同终点字段定义，PFI 为无进展间期。

| 构造 | 按归档复算 | 原刊补表 1 |
| --- | --- | --- |
| 年龄组 | 5 / 109 / 20 | 5 / 109 / 20 |
| 病理分期 | IS 46；I 55；II 12；III 14；未知 7 | In situ 46；I 55；II 12；III 14；未知 7 |
| T1/T2/T3/未知 | 76 / 51 / 6 / 1 | 76 / 51 / 6 / 1 |
| N0/N1/N2/未知 | 46 / 11 / 2 / 75 | 46 / 11 / 2 / 75 |
| M0/M1/未知 | 115 / 4 / 15 | 115 / 4 / 15 |
| OS 存活/死亡；PFI 无事件/有事件 | 130 / 4；99 / 35 | 130 / 4；99 / 35 |

在此重建中，全部 46 名 IS 病例的 T 值为 T1、T2 或 T3；原刊标签写成原位。美国 NCI 的 [SEER 第 7 版](https://staging.seer.cancer.gov/tnm/input/2.1/testis/path_stage_group_direct/)和 [PDQ 转载第 8 版分期表](https://www.cancer.gov/types/testicular/hp/testicular-treatment-pdq)均把 IS 与 0 期分别列出。IS 为以血清标志物水平参与定义的分期组；0 期使用 Tis。原刊所称 PFS 的事件数与 TCGA-CDR 的 PFI 列一致，用 365 日换算，PFI 的均值及总体标准差（分母 n）也分别舍入为 4.24 和 4.84 年，与原刊进展行打印值一致。

## 2. 原始图、附表和 SpliceSeq 对照

- [正式 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC8152425.1/PMC8152425.1.pdf)：图 1 文本及图注的总数为 422,415；同 Results 段列 ES 15,879、AT 8,721、AP 8,431、AA 3,441、AD 2,992、RI 2,790、ME 179，共 42,433。以“剪接事件”为同一单位相减，差 379,982。
- [图 2 原版](https://pmc-oa-opendata.s3.amazonaws.com/PMC8152425.1/AJA-23-259-g002.jpg)：补表 4 每行按事件类型、基因分组后，图 2a 的前十个基因交集 130/35/26/25/24/22/3/1/1/1 均匹配；最右多出值 1 的柱，七个红点包含 ME。补表 4只有六类，图 2c 的 ES/AT/AP/AA/AD/RI 143/35/45/28/26/23 与表一致。300 行按 Cox Z 的方向分为 228 个 HR<1、72 个 HR>1。正文列 229 与 72，合计 301，并给两组同写 HR<1；补图 2c 以 HR>1 指标标风险侧。
- 图 2b 原版画布 743×1411，纵轴 0、8 约在 y=884、529。选 y=810–820，双侧红色像素各 72、75，区间按坐标约 P=0.0215–0.0361；图中红色用于标记 PFS 相关。报告按图示、图注及筛选章节分别记录三个阈值口径。
- **外显子字段的同源对照。** 补表 3 把三个 Exons 位置刊成日比例小数：PEX1 80440 的 0.127835648 对应时分秒 03:04:05、[MD Anderson SpliceSeq 原值](https://bioinformatics.mdanderson.org/TCGASpliceSeq/PSIdownload.jsp)为 3:4:5；RDX 18638 的 0.2125 对应 05:06:00、原值 5:6；SELENBP1 7618 的 0.254861111 对应 06:07:00、原值 6:7。同一批官方导出有 149 个供者列、10,332 个基因；按本次公开下载参数（有 PSI 比例阈值 75、最小平均表达比例 1、其余数值筛选 0）有 37,776 事件。两个下载均以 ZIP 中 TSV 内容核同。
- **版本对照。** PDF 补表 4 的 PEX1 首行 HR 为 2.78×10⁻¹⁸。NCBI EFetch JATS 将它序列化为 2.78E18，故 HR 小数位以正式 PDF 校对；检查方向和计数使用补表 Z 列。

## 3. 原始样本说明重合，以及同一外部结局的两种叫法

[Korkola 等 JCO 原著](https://pmc.ncbi.nlm.nih.gov/articles/PMC3651602/)把 **74 份旧非精原性标本和 34 份新非精原性标本**用于 OS，来源为同中心两个时期，包含原发与转移取材。每个样本使用 U133A、U133B 两片，匹配这里的 GPL96 和 GPL97。旧矩阵每平台 107 列，其中 101 个肿瘤、5 个单独对照、1 个混合对照；新矩阵每平台 34 列，两平台名称映射逐一吻合。

在每个同平台比对，采用矩阵原存储列顺序。34 个描述逐一重合，其中第 2/3、8/9、17/18、27/28 列构成 4 对旧标本的相互指向；这些描述在新矩阵的当前标题中全部指向另一套组织编号。两队列相同位置的组织学描述仅 5/34 相同。两队列的交集检查显示组织编号重合 0、GEO 记录号重合 0；GPL96 的 22,283 探针行和 GPL97 的 22,645 行在同平台均取全列检查，完整数值列跨队列精确重复数为 0。两个技术平台对同一组织重复登记属正对照。

[Zeng 等五基因模型，出版 PDF](https://cdn.amegroups.cn/journals/amepc/files/journals/3/articles/65173/public/65173-PB6-5267-R2.pdf#page=10)用两库汇总为 108 份外部样本；图 6D 风险表为高 12、低 96。Results 外部验证段把图 6A–D 的对比描述为 OS，同时图 6C 的状态图例为复发与无复发；正文明确将图 6E–H 的 1/2/3/5 年 ROC（AUC 0.622/0.682/0.726/0.707）称为 DFS。图 6I–M 的单基因 P 顺序为 0.054 / 0.13 / 0.056 / 0.0021 / 0.0001，前三项超过 0.05，同段文字称五项均显著。相比之下，[Cong 等同刊、同两库的 108 份验证](https://tau.amegroups.org/article/view/61371/html)的 Methods 和图 11 一致标为 OS，与 JCO 源论文终点一致。

## 复算

见[冻结范围](registered-scope.md)、[原始下载和 SHA-256](sources.json)、[输出](results.json)及[排重](prior-checks.json)。需要 Python 3、Poppler 的 pdftotext 与以下依赖：

    python -m pip install lxml numpy Pillow openpyxl
    python verify.py --cache ./cache --out rerun.json
    cmp results.json rerun.json

整图像素坐标由原件读取；交付为来源定位、图版坐标和汇总结果。

## 解释边界

- 23 格核同锁定原表与公开版本的一致口径，而非证明文章所有模型用了相同记录。分期行标签可确证；是否有序编码被实际带入模型，仍需作者方法或脚本。PFI 的数据源指纹不等于证实全部 PFS 模型实现。
- 原刊剪接类型加总与图 2a 的额外交集属于刊内可查问题。日期/时间样式与官方外显子字段的三项明确转换支持格式转录解释；不能据此判定输入分子数据异常。SpliceSeq 当前筛选的文件版本与论文的历史筛选条件可有区别，当前 37,776 不是历史总量的断言。同样，图 2b 的红点可能来自一个较宽松单独绘图阈值，以现有文本不能判定是否进入正式模型。
- GEO 核查确证样本描述字段的复用和标本指向错配，不证明表达数据复制，也不证明两个来源队列存在相同患者。图 6 的 DFS/OS 命名冲突可见；由公开文稿无法确认 ROC 的实际事件输入或另有独立复发记录。
- 公开排重限于 DOI、登记矩阵、PubPeer、Retraction Watch、Blacklight、Metascience Observatory 项目清单及指定检索，截至 2026-12-19 UTC。排重和原件对照不等同于动机或造假的判定。
