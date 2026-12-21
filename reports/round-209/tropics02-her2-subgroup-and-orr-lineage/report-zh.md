# TROPiCS‑02：随机人数、HER2 亚组及应答率的引文对读

## 已核实问题

1. **《科技导报》将 500 人写入招募与随机段；原试验随机 543 人。** 该刊 §2.1.2 先写“招募了500名”，继而说这些患者按等比分配。所引［43］首报的两臂为 **272／271**，合 **543**；《柳叶刀》摘要列 **776** 人筛查。正式后续会摘在同一 **543** 人中列出两项 HER2 可分类结果 **217＋283＝500**（92%）。[《科技导报》§2.1.2、［43］][CN1]；[JCO 首报][PFS]；[《柳叶刀》摘要][OS]；[ASCO 1003 Results][OS2]。
2. **《科技导报》把全随机的 PFS 置于 HER2 低表达组，并将该亚组的应答人数列作百分率。** 同一段用“在HER2低表达组”引出 **5.5／4.0 月**，紧接列 ORR **38%／16%**。［43］的 **5.5／4.0 月** 是全随机的独立评审 PFS；同试验 ESMO 正式会摘 214MO 的低表达组 **149／134** 人，PFS 为 **6.4／4.2 月**，ORR 行明确为 **38（26%）／16（12%）**。按原表分母，**38/149＝25.50%，16/134＝11.94%**。[《科技导报》同段][CN1]；[JCO 首报摘要与 Efficacy][PFS]；[ESMO 214MO 正式原表][HER]。
3. **《中国新药与临床杂志》的结果段引向 2020 年方案稿，表达比例对应另一可评价分母。** 该刊 §2.1 并列随机 **543** 人、PFS **5.5／4.0 月**及 **95%／58%** 两项 Trop‑2 比例；段末［40］是 *Future Oncology* 的 2020 年方案稿，当时写计划随机约 **400** 人。后发 *JCO* 首报提供所述随机人数和 PFS；*Lancet* 表 1 及 Results 给 Trop‑2 可评价 **462** 人，其中 **437/462＝94.59%** 观察到表达，**270/462＝58.44%** 属较高评分层。[《中国新药与临床杂志》§2.1、［40］][CN2]；[［40］方案及该刊元数据][PRO]；[JCO 首报][PFS]；[《柳叶刀》表 1、Results][OSPDF]。

## 人群与分析对照

以下各行沿原刊组序列 SG／医师选择的对照；PFS 为无进展生存，ORR 为客观缓解率。

| 正式载体及角色 | 两臂人数 | PFS 中位数（月） | ORR（人数／百分率） |
| --- | ---: | ---: | --- |
| [JCO 首报，PFS 数据截点 2022‑01‑03，意向治疗][PFS]（[在线首发 2022‑08‑26][PFSPM]）；[FDA 表 18，独立评审全随机][FDA] | 272／271 | 5.5／4.0；HR .66（95% CI .53–.83），P=.0003 | 57（21%）／38（14%）；[2023《柳叶刀》表 2][OSPDF]亦列同两率 |
| [2022 ESMO 214MO，HER2 低表达，事后亚组][HER] | 149／134 | 6.4／4.2；HR .58（.42–.79） | 38（26%）／16（12%） |
| [2022 ESMO 214MO，HER2 IHC0，事后亚组][HER] | 101／116 | 5.0／3.4；HR .72（.51–1.00） | 16（16%）／17（15%） |

正式会摘两类分别 **149＋134＝283、101＋116＝217**；原顺序两臂的可分类数各 **250**，合 **500/543＝92.08%**。两个刊载 ORR 百分数之差为 **22.00** 个百分点，按低表达的刊载计数和分母计算为 **13.56** 个百分点，相差 **8.44** 个百分点。两个亚组之外的 **43 人**是全随机总数与这张分类表的差额。[会摘 214MO 表和脚注][HER]；[ASCO 1003 Results][OS2]；本目录 `reproduce.py`。

Trop‑2 用的是另一张分母表：SG **238/272**、对照 **224/271**，合 **462/543＝85.08%**。两评分区间合 **192＋270＝462**。同试验 OS 的 **2022‑07‑01** 方案终析采用 **390 个事件**，中位 **14.4／11.2 月、HR .79（.65–.96）、P=.020**；**2022‑12‑01** 延长随访属探索估计，用 **437 个事件**，中位 **14.5／11.2 月、HR .79（.65–.95）、名义 P=.01**。FDA 表 18 将 390 个事件的结果标为第二次期中；ASCO 会摘说明该次也是按方案作出的 OS 终析。这里的 OS **437 个事件**和较早报告的 **437 人观察到 Trop‑2 表达**是独立统计字段。[《柳叶刀》摘要、表 1、表 2][OSPDF]；[ASCO 1003，Background、Methods 和 Results][OS2]；[FDA 表 18][FDA]。

## 既有讨论与仓内边界

固定审阅树 `1b792645df72642ef9639cac3b01ef56d18496fab21fcc77ad965b4bb5442e69`。R141 ASCENT 主稿和补件分开核阅；补件已把 TROPiCS‑02 作为 Meta 分析输入，给出全随机 **272／271** 和总体 HR。本轮只新增两个中文载体的具体刊字、HER2 亚组应答的量纲与两份引文角色。R158 的 TROPION‑Breast01、R164 的尿路上皮 TROPiCS‑04、R171 的 HER2CLIMB 与 R193 的 CLEOPATRA/PUFFIN 各为相邻独立母试验。[R141 补件][OLD]。

[早期 JCO 来信][LETTER]已专门讨论 PFS 删失；[母试验 PubMed 著录][OS]列有后续评论条目；[214MO][HER]与[既刊荟萃分析][META]已公开低表达亚组人数及计数。以两个中文 DOI、母试验 DOI、NCT、中文精确数对交叉检索勘误、PubPeer、Blacklight、Metascience Observatory 和 Retraction Watch 的公开索引；所见材料中，母试验既有评论与本轮两篇中文刊字核查各自归列。[Blacklight 项目页][BLACK]及其全量表访问范围见 `evidence.json`。

## 限界

公开出版物支持字段、引文和算术的比对。同一母试验各结果的风险比归属各自人群、截点与定义；事后亚组的结果不构成亚组交互检验，Trop‑2 两比例也不能推广到全部随机者或所有同类患者。500 与 38／16 的数值对应不说明文字形成过程。核查未使用个体资料、原图、诊疗实施材料，也不认定研究行为、作者意图或临床结论。已受限来源与等效路径停止；公开精确检索不等于建立全域原创性。

[CN1]: https://castjournals.cast.org.cn/joweb/kjdb/CN/1207692034962464855
[CN2]: https://castjournals.cast.org.cn/joweb/zgxyylczz/CN/1239201872666481052
[PRO]: https://www.tandfonline.com/doi/full/10.2217/fon-2020-0163
[PFS]: https://ascopubs.org/doi/pdfdirect/10.1200/JCO.22.01002#page=1
[PFSPM]: https://pubmed.ncbi.nlm.nih.gov/36027558/
[HER]: https://www.annalsofoncology.org/article/S0923753422021044/pdf#page=1
[OS]: https://pubmed.ncbi.nlm.nih.gov/37633306/
[OSPDF]: https://www.thelancet.com/article/S014067362301245X/pdf#page=5
[OS2]: https://ascopubs.org/doi/10.1200/JCO.2023.41.16_suppl.1003
[FDA]: https://www.accessdata.fda.gov/drugsatfda_docs/label/2026/761115s063lbl.pdf#page=36
[OLD]: https://github.com/enaiq/med/blob/1b792645df72642ef9639cac3b01ef56d18496fab21fcc77ad965b4bb5442e69/reports/round-141/ascent-tnbc-endpoint-lineage/sacituzumab-meta-estimand-addendum/report-zh.md
[LETTER]: https://pubmed.ncbi.nlm.nih.gov/36608304/
[META]: https://pmc.ncbi.nlm.nih.gov/articles/PMC11580099/pdf/#page=8
[BLACK]: https://blacklight.science/posts/papers-report-rng-data/
