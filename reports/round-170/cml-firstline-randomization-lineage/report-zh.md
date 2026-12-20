# 慢性髓性白血病：两版指南的评分括号与一线试验的数字来源

## 核实发现

1. **2020年《中华血液学杂志》指南和国家卫健委2022年指南都在年龄项后闭合 Sokal 公式的指数括号。** 公开临床试验统计方案把年龄项和其余三项一同放入指数。以纯数学合成输入复算，印式的 0.780000、1.190000 分别对应整式的 0.802519、1.209250，跨越两份国内指南共同给出的 0.8、1.2 界值。[2020年印页354表1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7342066/pdf/#page=2)；[卫健委2022年表2](https://www.nhc.gov.cn/cms-search/downFiles/c7a0fa249a2943edbbe1c023985dd8cc.pdf#page=4)；[公开登记统计方案印页15](https://cdn.clinicaltrials.gov/large-docs/65/NCT01744665/SAP_000.pdf#page=15)。
2. **2020年国内指南把 IRIS 十年的 92.1% 列在 EFS、79.6% 列在 PFS。** 同行直接引的2017年原文把 92.1% 用于免于进入加速期或急变期，把 79.6% 用于 EFS。该指南引言同引［8］列十年生存率 85%–90%，表2和所引原刊的十年 OS 点估计均为 83.3%。[指南引言、表2及［8］](https://cmab.yiigle.com/uploads/guide_html/%E6%85%A2%E6%80%A7%E9%AB%93%E6%80%A7%E7%99%BD%E8%A1%80%E7%97%85%E4%B8%AD%E5%9B%BD%E8%AF%8A%E6%96%AD%E4%B8%8E%E6%B2%BB%E7%96%97%E6%8C%87%E5%8D%97%EF%BC%882020%E5%B9%B4%E7%89%88%EF%BC%89.html)；[IRIS十年原刊](https://www.nejm.org/doi/full/10.1056/NEJMoa1609324)。
3. **该指南 ENESTchina 行的 282／283 与同表 ENESTnd 两条对应治疗臂的组数相同。** 中国试验实际随机 134／133；四个疗效比例全部由这 267 人的分组分母复得。按所印 282 或 283 人分别逐个枚举，四格各得零个符合一位小数的整数分子。[指南表2及［9–10］](https://cmab.yiigle.com/uploads/guide_html/%E6%85%A2%E6%80%A7%E9%AB%93%E6%80%A7%E7%99%BD%E8%A1%80%E7%97%85%E4%B8%AD%E5%9B%BD%E8%AF%8A%E6%96%AD%E4%B8%8E%E6%B2%BB%E7%96%97%E6%8C%87%E5%8D%97%EF%BC%882020%E5%B9%B4%E7%89%88%EF%BC%89.html)；[中国研究组EHA摘要P891表1](https://library.ehaweb.org/conference/documents/97509/chronic_myeloid_leukemia_-_clinical_2_-_p.pdf#page=6)；[Blood原刊摘要](https://pubmed.ncbi.nlm.nih.gov/25766724/)。
4. **武汉同济团队原文的一年反应率 62.4% 和同文表2的 71.8% 分别对应 148／237、148／206。** 三、六个月两处口径均为237人。一年改用可评价人数使同一分子的比例相差9.3974个百分点；同表24个月 160／185 按一位四舍五入为86.5%，印为86.4%。[武汉原刊 Cheng 等的结果首段与表2](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2023.1172910/full#T2)。

## 一、Sokal 指数作用域

2020年印页354表1明确接［18］Sokal 等的1984年 Blood 原研究；2022年公开表2保留同一个年龄项后的右括号。把年龄所在的第一项记为 `x`，其余三项合记为 `y`。两份中文表的字面是 `exp(x)+y`；独立的 [ENESTgoal 公开统计方案](https://cdn.clinicaltrials.gov/large-docs/65/NCT01744665/SAP_000.pdf#page=15) 在相应段落名列 Sokal 1984，算式为 `exp(x+y)`。该早期原研究的正式题录在 [NLM](https://pubmed.ncbi.nlm.nih.gov/6584184/)；[另一项独立原刊统计分析的公式表](https://onlinelibrary.wiley.com/doi/full/10.1111/ejh.12356)也把四项放入同一个指数。

| 合成 x, y | 中文表字面 | 公开统计方案 | 按原表界值 |
|---|---:|---:|---|
| 0，−.22 | .780000 | .802519 | 低／中 |
| 0，+.19 | 1.190000 | 1.209250 | 中／高 |
| 0，0 | 1.000000 | 1.000000 | 中／中 |

固定 `x=0` 时，两处完整分岔区间为 `[ln(0.8), −0.2)` 与 `(ln(1.2), 0.2]`；中档含两个界值。这是对括号位置的抽象算术验证。

## 二、IRIS 的同时点、不同终点

| 发表版、时点与人群 | 原刊对应结果 |
|---|---|
| [NEJM 2003首报](https://www.nejm.org/doi/10.1056/NEJMoa022457)，两臂553／553，18个月 | 复合进展定义下 PFS 为92.1%／73.5%，仅限制为进入加速／急变的自由率为96.7%／91.5%。前者的进展定义还纳入治疗期间死亡、缓解丧失等。 |
| [NEJM 2006续报](https://www.nejm.org/doi/abs/10.1056/NEJMoa062867)，初分伊马替尼组，60个月 | 初始治疗组 OS 为89%，累计最佳细胞遗传学完全缓解率87%；公开结果段另列 EFS 83%、免加速／急变93%。 |
| [NEJM 2017续报](https://www.nejm.org/doi/full/10.1056/NEJMoa1609324)，十年，初分伊马替尼553人 | EFS 79.6%［75.9%–83.2%］；免加速／急变92.1%［89.6%–94.5%］，治疗中实际进展38／553；OS 83.3%［80.1%–86.6%］。中位随访10.9年；原对照组65.6%后来转入伊马替尼。 |

因此，十年 EFS 栏的差为12.5个百分点，实录的 EFS 区间上端与表中92.1%仍差8.9个百分点。引言生存范围的下端比原刊同一时点 OS 点值高1.7个百分点，范围与原刊区间在85%–86.6%相交。表2同一 IRIS 两行的三个反应分子 123／190／129，分别除以可评价134／204／204或共同初分553，即闭合所印的91.8／93.1／63.2和22.2／34.4／23.3两组比例。十年截面比例与原刊摘要列出的累计完全细胞遗传学缓解82.8%分属两种口径。

公开传播另有两条明确的字段用法：德国 G‑BA 附件所载 [NCCN表1及脚注c](https://www.g-ba.de/downloads/92-975-9393/2026-03-02_Informationen-zVT_Asciminib_D-1267.pdf#page=25)将 IRIS 整数92%标作 PFS／主要终点；[澳大利亚eviQ的循证说明](https://www.eviq.org.au/haematology/leukaemias/chronic-myeloid-leukaemia/362-chronic-myeloid-leukaemia-imatinib)保留十年 EFS 79.6%、OS 83.3%，五年 OS 的文字写95%，同期原刊摘要写89%。武汉研究讨论里的18月 CCyR 76%／15%、五年累计最佳87%和十年 OS 83.3%则可与三版原始汇总对应。[武汉研究讨论与［6］](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2023.1172910/full)。

## 三、中国随机试验与真实世界原表

| ENESTchina 指南表2所列 | 原研究组公开人数与分子 | 用指南行人数时、最接近率两侧 |
|---|---:|---:|
| 尼洛替尼 CCyR 83.6% | 112／134 | 83.3333%／83.6879% |
| 伊马替尼 CCyR 86.5% | 115／133 | 86.2191%／86.5724% |
| 尼洛替尼 MMR 67.9% | 91／134 | 67.7305%／68.0851% |
| 伊马替尼 MMR 52.6% | 70／133 | 52.2968%／52.6502% |

四格均为**截至**24个月。EHA同表的恰在24个月 MMR 是82／134、65／133（61.2%、48.9%），实际用药的安全汇总为133／132。2020指南附在相邻全球 ENESTnd 行的［9］题录明载三年更新，表体列十年；两臂样本量与全球随机的相应两臂逐位一致（全球另含281人的臂）。同表［11］DASISION 的259／260、五年 PFS 85%／86%、OS 91%／90%在[研究组会刊](https://ashpublications.org/blood/article/124/21/152/88639/Final-Study-Results-of-the-Phase-3-Dasatinib)及[正式五年原刊](https://ascopubs.org/doi/abs/10.1200/JCO.2015.64.8899)为阳性对照。[ENESTchina初报](https://ashpublications.org/blood/article/122/21/1497/14754/Frontline-Nilotinib-Results-In-Superior-Rates-Of)；[ENESTnd独立原刊随机人数](https://www.nature.com/articles/leu20165)。

同一指南还先于 FESTnd 论文发表，表2印十二月 MMR 57.2%／39.2%，与[美国血液学会公开会议报道](https://ashpublications.org/ashclinicalnews/news/4533/Flumatinib-Superior-to-Imatinib-in-Chronic-Phase)一致。其[终刊](https://pubmed.ncbi.nlm.nih.gov/32928796/)2020年9月上线，随机196／198，十二月为52.6%／39.6%；[2024年《中华血液学杂志》印622页§二.1及［11］](https://pmc.ncbi.nlm.nih.gov/articles/PMC11310800/pdf/#page=2)承接终刊。两批日期与数字保留各自原位。

按武汉原表的八个随访时点与四列汇总数，常规四舍五入逐格复得31／32；唯一末位例外160／185＝86.4865%，简单截尾闭合。附[公开来源定位](sources.md)、[输入](source-values.json)、[离线脚本](verify.py)及[复算结果](results.json)。

## 证据边界

整数枚举只针对有原始汇总分子和整数分母的比例；随机、实际受治和可评价属于不同口径，Kaplan–Meier 估计无需落在粗比例的整数格。武汉一年差异证实两个分母均有精确算术来源，不能由汇总判断31人的实际结局。不同年份、使用同一简写词而定义不同的终点以及统计方案中的抽象评分分档，都不代替个体诊疗判断。固定树7,815项、六个邻近全文与500／26条书目快照的[查重](prior.json)是有界检查；R79审的是同指南表9与停药队列的 Sokal 分类人数，本案使用表1／表2新字段。2025版的正式题录单列；该发布端点未访问成功，本报告保持2020／2022年版边界。公开文字中的一致和差异不足以推断形成原因或个人意图。
