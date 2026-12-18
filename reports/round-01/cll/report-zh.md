# 登记与试验文件审计：奥布替尼一线 CLL/SLL Ⅲ期研究（NCT04578613）

## 核实的问题

1. **随机化时间线：**[摘要与结果](https://pmc.ncbi.nlm.nih.gov/articles/PMC13334029/)列随机化结束于 2024-07-08，中期数据截点为 2024-05-17，相隔 52 天。
2. **检验界值标签：**[论文统计方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC13334029/)把 0.0062/0.0231 标为双侧；[SAP §6.6 表 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC13334029.1/41392_2026_2818_MOESM3_ESM.docx)列为单侧，对应双侧为 0.0124/0.0462。方案提要的两处末次分析事件数分别为 122 与 79。
3. **药代分析对象：**[论文 Outcomes 段](https://pmc.ncbi.nlm.nih.gov/articles/PMC13334029/)写奥妥珠单抗；[试验方案 V6.0](https://pmc-oa-opendata.s3.amazonaws.com/PMC13334029.1/41392_2026_2818_MOESM2_ESM.docx)和 [SAP](https://pmc-oa-opendata.s3.amazonaws.com/PMC13334029.1/41392_2026_2818_MOESM3_ESM.docx)写奥布替尼。
4. **文件日期：**[所附 SAP](https://pmc-oa-opendata.s3.amazonaws.com/PMC13334029.1/41392_2026_2818_MOESM3_ESM.docx)封面日期为 2024-06-19，比[论文所列中期日期](https://pmc.ncbi.nlm.nih.gov/articles/PMC13334029/)晚 33 天。

核查：2026-12-18 UTC。对象：Li 等发表于 *Signal Transduction and Targeted Therapy* 的 [原始研究](https://doi.org/10.1038/s41392-026-02818-x)（2026-07-06）。期刊由[四川大学华西医院主办](https://www.nature.com/sigtrans/partner)。这是一项用于中国一线适应证的注册性研究；[国家医保局公示的申报材料](https://www.nhsa.gov.cn/attach/Ypsn2025/YPSN202500109/YPSN202500109%28PPT%29.pdf#page=3)记载该适应证于 2025-04-22 获批，早于本文发表。本审计核对公开记录。

## 1. 随机化时间与中期截点
- [正文摘要、Results/Patients、Fig. 2及统计方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC13334029/)：随机化时段写为 2021-02-20 至 2024-07-08；ITT 为 91+101=192 人。中期截点写为 2024-05-17，比所述随机化结束日早 **52 天**。图中两组起始风险集也是 91 和 101；其中 91 和 98 人接受用药，被纳入安全性分析。安全性分析集共 189 人，ITT 集共 192 人。
- [申办方 2023-08-29 公告](https://www.innocarepharma.com/en/news/activity/en020230829)早于上述截点，称这项一线 CLL/SLL 注册性Ⅲ期研究在 **2023 年上半年**已完成中国患者招募。[2023 半年报，PDF 第23页](https://www.innocarepharma.com/uploads/2023-11-06/2023%20Interim%20Report.pdf#page=23)也列出招募完成与中期分析安排。两载体均来自同一申办方。
- [《奥布替尼片说明书》，2025-05-19 修订版，第14页表4前](https://www.innocarepharma.com/uploads/2026-02-26/file-1772091157282-544878128.pdf#page=14)明列研究代号 **ICP-CL-00111**、192 人、2024-05-17 截点和 40.28 个月随访上限；表4的PFS事件数为16和39，分别与论文相符。说明书使用同一试验数据。
- 附加条件检验：若最长随访从随机化起算，到所述截点即止，按作者 SAP 的 30.4375 天/月、首尾均计，即便从论文最早日 2021-02-20 起算也只有 (1,182+1)/30.4375 = **38.87 个月**。以注册所载研究开始日 2021-01-08 为起点，则 (1,225+1)/30.4375 = **40.28 个月**。

## 2. 两组检验界值的标签
[论文，Statistical analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC13334029/)称 0.0062 和 0.0231 为中期及末次分析的调整后双侧 α。[作者附属 SAP，§6.6 表7](https://pmc-oa-opendata.s3.amazonaws.com/PMC13334029.1/41392_2026_2818_MOESM3_ESM.docx)在同一行分别印出两列：

| 计划分析 | 计划事件数 | 单侧名义 P 界值 | 双侧对应界值 |
|---|---:|---:|---:|
| 中期 | 53 | 0.0062 | 0.0124 |
| 末次 | 79 | 0.0231 | 0.0462 |

对应 Z 约为 2.50 和 1.99。主文引用的是左列数值、右列标签。SAP 还要求依中期实际事件数调整；原文报告实际 55 个事件。主文报告 P<0.0001，低于表内任一中期界值。V6.0 方案提要相邻两栏另把中期若未过界后的末次分析事件数分别写作122及79；§10.4与SAP列79。实际中期已过界；

## 3. 探索性药代研究所指药物
[主文 Outcomes 段](https://pmc.ncbi.nlm.nih.gov/articles/PMC13334029/)把待另行发表的人群药代动力学分析写成 **obinutuzumab（奥妥珠单抗）**。与其对照，[试验方案 V6.0，探索性目标及§8.5](https://pmc-oa-opendata.s3.amazonaws.com/PMC13334029.1/41392_2026_2818_MOESM2_ESM.docx)与 [SAP，探索性目标、§6.5.3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13334029.1/41392_2026_2818_MOESM3_ESM.docx)指明的是 **orelabrutinib（奥布替尼）**。随机化干预为奥布替尼对比苯丁酸氮芥+利妥昔单抗。

## 4. 原始登记与版本
- ClinicalTrials.gov 的历史资料：[V1](https://clinicaltrials.gov/study/NCT04578613?a=1&tab=history)、[V2](https://clinicaltrials.gov/study/NCT04578613?a=2&tab=history)、[V3](https://clinicaltrials.gov/study/NCT04578613?a=3&tab=history)、[V4](https://clinicaltrials.gov/study/NCT04578613?a=4&tab=history)、[V5](https://clinicaltrials.gov/study/NCT04578613?a=5&tab=history)、[V6](https://clinicaltrials.gov/study/NCT04578613?a=6&tab=history)。版本提交日期依次为 2020-10-01、10-28、2021-02-09、07-13、2022-03-25、2023-06-02。首次公开为 **2020-10-08**；V3 开始将 2021-01-08 列为研究实际开始日。六版均预计招募218人、主要为IRC-PFS（最长5年）、次要为ORR、DOR及OS。最新一版于 2023-06-05 公开，[官网 JSON](https://clinicaltrials.gov/api/v2/studies/NCT04578613)与之交叉检查。 [复算脚本](verify_cll.py)。
- [申办方2022年注册稿，上交所第168–169页](https://static.sse.com.cn/stock/disclosure/announcement/c/202208/001023_20220802_T1S6.pdf#page=168)同样给出218例的计划。论文与所附 SAP 后来写176例，实际192例。
- 公开 SAP 封面和修订史记作首次正式版 V1.0/2024-06-19，所依据方案为V5.0/2024-01-08。SAP日期晚于文中所述委员会阅览中期结果日（2024-05-17）**33天**；所附方案为 V6.0/2025-07-09。

## 证据边界与说明

**结论。** 六个登记版本及主论文均以独立审评委员会（IRC）评估的无进展生存期（PFS）为主要终点。可核实的差异是随机化时间线、统计界值的单侧/双侧标签，以及探索性药代研究对象的药名。它们影响读者重建试验记录；现有证据不足以判断动机或推翻主要疗效结果。

该吻合提示核查起点定义；研究开始、签同意、筛查、随机化及随访起算可以是不同日期，不能由此指定“真实首例随机日”。

- 申办方招募口径与论文随机化口径可能不同；是否重开招募、是否把行政关库日填入随机化日期、每一时间窗所覆盖的实际人数，公开材料均未解决。现阶段可确立的是文字记录之间的时间线冲突，而非认定有结局数据在随机化前生成。

这张表是**预设设计界值**，不是对 55 个事件时委员会实际采用界值的核实。

两种末次计划的区别不是已发生的末次分析错误。

这三个数的性质分别是旧计划、新计划与实际数，不将彼此差异当作造假。登记早于结果的公开时间很重要，不能以发表时的最新版方案倒推出所有细节早已预设。

数据截点、关库、SAP定稿及委员会开会不必同日。2023 年公开半年报已预告中期分析，故不可用SAP日期断言主要分析乃事后设立；宜比对带日期的当时生效方案、SAP/会议纪要及实际关库日期。

- 检索了 DOI、英文题名及关键字段；[PubMed](https://pubmed.ncbi.nlm.nih.gov/42402625/)无关联勘误/撤稿记录，[Crossref DOI记录](https://api.crossref.org/works/10.1038/s41392-026-02818-x)未见更新关系。[Blacklight 500项随机数线索原表](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv)以 DOI/PMCID/英文题名遍历，均未命中；该原表针对随机数而非试验时间线。[PubPeer 直接检索](https://pubpeer.com/search?q=10.1038%2Fs41392-026-02818-x)返回403；索引搜索未找到对上述字段的既有质疑。此为独立文件比对，不主张全球首次，亦不作临床建议。

**最小核实材料：**首例及末例随机化的日期、中期截点前已随机的各组汇总人数、实际关库及委员会会议日期、当时生效的方案/SAP版本和使用55个事件时的名义检验边界。无需任何患者可识别信息。脚本见 `verify_cll.py`；未重发出版商全文、方案附件或个体数据。

六个登记版本与主论文的主要终点均为独立审评 PFS。现有公开材料不足以判断动机或推翻主要疗效结果。
