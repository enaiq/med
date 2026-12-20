# 补核｜围手术期黑色素瘤证据的区间、分层与起算点

1. **NADINA 12月 EFS 的置信区间下限在一份美国述评中成为点估计。** 美国密歇根大学 Wilson、Angeles、Haykal 的 [American Journal of Surgery 述评正文，文献5](https://pmc.ncbi.nlm.nih.gov/articles/PMC13343491/)列 **73.8%／57.2%**。[NADINA 原刊摘要、Results 与图1](https://www.nejm.org/doi/10.1056/NEJMoa2402604)于 **2024-01-12** 截点的 ITT 点估计为 **83.7%／57.2%**，术前策略臂 **99.9% CI 73.8%–94.8%**。两臂差按两个组合得 **16.6** 与 **26.5** 个百分点，分别对应下限入列和两点估计。
2. **同述评按 pCR 判断 NADINA 的术后分流，原试验按本地 MPR 判断。** [述评正文和表1的 Intervention 行](https://pmc.ncbi.nlm.nih.gov/articles/PMC13343491/)把术后系统治疗条件写成未达到完全病理缓解；[NADINA 印1697页 Trial Design and Treatment 与印1702页表2](https://www.nejm.org/doi/10.1056/NEJMoa2402604)以本地 MPR（残余活肿瘤 ≤10%）作为省略计划术后治疗的条件。本地 **97 pCR＋23 近 pCR＝120 MPR**；中央 **100＋25＝125**。只改病理门槛，按本地观察值会把 **23/212（10.8%）** 的近 pCR 移到另一侧；实际试验规则采用本地判定。
3. **同表把两项试验的术后 RFS 放入 EFS 行，把任一病理缓解写成 pCR。** [述评表1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13343491/)列 NADINA **95／76／57%**，可逐数对应 [NADINA 原刊 1702–1704 页病理分层 RFS](https://www.nejm.org/doi/10.1056/NEJMoa2402604)的 **95.1／76.1／57.0%**（有病理结果 **198 人**，中央分层 **125／17／56**），而全随机集的 EFS 是 **83.7／57.2%**。同一行给 Amaria 的 1／2 年 **100／92% 对 88／55%**，[Nature Fig. 3c](https://www.nature.com/articles/s41586-022-05368-8)从手术起算，按任一病理缓解 **21 人对8人**分层；原刊 pCR 分层另为 **100／91% 对92／69%**（扩展图2b），全体 30 人起药时钟 EFS 为 **90／81%**（扩展图1）。

## 对照、复算与版本

- 这是一份美国团队在美国期刊发表的传播对照。书目为 *American Journal of Surgery* 244:116207（2025年6月刊期，2025年1月21日在线），DOI **10.1016/j.amjsurg.2025.116207**。[期刊入口](https://www.americanjournalofsurgery.com/article/S0002-9610%2825%2900029-7/fulltext)；[PubMed 39863477](https://pubmed.ncbi.nlm.nih.gov/39863477/)；[PMC 作者稿及可核表1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13343491/)。[本轮主件](report-zh.md)另核中国期刊、国内团队和指南解读。
- NADINA 的 [2024年 ASCO LBA2](https://ascopubs.org/doi/10.1200/JCO.2024.42.17_suppl.LBA2)与正刊锁库同为 **2024-01-12**，两点估计、两个99.9%区间一致；[2025年 ESMO LBA57](https://www.annalsofoncology.org/article/S0923-7534%2825%2904839-2/fulltext)的截点 **2025-04-14**，刊出的 **24 月** EFS 为 **77.3%／55.7%**、HR **.40 [95% CI .28–.57]**，位于这篇美国述评上线之后。述评同表 S1801 的 **24 月 EFS 72／49%** 和 Amaria 的 **57% pCR** 与各自原刊吻合。[S1801 原刊](https://www.nejm.org/doi/10.1056/NEJMoa2211437)；[Amaria 原刊](https://www.nature.com/articles/s41586-022-05368-8)。
- Fig. 3c 的公开风险表起点 **21／8**，与 Fig. 3a 的 **17＋2＋2／8** 闭合；若按 pCR 分，手术者为 **17／12**。两年时任一缓解标签差 **37** 个百分点，pCR 标签差 **22** 个百分点。作为曲线正对照，按出版图横轴和阶梯估取五个失效阶梯的风险集范围，逐一算标准双侧 log-rank：168 组条件候选的 **P≈.00254–.02624**，27 组按三位小数四舍五入为 **.005**。一个兼容的聚合风险数组合给 **P=.00499**。运行 [verify-endpoint-addendum.py](verify-endpoint-addendum.py)，数字和图版定位见 [endpoint-addendum-evidence.json](endpoint-addendum-evidence.json)。

## 证据边界

这份传播对照核实到 PMC 的公开作者稿；只有载有正文的版本支持逐字、逐表核对。相同的 73.8 既是述评所印点值，也是原刊所印下限，这一对应关系并不能确认产生路径。23 和25是本地与中央各自的病理类别总数，不能混作同一分流名单，也不代表额外给药人数。条件枚举假定可见阶梯各对应单一事件，允许检查点间删失从宽变化；不反演患者资料，不识别事件种类、真实风险集或实际分析代码。原刊 Methods 把未发生进展或复发的死亡列为删失，时间变量可在死亡日结束；不能由此把 RFS 曲线的某一下降指定为死亡。上述核查为来源和口径对照，不评断数据造假或作者意图，不作为个体治疗建议。
