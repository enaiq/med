# 索米妥昔单抗卵巢癌证据核查：五项分类单位、SORAYA 评估分母与 MIRASOL 引文

## 核实的版面事实

1. **46 人Ⅰ期扩展队列的五个应答计数，在三篇期刊文章中带百分号。** 山东大学齐鲁医院共同署名的 2025 年 JHO 社论表 1、Bogani 等 IJGC 表 2、另一篇 2025 年 AMS 综述表 1 均刊 CR/PR/SD/PD/结局待定为 **1%／11%／28%／4%／2%**。直接试验原刊表 3 的五值是 **1／11／28／4／2 人**，合计 **46 人**；字面百分数合计 **46%**，字面 CR+PR 为 **12%**，而同一行 ORR **26.1%** 与 **12/46** 闭合。[JHO 表 1][jho]；[IJGC 表 2][ijgc]；[AMS 表 1][ams]；[Ⅰ期原刊表 3][p1]。
2. **SORAYA 同一应答行把 30.2% 与 5 例 CR、29 例 PR 并列；早一版脚注指定 105 人。** 直接试验原刊中，研究者集为 **34/105=32.4%（5+29）**，中央盲评集为 **29/96=30.2%（6+23）**。同一原刊另报恰三线亚组的研究者 ORR **30.2%**，其区间 **18.3%–44.3%** 与中央评估的 **21.3%–40.4%** 分属两列。JHO 又把本行既往治疗列头写为 **>3**、保留 **54（51%）**；原试验入组上限为三线，原刊所述 51% 对应恰三线。首版 IJGC 和带显式引文的 AMS 对应列头为 **≥3**。[JHO 表 1][jho]；[IJGC 表 2][ijgc]；[AMS 表 1][ams]；[SORAYA 原刊方法、表 1–2][soraya]。
3. **MIRASOL 行的研究、书目与评估口径发生分离。** JHO 表 1 和正文对 453 人铂耐药Ⅲ期试验引用 **[9]**；书目 [9] 实为 **18 人、铂敏感、联合卡铂的Ⅰb 期**原刊。表 1 保留 MIRASOL **5.9 月**和初次 ASCO 的版次脚注；前置 IJGC 表 2 另外明确标记该值为中央盲评。原始Ⅲ期研究者主终点中位 PFS 为 **5.62 对 3.98 月**，独立中央复阅敏感性分析是 **5.9 对 4.3 月**。两篇表格把 **227** 放在接受 MIRV 字样旁；试验首报随机 **227/226**、实际接受指定治疗 **218/207**。[JHO 表 1及书目][jho]；[被引Ⅰb期][citation9]；[首报会摘][lba]；[Ⅲ期首报表 1、3][mir]；[SMC2892 详评第 5 页][smc]。
4. **中文共识署名公开转载把 MIRASOL 的 ≥3 级全归因发生率列作治疗相关率。** 《现代妇产科进展》共识的署名公开转载 §3.1.1 印 **≥3 级 TRAE 42%／54%**；NEJM 首报表 3 同一安全集（**218/207**）的相应四格是：≥3 级任何归因 **91/218=41.7%、112/207=54.1%**；≥3 级治疗相关 **53/218=24.3%、77/207=37.2%**。加拿大评审表 18 把第一对按整数显示为 **42%／54%**。[期刊著录][china]；[署名转载 §3.1.1][reprint]；[NEJM 表 3][mir]；[CDA 表 18][cda]。
5. **五试验对齐的 46 个可比数值格中，JHO 与 IJGC 有 45 格同值；AMS 显式引用 IJGC 且 46 格同值。** 唯一数字格变化为 FORWARD II 的 **5 例 CR：IJGC、AMS 显示 5%，JHO 显示 6%**；正式试验 **5/94=5.32%**，整数百分比为 **5%**。IJGC 在更早时间已发表第一、第二条中的同一刊值组合，AMS 的表题指向其文献 [22]，且正文再分别说明 MIRASOL 的随机和实际治疗人数。[JHO 表 1][jho]；[IJGC 表 2][ijgc]；[AMS 表 1、书目 22 及疗效段][ams]；[FORWARD II 原刊结果][f2]。

## 复算与来源对照

**可复做的三表核对。** 以Ⅰ期扩展、FORWARD I、SORAYA、FORWARD II、MIRASOL 五个试验身份对齐行列；从既往线数、两项既往用药、ORR、五项应答分类、mDOR 点值和 mPFS 点值取共同字段。计数和百分比在同一格时按一个格比较；保留百分号、显示小数与单位，跳过两表的 NR、书目序号、区间及仅见于另表的亚组。五行有数值的格数为 **9、6、10、11、10**。数值相等和列头或评估语义相等是两项检查。三表字段、定位、不同标记及聚合复算见 [evidence.json](evidence.json) 和 [verify.py](verify.py)；运行 `python3 verify.py`。

**计数与分母。** Ⅰ期五类换算为 **2.17%、23.91%、60.87%、8.70%、4.35%**；原 ORR **26.1%（95% CI 14.3%–41.1%）** 由 12/46 得到（复算精确二项 14.27%–41.13%）。SORAYA 的 **106** 为全入组/安全集，**105** 为研究者疗效可评集，**96** 为盲态中央疗效可评集；105 人分母下，**5+29** 与 **30.2%** 指向不同结果。两组实际评估的 ORR 方向彼此接近，关键区别是各自的分子、评估者和分析人数。SORAYA 的 **5.5 月**来自中央评估，原刊研究者中位 PFS 为 **4.3 月**。[Ⅰ期结果][p1]；[SORAYA 原刊结果及表 1–3][soraya]。

**版本和端点正对照。** MIRASOL 2023-03-06 首报的两类 PFS 来自同一随机比较的不同评估口径。IJGC 的正文另将研究者 **5.62/3.98** 与表内标注过的中央值分列；JHO 表的 ‡ 指向 ASCO 2023，书目 [9] 则指向另一试验。安全率按同一安全人群相除，全部归因减去治疗归因后为 **17.43、16.91 个百分点**。这里用同一公开事件等级口径比较归因定义，PFS/ORR 仍按各自评估，同期疗效结果仍按原刊报告。[IJGC MIRASOL 段][ijgc]；[NEJM 正文及表 3][mir]；[SMC2892 详评][smc]。

**查重范围。** 仓库对照 `2cf41d35fa09c95e135c69046dcfe955776cdb56457be2b0b68cb158ad46f950`，树目录 6,845 项；阅读近邻 R25（复发维持）、R85（二次手术）、R122（OCS 诊断）、R136（初诊手术）。公开查找以三篇传播论文的 DOI、三项母试验登记号及字段组合为键，合并刊方勘误、PubPeer、Blacklight 和 Retraction Watch 查询；已核到较早的两张实际刊表，AMS 还明列 IJGC 为表源。原刊/登记入口：[Ⅰ期][regp1]、[SORAYA][regs]、[FORWARD II][regf2]、[MIRASOL][regm]。

[jho]: https://link.springer.com/article/10.1186/s13045-025-01686-2
[ijgc]: https://www.international-journal-of-gynecological-cancer.com/article/S1048-891X%2824%2901349-5/fulltext
[ams]: https://pmc.ncbi.nlm.nih.gov/articles/PMC11918762/
[p1]: https://ascopubs.org/doi/10.1200/JCO.2016.69.9538
[soraya]: https://pmc.ncbi.nlm.nih.gov/articles/PMC10150846/
[f2]: https://pubmed.ncbi.nlm.nih.gov/36736157/
[mir]: https://www.nejm.org/doi/full/10.1056/NEJMoa2309169
[citation9]: https://pubmed.ncbi.nlm.nih.gov/30093227/
[lba]: https://ascopubs.org/doi/10.1200/JCO.2023.41.17_suppl.LBA5507
[smc]: https://scottishmedicines.org.uk/medicines-advice/mirvetuximab-soravtansine-elahere-full-smc2892/
[china]: https://cjournal.hep.com.cn/1004-7379/CN/10.13283/j.cnki.xdfckjz.2025.04.001
[reprint]: https://www.zhongliujie.com/index.php/news/show/id/376.shtml
[cda]: https://www.ncbi.nlm.nih.gov/books/NBK622152/table/tr8269868067039482_ch01_t18/
[regp1]: https://clinicaltrials.gov/study/NCT01609556
[regs]: https://clinicaltrials.gov/study/NCT04296890
[regf2]: https://clinicaltrials.gov/study/NCT02606305
[regm]: https://clinicaltrials.gov/study/NCT04209855?tab=results

## 解释边界

公开记录支持出版表述、数字单位、评价人群、书目对象和归因定义的核对，不能据此推断转写过程、作者意图、试验数据失真或临床获益被推翻。重合数不当成独立随机观察，也不赋予概率或抄录判断；其中同一原始试验的正常转引会保留相同值。中文共识的期刊入口用于著录，安全措辞逐字核对自具名转载；期刊版该句未独立核实。查重限于所见公开索引，不能保证既往讨论覆盖完整。本文不提供临床治疗建议。
