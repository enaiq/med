# innovaTV 301 宫颈癌证据核查：大陆扩展分母、显著性表述与登记号

## 核实的版面事实

1. **中国团队综述把大陆合并分析的 74 人列为全球 502 人中的 74 人；大陆原刊把这 74 人拆为全球期 8 人和后续扩展期 66 人。** Tan 等 CEOG 2026 §3.2 明列全球 502 人、中国 74 人的包含关系。Wu 等《中国医学杂志（英文版）》正文的实际结构为：全球随机 **502**，其中中国大陆入组 **8**；扩展期新增中国大陆 **66**；中国大陆随机分析共 **74=8+66**。全球部分的大陆入组占比为 **8/502=1.59%**，综述所列组合对应 **74/502=14.74%**。以重叠 8 人计，两部分去重为 **502+74−8=568 个随机席位**。[CEOG §3.2][ceog]；[中国原刊研究人群段][china]；[全球原刊结果][global]。
2. **同一综述把大陆 OS、PFS、ORR 一起称为 “significant improvement”；同段的 PFS 区间和原会摘的 ORR 比较区间均横跨 1。** CEOG 列 PFS HR **0.52［0.27，1.03］** 和 ORR **14.3% 对 5.1%**。正式 609MO 会摘的对应随机两臂是 **35／39**，PFS 中位 **4.4／2.8 月**、同一 HR 和区间，ORR 正式比较 **OR 3.2［0.6，16.9］**。以显示精度反推，ORR 两组唯一整数分别为 **5/35、2/39**。按这两组计数做非分层双侧 Fisher，**P=0.244587**。[CEOG §3.2][ceog]；[609MO 原会摘结果][esmo]；[中国原刊结果][china]。
3. **同一登记号在两份公司正式披露中指向宫颈癌Ⅲ期中国延伸，登记原生记录则是实际 19 人的多实体瘤Ⅰ期药代研究。** Genmab 2023 年报、2024 年第一季度报告将完整组合 **ZL-1309-002／NCT05866354** 放在 innovaTV 301 中国延伸标签后。该登记的方案代码也是 **ZL-1309-002**，最后更新 **2023-11-27**，登记设计为 **Ⅰ期、非随机、实际 19 人、主要终点类别为药代参数**。NEJM 的全球随机和中国研究者的汇总正文均以 **NCT04697628** 标示 301 证据。[2023 年报药物章][sec1]；[2024 年一季报药物章][sec2]；[Ⅰ期登记 Researcher View][regpk]；[全球Ⅲ期正式登记][regglobal]；[中国原刊][china]。
4. **CEOG 将 FDA 完全批准与香港 2024 年 9 月放进同一句；两份官方记录分别落在 2024 年 4 月和 2025 年 8 月。** 美国 FDA 的传统批准日期是 **2024-04-29**；香港药剂业及毒药管理局《2025 药剂制品汇编》在 **HK-68833／TIVDAK** 行的香港注册日期为 **2025-08-28**。同一 FDA 产品的早期加速批准是 **2021-09-20**，依据 **innovaTV 204** 的单臂研究；正式全球确认数据来自 **301**。[CEOG §3.2][ceog]；[美国 FDA 传统批准][fda24]；[美国 FDA 加速批准][fda21]；[香港注册数据库][hk]（汇编 PDF 第 867 页、按 HK-68833 定位）。

## 复算与正对照

- **三个估计版本。** 全球 2023-07-24 的预设中期分析是 **253／249**，OS HR **0.70［0.54，0.89］，P=0.0038**，全球 PFS HR **0.67［0.54，0.82］**。大陆 2024-11-15 截止的分析是 **35／39**，中位随访 **11.5 月**，死亡事件 **13／20**，OS HR **0.55［0.27，1.15］**。中国原刊另分实际治疗安全集 **35／35=70**。CEOG 引的后次 OS **22.3／10.1 月，HR 0.44［0.23，0.87］** 有另一具名会议转述把随访列为 **17.7 月**；两份公开来源对中国早期分析和后来 OS 采用不同描述。PFS 与 ORR 可在有正式比较区间的 609MO 逐项复核；PFS 上限 **1.03** 即使允许两位小数舍入，仍至少为 **1.025**。[全球原刊与标签表 9][global]、[标签][label]；[中国原刊][china]；[会议转述][nccn]。
- **治疗线次与 Ⅱ期分母。** NEJM 全球表 1 把复发/转移情境既往治疗列为 **一线 308、两线 193、归类待定 1**，FDA 说明书同样写既往一或两线。《中华放射肿瘤学杂志》指南的署名公开转载写在一线系统治疗后进展，且准确转述 **502、11.5／9.5、4.2／2.9、17.8%／5.2%**。它所述 204 的 **101** 是实际接受干预的分析人群；[204 登记][reg204]记入组 **102**，[204 原刊][p204]与 [FDA 2021 审批摘要][fda21]采用 **101**，公开应答数 **7+17=24、24/101=23.76%**，8.3 月为该版中位缓解持续时间。[指南正式卷页][guide]；[署名转载的 ADC 段][reprint]；[全球原刊表 1][global]。

运行 `python3 verify.py` 重算集合、整数闭合、精确二项区间及非分层响应比较；刊值、字段和出处见 [evidence.json](evidence.json)。

**新颖性核查。** 以固定仓库头 `dfebb7b14e51956deaf86bdd44a6fa33fabbe089035450dd70dab80d8200e75f`（6,892 项）为基线，实读 R13、R30、R105、R141、R148 近邻；本案的复发/转移两三线随机、扩展和登记对照与前述术后、一线、病理和卵巢药物路线分开。用 DOI、NCT、表述原词做 PubPeer、Blacklight、Retraction Watch 和正式勘误的有界公开查询；已发现两次实际公开使用同一代码，证据指向各自原框架。

[ceog]: https://www.imrpress.com/journal/CEOG/53/3/10.31083/CEOG47269
[china]: https://journals.lww.com/10.1097/CM9.0000000000004094
[global]: https://www.nejm.org/doi/full/10.1056/NEJMoa2313811
[esmo]: https://www.annalsofoncology.org/article/S0923-7534%2825%2905995-2/abstract
[sec1]: https://www.sec.gov/Archives/edgar/data/1434265/000155837024001134/gmab-20231231xex99d1.htm
[sec2]: https://www.sec.gov/Archives/edgar/data/1434265/000155837024006478/gmab-20240502xex99d1.htm
[regpk]: https://clinicaltrials.gov/study/NCT05866354?tab=researcher
[regglobal]: https://clinicaltrials.gov/study/NCT04697628?tab=results
[fda24]: https://www.fda.gov/drugs/cancer-approvals/fda-approves-tisotumab-vedotin-tftv-recurrent-or-metastatic-cervical-cancer
[fda21]: https://www.fda.gov/drugs/cancer-approvals/fda-grants-accelerated-approval-tisotumab-vedotin-tftv-recurrent-or-metastatic-cervical-cancer
[hk]: https://drugoffice.gov.hk/eps/do/en/healthcare_providers/search_drug_database.html
[label]: https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=c9fe3f32-4219-466e-acb9-3f609b4f4df1
[nccn]: https://www.zhongliujie.com/index.php/news/show/id/2096.shtml
[guide]: https://rs.yiigle.com/cmaid/1545386
[reprint]: https://www.zhongliujie.com/index.php/news/show/id/736.shtml
[reg204]: https://clinicaltrials.gov/study/NCT03438396?tab=results
[p204]: https://pubmed.ncbi.nlm.nih.gov/33845034/

## 解释边界

入组所在地不等于国籍；568 只指按所刊重叠去重后的席位数量，不是已做的合并疗效分析。点估计可以支持效应方向；本核对不把“临床意义”与显著性等同，也不把粗 Fisher 或近似 Wald 当成试验的原检验。后次 OS 来源的具体锁库日、是否同次更新 PFS/ORR 及其检验层级未确证，不能由列在一起推定。药品注册日与上市、公告日等其他事件分开；指南发布页只用于著录，所引一线后措辞取具名转载，且可能涵盖更晚线次。两个披露文件与登记不一致不等于确定哪一个内部协议码应归给扩展。公开证据用于文献归属核验，不足以认定作者意图或试验造假；公开查重没有穷尽所有既有讨论，本文不提供临床建议。
