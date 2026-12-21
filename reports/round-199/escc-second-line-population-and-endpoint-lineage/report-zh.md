# 晚期食管癌二线母试验：表列人群、终点和安全分级

## 核实的问题

1. **中山大学学报表1的两项试验共用一组安全数。** KEYNOTE-181 [17] 与 ATTRACTION-3 [18] 两行均印 **18.2%／40.9%**。KEYNOTE-181 原摘要将这对数列为两臂3–5级治疗相关事件；ATTRACTION-3 原摘要列两臂3–4级治疗相关 **38/209、131/208**，即 **18.2%／63.0%**。以同一208人计，40.9%对应85人；对照臂仅3–4级的原刊计数已经是131人。[中山原刊印521表1](https://xuebaoyx.sysu.edu.cn/rc-pub/front/front-article/download/43462181/lowqualitypdf/Immune-related%20Features%20of%20Esophageal%20Squamous%20Cell%20Carcinoma%EF%BC%9AA%20Multi-omics%20Perspective.pdf#page=3)；[KEYNOTE-181 原摘要](https://ascopubs.org/doi/abs/10.1200/JCO.20.01888)；[ATTRACTION-3 原摘要](https://pubmed.ncbi.nlm.nih.gov/31582355/)。
2. **Frontiers 表1的 KEYNOTE-181 与 KEYNOTE-180 行五项数字完全一致。** 两行均为 **PFS 2.0月、OS 5.8月、ORR 14.3%、等级安全列12.4%、人数121**。KEYNOTE-180 原刊中，2.0、5.8及12.4来自全体121人，14.3%来自鳞癌亚组9/63；KEYNOTE-181 [11] 所引原刊为628人随机比较，其中401人为鳞癌。[Frontiers 表1及书目](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1739762/full#T1)；[KEYNOTE-180 原刊](https://jamanetwork.com/journals/jamaoncology/fullarticle/2718411?resultClick=1)；[KEYNOTE-181 原摘要](https://pubmed.ncbi.nlm.nih.gov/33026938/)。
3. **Frontiers 同表的 ATTRACTION-3 安全列与试验会报的“严重”事件同值。** 表列等级栏 **16%／23%**。试验作者会报把 **33/209、47/208** 即四舍五入的16%／23%列为严重治疗相关事件，同段另以 **38/209、131/208** 列3–4级治疗相关事件。[Frontiers 表1](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1739762/full#T1)；[原会刊 LBA11 Results](https://www.annalsofoncology.org/article/S0923-7534%2819%2960388-1/fulltext)；[原刊作者摘要](https://pubmed.ncbi.nlm.nih.gov/31582355/)。
4. **Frontiers 同表给 ESCORT 的 ORR 栏填入月数。** 两臂均印 **7.4月／3.4月**。国内公开说明书表7的客观应答是 **46/228（20.2%）／14/220（6.4%）**；较早正式发表物把同一组月数放在中位应答持续时间（mDOR）栏。[Frontiers 表1](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1739762/full#T1)；[国内公开说明书表7](https://www.hengrui.com/uploads/20220111145740/f.pdf#page=25)；[较早正式表2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8042180/pdf/#page=3)。

## 复核细节

| 原刊口径 | 来源位置 | 离线对位 |
|---|---|---|
| KEYNOTE-180 全组与鳞癌亚组 | [Shah 原刊 Results、表2](https://jamanetwork.com/journals/jamaoncology/fullarticle/2718411?resultClick=1) | 全组客观应答12/121＝9.9%；鳞癌组9/63＝14.3%；全组3–5级治疗相关15/121＝12.4%。2.0月PFS、5.8月OS同属全组。 |
| KEYNOTE-181 随机与安全 | [Kojima 原刊 Methods/Results](https://ascopubs.org/doi/abs/10.1200/JCO.20.01888) | 两臂合计628，鳞癌401；鳞癌OS为8.2／7.1月。18.2%／40.9%为试验摘要的3–5级治疗相关事件率。 |
| ATTRACTION-3 的不同分析集 | [Kato 原摘要](https://pubmed.ncbi.nlm.nih.gov/31582355/)与[会刊 LBA11](https://www.annalsofoncology.org/article/S0923-7534%2819%2960388-1/fulltext) | 随机210＋209＝419；安全209＋208＝417；应答分析171＋158＝329，33/171与34/158分别四舍五入为19%与22%，复得综述相邻应答列。 |
| ESCORT 的随机与实际治疗 | [Huang 原摘要](https://pubmed.ncbi.nlm.nih.gov/32416073/)、[说明书表7](https://www.hengrui.com/uploads/20220111145740/f.pdf#page=25) | 随机457，实际治疗228＋220＝448；应答率在这两臂的计数上闭合。 |

`python3 verify.py` 使用 [source-values.json](source-values.json) 的公开聚合，一个百分点以下的舍入按表中标注精度复算。原刊位置见 [sources.md](sources.md)，结果见 [results.json](results.json)。固定去重底稿的最邻原文及外部索引检索记入 [prior.json](prior.json)。较早的试验原刊和综述已公开原始数字及对应终点；本次核对定位的是上述两张具体表的数值归属和引用落点。

## 解释边界

同值证明公开表格的数字和标签关系，不确定编辑错误的具体环节、方向或主观意图。对40.9%的85例和46例差额，是明确假设同一对照安全分析集、采用普通一位百分比舍入的诊断性复算；它不是从中山综述恢复出的患者记录。“严重”是另列的事件分类，不能替代分级；两个试验的分级上限和相关性口径按原刊各自保留。ESCORT 的DOR由较早公开的正式转引确定，原始作者摘要在本案中用于随机与受治人数；两者角色分列。既有披露仅限所检固定正文和可访问的外部索引；本核查不评价原试验有效性或临床方案。
