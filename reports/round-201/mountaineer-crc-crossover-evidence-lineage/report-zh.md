# MOUNTAINEER：交叉后安全分母、疗效分析集与国内转引

## 已核实问题

1. **《肿瘤防治研究》把 AST 升高 10.7% 列在“队列C”名下；所引会摘把该值限定在交叉后。** 中文段落把天门冬氨酸转移酶（AST）升高列为队列 C 最常见的 ≥3 级治疗期间不良事件（TEAE）。所引 2024 年 ASCO 3509 号会摘在交叉后安全事件句里给出这项统计，另列 C 已接受研究治疗 30 人、交叉后 28 人；首报另列 C 入组 31 人。按一位小数的人数率，10.7% 在 28 人中对应 3 人，在 30 人和 31 人中各有 0 个整数分子。[中文原刊公开文字索引][Z]；[会刊 3509][J]；[作者机构会摘，Results][M]；[首报，Findings][P]。
2. **同一中文段落把另一项试验印作 DENSITY‑CRC01；相应参考论文题名和正式母刊均写 DESTINY‑CRC01。** 后者登记号为 NCT03384940；本报告主试验 MOUNTAINEER 的登记号为 NCT03043313。[中文原刊的相邻句与书目][Z]；[Siena 等，《柳叶刀·肿瘤学》原刊题名和摘要][D]；[MOUNTAINEER 原刊摘要][P]。

## 版次与分母对照

| 正式来源或统计角色 | 试验载量或分析对象 | 已发表字段 |
|---|---:|---|
| 首报入组（A/B/C） | 45/41/31 = 117 | 初始 A 为单队列；扩展后 B/C 随机。|
| 首报安全集（A/B/C） | 45/41/30 = 116 | A+B 为 86；C 单药段 ≥3 级 AST 升高为 2/30，原摘要显示 7%。|
| 首报疗效全集（A/B/C） | 45/39/30 = 114 | A+B 为 84；主要终点为两队列合并的盲态独立中央审查确认客观缓解率（cORR）。|
| 2022‑03‑28 首锁，A+B | 84 | cORR 38.1%（95% CI 27.7–49.3）；中位 DOR、PFS、OS 分别为 12.4、8.2、24.1 月。|
| 2023‑11‑02 终锁，A+B | 84 疗效；86 安全 | cORR 39.3%（95% CI 28.8–50.5）；中位 DOR、PFS、OS 分别为 15.2、8.1、23.9 月。|
| 终锁，C 交叉后 | 28 | 会摘的交叉后 DOR 中位数尚未达到（95% CI 2.8 月至不可估）；同阶段安全句中，全级别腹泻 39.3%、最常见 ≥3 级 AST 升高 10.7%。|

来源定位：[2022 会摘 LBA‑2，Results][E]；[2023 母论文，Methods 和 Findings][P]；[2024 会摘 3509，Results][J]及[机构原会摘完整文本][M]；[终末论文公开摘要][N]及[首次正式开放索引][NP]。C 的 OS 21.1 月（95% CI 17.0 月至不可估）在 3509 会摘的下一句标作 C，按会摘标签与上一句明确的交叉后 DOR 分列。

### 独立算术与正对照

- 受治安全集和疗效集的分母相差两席，来自 B 列 41 与 39。A+B 的合并 cORR 集合包含最初单队列 A。B/C 随机化和 A+B 描述性估计分列。[首报摘要][P]；[2024 会摘 Methods][M]。
- 首锁 3 个完全缓解和 29 个部分缓解合为 32，32/84 = 38.0952%。终锁 39.3% 在 84 人中对应唯一整数 33。按二项精确区间复算，两锁分别为 27.7113%–49.3444% 和 28.8010%–50.5488%，与原刊一位小数显示一致。美国 FDA 2023 年公告给 84 人、38% 和整百分点区间 28–49，也与首锁显示相容。[首报][P]；[终报][N]；[FDA 公告][F]。
- 终锁的两个 39.3% 跨不同统计角色：A+B 的 cORR 为条件计数 33/84，C 交叉后全级别腹泻为条件计数 11/28；两个分式精确相等。C 的 10.7% 同属交叉后句，但另指 ≥3 级 AST 升高。同一比例跨不同事件或集合本身是可解释的数字重合。[会摘 3509][M]；[终报][N]。
- 中华医学会消化病学分会官网转载摘译列 38.1%、8.2 月、24.1 月，对应首锁；2024 年《肿瘤防治研究》段中的 39.3%、8.1 月、23.9 月对应终锁。这两套值各自有来源。[分会官网相应段][C]；[中文期刊公开文字索引][Z]；[首锁会摘][E]；[终末论文][N]。

## 复核边界

仓内比对固定审阅头 `9e7138ca230027005bd90551f6a9d22de17e4d744bafa090260a04b10e59486e` 的完整 9,081 条树项，并读 R190 FIRE‑3/CALGB 80405、R195 TRIBE/TRIBE2、R163 FRESCO、R11 乳腺 HER2、R158 胃癌 HER2、R171 HER2CLIMB 正文。R171 涉同药但母试验为乳腺癌 HER2CLIMB。外部按 DOI、登记号和关键字段检查 PubPeer、Retraction Watch、Blacklight、ScienceAudit、Metascience Observatory 和出版方勘误的公开检索索引，未见专指该国内 AST 语境和试验拼写的既有纠正；这不代表各数据库的全量覆盖。较早 [ASCO Post 会议报道](https://ascopost.com/issues/august-25-2022/mountaineer-tucatinib-plus-trastuzumab-active-in-metastatic-colorectal-cancer) 与 [MedSci 报道](https://www.medsci.cn/article/show_article.do?id=1b8ce337587c) 已并列 86 人与首锁 38.1%；该并列只作流传背景。

中文刊字来自首次公开出版社索引，后续直开失败即停止；较早已公开看到的正式会摘、官方公告和原论文摘要分别标明层级。终末论文出版社详情出现访问门后未继续读取同物。精确计数是给定百分比精度和候选分母下的算术相容性，不能证明中文作者采用何种分母，也不把 C 交叉两阶段的计数相加。结果仅关于公开临床聚合数字与引文，不支持个案重建、临床建议或动机判断。

[Z]: https://www.zlfzyj.com/en/article/pdf/preview/10.3971/j.issn.1000-8578.2024.24.0833.pdf
[P]: https://pubmed.ncbi.nlm.nih.gov/37142372/
[E]: https://www.annalsofoncology.org/article/S0923-7534(22)01130-9/fulltext
[J]: https://ascopubs.org/doi/10.1200/JCO.2024.42.16_suppl.3509
[M]: https://mayoclinic.elsevierpure.com/en/publications/final-results-of-a-phase-2-study-of-tucatinib-and-trastuzumab-for/
[N]: https://pubmed.ncbi.nlm.nih.gov/41526345/
[NP]: https://www.nature.com/articles/s41467-025-67824-z
[F]: https://www.fda.gov/drugs/cancer-approvals/fda-grants-accelerated-approval-tucatinib-trastuzumab-colorectal-cancer
[D]: https://pubmed.ncbi.nlm.nih.gov/33961795/
[C]: https://csg.cma.org.cn/csg/a/vslnfl
