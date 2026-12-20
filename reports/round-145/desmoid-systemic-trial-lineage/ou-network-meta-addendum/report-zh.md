# 补证：Ou 等硬纤维瘤网状荟萃分析的疗效、人数与证据网络

## 已核问题

1. **培唑帕尼的 17 名缓解者在荟萃分析里成为 17%。** 北京大学团队 Ou 等于 2024 年在 *Discover Oncology* 的 §3.2 和表 2 均列 DESMOPAZ 培唑帕尼 ORR **17%**、化疗 **25%**。原试验 Results/Fig. 2A–B 为 **17/46＝37.0%** 与 **5/20＝25.0%**。按刊值两臂差 **−8 个百分点**，按原试验计数为 **+12.0 个百分点**。Ou 同一讨论又形容培唑帕尼的 ORR 略高于索拉非尼；其表 2 索拉非尼为 33%，原试验 37% 与该描述方向一致。[Ou 正文及表 2][ou]、[表件][t2]；[DESMOPAZ 正式试验][des]、[作者存档 Results][hal]

2. **同一篇的疗效正文将 HR 和 PFS 中位数接到错误对象，表 2 则保留原对象。** §3.2 将 PFS HR **0.29** 与培唑帕尼相连，表 2 的 DESMOPAZ 一栏为 **NM**，而 **0.29（0.15–0.55）**位于 DeFi 的随机治疗比较栏。DeFi 正文描述又将 **15.1 月**放进 nirogacestat 结果句；原试验与 Ou 表 2 均将该中位 PFS 列入**安慰剂臂**，nirogacestat 臂为**未能估计**。DESMOPAZ 两臂中位 PFS 的表值为 NE，本试验的试验内六个月主要分析与正式跨臂 HR 属不同量。[Ou §3.2、表 2][ou]、[表件][t2]；[DeFi Results][defi]；[DESMOPAZ Outcomes/Statistical analysis][hal]

3. **表 1 的男性百分数两处复现男性人数，摘要总数与两张表采用不同分母。** Gounder 2018 行在 “Sex of male (%)” 写 **27**，其随机基线为男 **27/87＝31.0%**；Gounder 2023 行写 **50**，其随机基线为男 **50/142＝35.2%**。DESMOPAZ 行的 36 则确为 **26/72＝36.1%**；该行年龄中位数列 38，原研究表 1 整体为 40 岁、两组为 35／42 岁。Ou 摘要、§3.1 列合计 **295 人**；表 1 的三个随机总数 **87＋72＋142＝301**，表 2 六个表头按顺序来自三个原研究安全性集合 **(49＋36)＋(48＋22)＋(69＋72)＝296**。[Ou 摘要、§3.1][ou]、[表 1][t1]、[表 2][t2]；[A091105 随机表 1、Safety][sor]；[DESMOPAZ 作者存档表 1、表 4][hal]；[DeFi 随机表 1、安全表 2][defi]

## 复算与传播

- **295** 可由已刊不同阶段人数形成至少两种算术组合：**84＋70＋141**（A091105 疗效／DESMOPAZ 安全／DeFi 安全），或 **87＋66＋142**（A091105 随机／DESMOPAZ 疗效／DeFi 随机）。因此表面合计的差额不能定位实际输入。Ou 表 2 的 DESMOPAZ **48/22** 是接受治疗者，其 RECIST ORR 的来源分母 **46/20**；A091105 的 ORR 是 **16/49、7/35**，而表头的安慰剂人数 **36**来自安全集。[原试验][sor]、[DESMOPAZ][hal]、[DeFi][defi]；[Ou 表 2][t2]
- 若按药品分节点，三篇原试验提供三条边：索拉非尼对安慰剂、培唑帕尼对甲氨蝶呤＋长春碱、nirogacestat 对安慰剂。把两试验的安慰剂视为共同节点后，网络仍有**两个连通分量**；把索拉非尼和培唑帕尼合为 **VEGF-TKI** 类别节点后成为**一个**。Ou §3.2 的网状比较用这一类别作汇总标签。这个连通性核查只用表 1 的三条公开边，也把类别假设与随机试验的药品分配分开。[Ou 表 1][t1]、[§3.2/Fig. 2][ou]
- NICE 2026 技术评估 TA1199 §3.5 直接链接 Ou 文献，以**识别三项相关试验**。评估组另行报告其固定效应网状比较，并讨论 PFS 的跨试验差异。该公开段落提供的是试验遴选的传播证据；Ou 中的 17%、错接的 HR、中位数和人数是上列出版物的字段核对。[NICE §3.5–3.6][nice]
- 2022 年 Riedel 等的 *Cancer* 综述表 1 已把 DESMOPAZ ORR 正确列作 **37%/25%**，其展示的 48/22 可和安全性集合对齐。它是已存在的正确转引，区别于本次对 Ou 的印值核对。[Cancer 正式综述][control]

运行 `python3 -I -S verify.py`，输入仅为 [evidence.json](evidence.json) 的公开汇总数字和试验臂标签。[主报告](../report-zh.md)另列同一试验在中国原刊中出现的 55%/37% 和分析窗口问题。

## 边界

不同基线、结局和安全集合分别使用不同分母本身可以合理；这里核对的是给定标题下的人数与表值。数字相符不证明转写经过，图表和正文也不揭示实际合并模型的数据输入。图的连通性结果只针对三条公开随机分配边和给定节点归类，不能推断药物作用等同。NICE 的引文不证明其复用了 Ou 的疗效数字。公开查重按精确 DOI 和字段检查可见结果；报告不推断研究人员意图，不给治疗建议。

[ou]: https://link.springer.com/article/10.1007/s12672-024-01494-z
[t1]: https://link.springer.com/article/10.1007/s12672-024-01494-z/tables/1
[t2]: https://link.springer.com/article/10.1007/s12672-024-01494-z/tables/2
[des]: https://www.thelancet.com/journals/lanonc/article/PIIS1470-2045(19)30276-1/fulltext
[hal]: https://hal.science/hal-02533355
[sor]: https://pmc.ncbi.nlm.nih.gov/articles/PMC6447029/
[defi]: https://www.nejm.org/doi/full/10.1056/NEJMoa2210140
[nice]: https://www.nice.org.uk/guidance/ta1199/chapter/committee-discussion
[control]: https://acsjournals.onlinelibrary.wiley.com/doi/full/10.1002/cncr.34332
