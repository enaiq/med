# CABINET 神经内分泌瘤试验：298 席的两种分组与公开转引

## 已核的刊载差异

1. **FDA 批准公告把 298 人写成胰腺神经内分泌瘤（pNET），随后在同页将 298 人拆成两个队列。** 2025-03-26 公告 L64 的总体句尾为 “pNET”；L66、L68 分列 **99 人 pNET、199 人胰腺外神经内分泌瘤（epNET）**。两数相加为 **298**。《中国癌症杂志》2025 指南表15［233］采用同一试验的原随机分类，列 **95 人 pNET、203 人 epNET**，合计同为 **298**。[FDA 公告 L64–69][FDAWEB]；[中国指南表15［233］][CN]；[FDA 审评印52–53][FDA52]。
2. **FDA 审评把不同分析层的人数拼入同一句，并在两个位置将 7 名错分者写为 pNET→pNET。** 印14在“ITT”句中列重分类的队列总数 **epNET 199、pNET 99**，括号却放入原随机的研究臂人数 **134、64**，相应的重分类研究臂人数为 **132、66**。印74正文和印118表36注各写 **7 人 pNET→pNET**；印14、52和印118正文则明确 **7 名实际 pNET 原误入 epNET、3 名实际 epNET 原误入 pNET**。申请人两张原随机表提供四格数字，逐臂闭合 **64／31、134／69 → 66／33、132／67**。[FDA 审评印14][FDA14]、[印18][FDA18]、[印52][FDA52]、[印74][FDA74]、[申请人表18][FDA76]、[申请人表20][FDA79]、[印118表36及正文][FDA118]。
3. **同一审评将“随机并受治”写作 298；实际受治层另列 293。** 印18写 2023-08-24 截止前的 **298**；印45和印131以同截点给受治安全集 **293＝195＋98**，按原随机队列为 **94＋199**。两个分析集各有明确人数。[审评印18][FDA18]、[印45][FDA45]、[印131][FDA131]。

## 逐臂还原与各载体口径

以下顺序为卡博替尼研究臂／安慰剂对照臂。将申请人印76、79的已发表实际瘤种计数按原随机归属分列：

| 原先随机归属 | 原合计（研究／对照） | 经核实是 pNET | 经核实是 epNET |
|---|---:|---:|---:|
| pNET | 64／31 | 62／30 | 2／1 |
| epNET | 134／69 | 4／3 | 130／66 |
| 经核实分类总计 | 198／100 | **66／33** | **132／67** |

净变化为 pNET **＋4**、epNET **−4**，两层总数均为298。印14混列若按同层相减，隐含 pNET、epNET 的对照臂为 **35、65**，区别于原随机 **31、69** 和经核分类 **33、67**。受治安全集的 **epNET 199** 与重分类疗效分析的 **epNET 199** 数值相同，pNET 则为 **94** 与 **99**，全试验为 **293** 与 **298**。[FDA 印14][FDA14]、[印52][FDA52]、[印74][FDA74]、[表18和20][FDA76] [FDA79]、[印45和131][FDA45] [FDA131]；[离线复算](reproduce.py)。

CABINET **NCT03375320／Alliance A021602** 的主要终点为独立中央评审的无进展生存（PFS）。中国指南表15及中华医学会消化病学分会正式网站转引，对应 **NEJM** 的原随机分类；它们是同一试验的两条中文传播。[NCI登记][NCI]；[NEJM正式摘要][NEJM]；[中国指南表15][CN]；[中华医学会官网 TOP1][CMA]。

| 载体及分析层 | pNET：人数；PFS（月，研究／对照）、HR［95% CI］ | epNET：人数；PFS（月，研究／对照）、HR［95% CI］ |
|---|---|---|
| NEJM 正刊；中国指南转引同人数与中位数 | **95**；13.8／4.4，.23［.12，.42］ | **203**；8.4／3.9，.38［.25，.59］ |
| EMA 表10–11与ESMO 1141O，原随机归属，2023-08-24截止 | **95**；13.8／4.5，.23［.12，.42］ | **203**；8.5／4.0，.38［.25，.58］ |
| FDA 审评及公告，经核实瘤种重新归属 | **99**；13.8／3.3，.22［.12，.41］ | **199**；8.5／4.2，.40［.26，.61］ |

[NEJM摘要][NEJM]；[中国指南][CN]；[EMA 表10–11][EMA]；[ESMO 1141O][ESMO]；[FDA印52及公告][FDA52] [FDAWEB]。EMA 脚注把 95% CI 定为描述性：原计划在该期中节点作无效性评估，但试验在该节点提前停止，Ⅰ类错误未正式控制，表内省列 P。FDA 说明书统计采用经核实的瘤种和分层因素，公告给两队列 P＜.0001；这些是各自正式分析的表述。

## 同表统计角色：缓解率差与 P

申请人表22的原随机 epNET，独立中央评审确认应答为 **7/134 对 0/69**；表列风险差 **5.2 个百分点［1.5，9.0］**、**P＝.0524**。脚注 c 明示区间为大样本渐近界，P 为分层 Cochran–Mantel–Haenszel 检验。按刊载汇总作粗风险差和不合并方差 Wald 区间，得 **5.2239［1.4565，8.9913］** 个百分点，显示精度逐项吻合。独立的不分层合并方差评分检验得 P≈**.05334**，固定边际双侧 Fisher 得 **.09790**。FDA 印115说明该终点的 SAP 角色为描述性，不是正式检验终点。[申请人表22与注 c][FDA84] [FDA85]；[FDA印112、115][FDA112] [FDA115]；[输入与出处](evidence.json)。

## 复核范围

采用 [Handmer 的跨文件对读与复算原则][METHOD]。固定 [审阅头 e11f0d9e…][TREE]，递归 **8,876** 项，实读 R126 NETTER、R147 PROMID／CLARINET、R166 COSMIC‑311、R171 pNET 分级、R192 十二指肠 NET、R146 胆管癌。R126、R147 已引用同一中国指南的 NETTER 和 PROMID／CLARINET FORTE 字段；本轮另核 **CABINET［233］** 及其监管文本。

3／7 的错分类早已由 FDA 披露，另见[既有二级讨论][KNOWN]。新增的是具体公告、评审句、表注和分母对应的复核。NEJM 的 .NEJMc2503524 在 [NLM][LETTER] 标为通讯回复。按 DOI、NCT、数字和期刊检索公开原刊、监管、PubMed、PubPeer、Blacklight、ScienceAudit、Metascience Observatory 和 Retraction Watch，尚未定位对首列具体字段的正式更正。后续受限原刊及等价入口停止，只引用之前正常可见的原始出版索引和仍可直接核对的正式文本。数据限公开聚合；本报告不推定差异成因、研究人员动机或临床用法。

[CN]: https://www.china-oncology.com/zh/article/doi/10.19401/j.cnki.1007-3639.2025.01.010/
[CMA]: https://csg.cma.org.cn/csg/a/gf0nil
[NCI]: https://www.cancer.gov/research/participate/clinical-trials-search/v?id=NCT03375320
[NEJM]: https://www.nejm.org/doi/full/10.1056/NEJMoa2403991
[ESMO]: https://www.annalsofoncology.org/article/S0923-7534(24)02719-4/fulltext
[EMA]: https://www.ema.europa.eu/en/documents/product-information/cabometyx-epar-product-information_en.pdf#page=34
[FDAWEB]: https://www.fda.gov/drugs/cancer-approvals/fda-approves-cabozantinib-adults-and-pediatric-patients-12-years-age-and-older-pnet-and-epnet
[FDA14]: https://www.fda.gov/media/186982/download#page=14
[FDA18]: https://www.fda.gov/media/186982/download#page=18
[FDA45]: https://www.fda.gov/media/186982/download#page=45
[FDA52]: https://www.fda.gov/media/186982/download#page=52
[FDA74]: https://www.fda.gov/media/186982/download#page=74
[FDA76]: https://www.fda.gov/media/186982/download#page=76
[FDA79]: https://www.fda.gov/media/186982/download#page=79
[FDA84]: https://www.fda.gov/media/186982/download#page=84
[FDA85]: https://www.fda.gov/media/186982/download#page=85
[FDA112]: https://www.fda.gov/media/186982/download#page=112
[FDA115]: https://www.fda.gov/media/186982/download#page=115
[FDA118]: https://www.fda.gov/media/186982/download#page=118
[FDA131]: https://www.fda.gov/media/186982/download#page=131
[LETTER]: https://pubmed.ncbi.nlm.nih.gov/40334170/
[KNOWN]: https://www.hematologyandoncology.net/supplements/modern-approaches-in-neuroendocrine-tumors-nets/
[METHOD]: https://science.caseyhandmer.com/alzheimers/
[TREE]: https://github.com/enaiq/med/tree/e11f0d9eb82bb531ac985113571fb81558851137dcfda0d27232e1ee672486c2
