# 第五轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与仓库复核 |
|---|---|---|
| 中国食管癌诊疗指南中英文版 | 第二条治疗分组由 cT2N1 印为 cT2N0。英译表 A3 的 T1–3 N1 造成三个 N2 组合空缺，两个 N1 组合跨期；A4 的分化等级也出现空缺与重叠。交界部的条件连接方式另有差异。 | [卫健委中文](https://www.nhc.gov.cn/yzygj/c100068/202204/0c1f7d3aca0545abbeb02030ce255930.shtml) · [英文刊版](https://doi.org/10.21147/j.issn.1000-9604.2022.04.01) · [分案](esophageal-guideline-staging/report-zh.md) · [复核](esophageal-guideline-staging/results.json) · [肺癌版附查](esophageal-guideline-staging/lung-followup-zh.md) |
| 中国社区认知筛查指南 | 指南用 AD8≥2 起筛，而所引研究的 85%/74% 对应 ≥1；原表 ≥2 的结果是 73%/80%。指南将 MoCA 26 分纳入 MCI 分支，所引 90%/87% 验证把 ≤25 分列为阳性。源研究的 MCI 六格预测值与 105/178 复算吻合，表面队列为 27/100；指南的工时、量表数量及货币成本引证所用工具和结局有别。 | [指南](https://doi.org/10.3760/cma.j.issn.0254-9026.2025.11.002) · [分案](community-cognition-guideline/report-zh.md) · [复算](community-cognition-guideline/results.json) |
| 肝癌分类与复发模型 | 图 4 两组评价 21/56 人，图 5 加入临床变量后按 ROC 与 PR 复得 19/51 人；S8 中队列 2 的两类计数 52/5，图 3 及其曲线文件为 33/7；补表 S7 的 0.75 也等于图 3J 所列区间下限，原图 AUC 0.85，曲线积分 0.853532。 | [原刊](https://doi.org/10.1002/imt2.70123) · [分案](hcc-tcg/report-zh.md) · [复算](hcc-tcg/results.json) |
| PREACT 胃癌 III 期试验 | 正文将 R0（81/100、70/94）与 P=.052 并列；标准患者表 Fisher 为 .30255。另将 ypT0–T1（25/100、11/94）与 .339 并列；粗 Fisher .02570。表 3 将两值列在完整分类标题；正文、方案及公开分层的可行替代分别核对。 | [原刊表 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12857758.1/PMC12857758.1.pdf#page=7) · [分案](preact/report-zh.md) · [复算](preact/evidence.json) |
| SCTP 肝癌空间识别公开基准 | CopyKAT 有预测的 15,884 个点位中，公开代码按行号与原标签比较时仅 5,698 个编号对应。按键连接使三张切片的 AUC 改变。原刊图 1I 与仓库缓存数值是不同版本；缓存另有 F1 阳性类别与 Brier 标签、AUCPR 超出上界。 | [作者固定脚本](https://github.com/valerychu/SCTP_iMETA/blob/dbd4880a4e558214f99fc90a44a2f619e678e248/Fig1/Fig1.Rmd) · [分案](sctp-benchmark/report-zh.md) · [复算](sctp-benchmark/results.json) |
| CD143⁺ 结直肠癌研究数据与生存图 | 2023 论文列 CRA008214 为公开，GSA 在核查日显示拟于 2027-12-01 开放；低组两个不同终点的红线 15 处下降重合，公布 P 值均可由与图相容的风险集重现。 | [GSA 官方查询](https://ngdc.cncb.ac.cn/gsa/search?searchTerm=CRA008214) · [分案](cd143-survival-archive/report-zh.md) · [汇总](cd143-survival-archive/results.json) |
| STRATEGIC-1 结直肠癌试验 | 再引入两组的四个 ORR 区间端点与精确泊松同值，普通治疗线六组与二项精确区间同值；二线左侧肿瘤表 n=61 而 16.7% 与区间和 OR 对应 10/60。正文随访中位 68.4 月在所列区间 76.45–97.97 月之外。 | [原刊](https://doi.org/10.1038/s41392-026-02639-y) · [分案](strategic-1/report-zh.md) · [复核](strategic-1/evidence.json) |
| 肝癌 GAS5 汇总 | 134 条母系列记录中确认 16 对跨编号的相同 CEL，包含子系列的两条汇总行占固定效应 46.2%。正文写随机效应，森林图的固定效应模型可复得 0.5440；GSE55092 的 140 份标本来自 11 名受试者，按人聚合的 9 对估计为 0.2741。 | [原刊](https://doi.org/10.4251/wjgo.v16.i4.1514) · [分案](hcc-gas5/report-zh.md) · [复算](hcc-gas5/results.json) |

核查日期：2026-12-18（UTC）。原版出处、校验值与复算入口见各分案。

## 证据边界与说明

中英文指南核对限于所列版本和规则组合，不能推算已经采用的分期或临床人数。社区筛查采用公开汇总输入，历史计算与实际执行仍需原始记录。肝癌曲线能确定数值分母或 AUC 区别，但无法单独分解模型调整与病例变化。各分案不据此判断作者动机或给出诊疗建议。

PREACT 的比较对象与分层模型需从真实交叉表或程序核实；公开分层的反例只是可行性界限。

SCTP 错配可在仓库脚本与缓存复算，正式刊图为另一个数值版本；GSA 的日期只表示核查日所见状态；STRATEGIC-1 的实际区间方法与分母需作者分析材料确认。


GAS5 的 118 是不同芯片数上界；按人聚合的对照分析仍有正向差异，不能由单项复算断定完整分析过程。
