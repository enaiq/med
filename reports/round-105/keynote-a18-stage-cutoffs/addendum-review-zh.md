# 补核：宫颈癌放疗综述的 KEYNOTE-A18 组别顺序

## 已核实事实

1. **Zhang、Lou 综述表 1 把 KEYNOTE-A18 的 36 月 PFS 印成 56.9%／69.3%，组别次序为帕博利珠单抗 529 人、安慰剂 531 人。** 同表的 PFS 表头指定试验组在前、对照组在后，按此顺序差为 **−12.4 个百分点**。第105轮所核会议图的同一对数字按相反次序标示，差为 **+12.4**；同截止日 EMA 表 33 的两臂率为 **62.7%／54.5%**，差为 **+8.2**。综述紧邻的 36 月 OS **82.6%／74.8%** 与第二次期中分析同组序相符。[综述正式 PDF，第6页表1](https://link.springer.com/content/pdf/10.1007/s44178-025-00200-5.pdf#page=6) · [会议图，第130页](https://asset.researchtopractice.com/2025/Webinar/GMO/GMO2025_5_6_7_Mar1.pdf#page=130) · [EMA 表33与图10](https://www.ema.europa.eu/en/documents/variation-report/keytruda-h-c-003820-ii-0145-epar-assessment-report-variation_en.pdf#page=55) · [试验 IA2 正刊](https://doi.org/10.1016/S0140-6736(24)01808-7)。
2. **同一综述表 1 的 OUTBACK 列值落在两个报告版本之间。** 表列 5 年 PFS **63%／61%**，与 [2021 年 ASCO 原摘要](https://ascopubs.org/doi/10.1200/JCO.2021.39.15_suppl.LBA3) 逐数相符；其文献 [49] 指向 [2023 年完整报告，Results 和图4B](https://pmc.ncbi.nlm.nih.gov/articles/PMC11075114/#F4)，后者按同一干预顺序给 **63%／62%**。该完整报告分别列 **926 人随机**、**919 人纳入主要分析（463／456）**，综述表列 **465／461** 恰合随机总数。综述的 5 年 OS **72%／71%** 与完整报告一致。

## 版本核对

- [原刊](https://link.springer.com/article/10.1007/s44178-025-00200-5) 2025-10-23 上线，表及正文对 KEYNOTE-A18 的文献 [47] 均指 [Lancet 首次期中分析](https://doi.org/10.1016/S0140-6736(24)00317-9)。首次 PFS 图的 24 月数据和第二次期中 36 月资料分属两份报告；综述正文第7页仍叙述 PFS 改善，与该表该格按列顺序读取的方向相反。
- 本表的组序差是 `69.3−56.9` 与 `56.9−69.3` 的区别；互换数字使所显示的组间差变动 **24.8 个百分点**。因此，即使沿用会议图标注，该综述的数字与列序也应分别核对。正式数值以 EMA 表为准。[本轮主报告](report-zh.md)。
- 数据与检查命令：`python3 verify-addendum-review.py` 读取 [来源与聚合转录](addendum-review-values.json)。2026-12-20 查出版 HTML、PDF、DOI 与题名的更正、撤回、PubPeer，以及 Blacklight 和 Metascience Observatory 精确词检索；所见先行记录涵盖会议与监管的原始数字，未定位该表组序的具体公开勘误或独立标记。

## 证据边界

这里核的是公开版本、行列顺序和时点。原文取数过程及排版差异的成因需编辑记录确认；报告不据此推断作者意图或改变原试验结论。OUTBACK 两个整数百分数仅用作版本指纹，未从显示值反推未四舍五入的组间差或 P 值。
