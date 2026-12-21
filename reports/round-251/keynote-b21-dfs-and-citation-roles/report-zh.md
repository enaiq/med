# KEYNOTE-B21：国内引文、终点与亚组检验口径

## 核实的问题

1. **《中华妇幼临床医学杂志（电子版）》的 KEYNOTE-B21 段把引文挂到 NRG-GY018。** 吴达莹、李贵玲 §2.1 列全体两年无病生存（DFS）**75%／76%**、HR **1.02**，以及 dMMR 亚组 HR **0.31**，段末标 **[22]**。实际书目 [22] 是 Eskander 等复发或晚期试验（NEJM DOI `10.1056/NEJMoa2302312`）；这组数字对应另一个术后辅助试验 KEYNOTE-B21 的 Van Gorp 等原刊（Annals of Oncology DOI `10.1016/j.annonc.2024.08.2242`）。[国内刊物 §2.1 及文献 22][CN]；[B21 作者原刊][AO]。
2. **《肿瘤瞭望》访谈把 KEYNOTE-B21 的 dMMR 亚组结局写成 PFS。** 该页在高危子宫内膜癌术后的段落使用 PFS（无进展生存）；同母试验的正式作者亚组报告评估的是研究者判定的 **DFS（无病生存）**，两年估计为 **92.4%／80.2%**。[国内访谈原页][ION]；[B21 作者亚组正式报告][JCO]。

## 同一截点的结果与检验

以下按帕博利珠单抗／安慰剂的组序。2024-03-04 截点，全体 **1,095 人＝545＋550**，分为 dMMR **281 人**及 pMMR **814 人**。全体的正式比较为 DFS **HR 1.02［95% CI 0.79，1.32］，P=.570**；**75%／76%** 是同一总体的两年率估计。dMMR **141／140 人**，DFS **HR 0.31［0.14，0.69］**，两年率差 **12.2 个百分点**。国内正式刊物把 dMMR 的 DFS 率写作“显著改善”；作者明确该亚组为事前设定、**未做正式假设检验，也未分配 α**。名义 HR 区间、固定时点两年率和总体正式检验是三个不同统计字段。[Annals 原刊与正式会摘][AO] · [LBA28][LBA] · [JCO 亚组 Methods/Results][JCO]。

[JCO 已发布勘误][ERR]的字段为一处作者单位。运行同目录的 `python3 verify_b21.py` 可核对总数、引文号身份和两年率差；[证据表](evidence.json)列出刊位和固定库排查。

[CN]: https://zhfylcyxzz.cma-cmc.com.cn/CN/abstract/article/1673-5250/43613
[ION]: https://www.ioncol.com/article/NewsInfo.aspx?id=11087
[AO]: https://pubmed.ncbi.nlm.nih.gov/39284383/
[LBA]: https://www.annalsofoncology.org/article/S0923-7534%2824%2903847-X/abstract
[JCO]: https://ascopubs.org/doi/10.1200/JCO-24-01887
[ERR]: https://ascopubs.org/doi/full/10.1200/JCO-24-02691

## 范围

本件限于公开成人组级刊载与引文对照，不据此推断作者意图或作个体治疗判断。
