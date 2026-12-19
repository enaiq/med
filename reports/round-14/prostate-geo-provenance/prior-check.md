# 先前披露核查

检查时点：2026-12-19 UTC。目标为国内两篇文章的具体样本分母、标签、终点及 AUC 差值，以及两篇伴随论文中「独立」设计与公开 GEO/GSM 资料的逐项对应。

| 检查项 | 实测记录 |
|---|---|
| [Blacklight 公开 seeded_in_paper.csv](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 条。全部 4 个目标 DOI 各 0 命中；阳性对照 10.1371/journal.pone.0344573 命中。公开 CSV 字节流 SHA-256：`5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`。 |
| [Metascience Observatory Europe PMC RNG 公布表](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 418 条。4 个目标 DOI 各 0 命中；阳性对照 10.64898/2026.04.06.716785 命中。公开 CSV SHA-256：`5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`。 |
| 期刊页面、DOI 和题名组合索引 | 每个 DOI 分别组合 PubPeer、correction、erratum、质疑、更正或 overlap，以及 GSE70770；本轮返回原文、同领域应用及下列已知资料关系。 |
| Crossref | Aging 的目标条目返回空更新关系。其余三条在本次直接请求分别返回 404、404、429，以出版者页面和期刊索引作为这一轮记录。 |

四个目标 DOI：`10.12122/j.issn.1673-4254.2025.08.09`、`10.3969/j.issn.0253-9802.2023.07.005`、`10.3389/fonc.2023.1162653`、`10.18632/aging.205727`。另组合三 accession `GSE70768 GSE70769 GSE70770` 与 `overlap`、`duplication`、`independent` 和 `validation` 查既有用法。

### 已公开的相关关系

- [GEO GSE70770](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70770) 已标出 SuperSeries 与表达子系列；[ProstaTrend 原始学位研究](https://ul.qucosa.de/api/qucosa%3A90421/attachment/ATT-0/#page=92) 的队列清单亦把 70768、70769 与母系列关联。在此次工作中，新增的检验是把明确的下游分母和「独立」陈述与逐个 GSM、事件时间、探针、阈值及原图数字对照。
- [DESNT 原始研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC5669460/) 和[后续原始分析](https://doi.org/10.1038/s41416-020-0799-5)记载 CancerMap 和 CamCap 的公共样本复用；这与本报告的 GEO 母子关系在资料设计和登记上分属不同对照。
- [GEO GSE6608](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE6608) 登记癌旁正常组织与 GSE6919 SuperSeries 关系。本次新增逐项核对为其 181 个数组、1,787 点探针读数，以及王等 RNF187 图中署录与矩阵分母。

### 范围

以上为可重做的索引快照。所测 Blacklight、Metascience 表为相关已公开项目名单，主要覆盖 RNG；搜索结果不能排除其他项目、未被收录的评论或未公开讨论。公开登记中已经有的父子关系与考察具体论文分母、终点和统计依赖是分开的事实。
