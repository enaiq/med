# 查重与来源窗口

核查对象：Qi 等，DOI 10.20892/j.issn.2095-3941.2024.0514，PMID 40643201，PMCID PMC12418268。核查日 2026-12-19 UTC。以 [Handmer 的原始公开取证页](https://science.caseyhandmer.com/alzheimers/) 的原证定位、备择解释与版本留存为参照，本案独立复算了两种决策阈值及同队列图表。

| 资料 | 冻结行数 | DOI 后缀、PMID、PMCID、题名前缀命中 | SHA-256 |
|---|---:|---|---|
| [Blacklight 原 CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 | 0、0、0、0 | `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d` |
| [Metascience Observatory：RNG](https://metascienceobservatory.org/scaling-forensic-metascience/findings) | 418 | 0、0、0、0 | `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf` |
| [Metascience Observatory：补表筛查](https://metascienceobservatory.org/scaling-forensic-metascience/findings) | 26 | 0、0、0、0 | `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82` |

连接数据每行字段并统一小写，逐项匹配 `2024.0514`、`40643201`、`pmc12418268`、`comprehensive strategies for management of postoperative`。enaiq/med 默认分支检索前三项为 0；既有 HCC、胆管与 HPR 相关临床研究按 DOI、数据和终点隔离。

- 精确 DOI、PMID、PMCID、题名另配 `correction`、`erratum`、`retraction`、`PubPeer`、`99.99 97.50`、`205.6 87.3`、`HPR nomogram`。公开索引显示原刊、出版新闻与既有分类研究，所见条目没有本报告的阈值混淆矩阵复算。研究团队的 [2022 四类复发原论文](https://pubmed.ncbi.nlm.nih.gov/35810457/) 已被 2025 本文引用，用作概念来源的对照。
- [Crossref DOI](https://api.crossref.org/works/10.20892/j.issn.2095-3941.2024.0514) 的 relation 为空，未返回 update-to/updated-by；[PubMed](https://pubmed.ncbi.nlm.nih.gov/40643201/) XML 中无 CommentsCorrections；[Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID%3A40643201&format=json&resultType=core) 中无 commentCorrectionList。[PubPeer DOI 查询](https://pubpeer.com/search?q=10.20892%2Fj.issn.2095-3941.2024.0514) 提示 challengeRequired，另做站域索引检索；不将其空载荷视作站内无讨论。
- 该查重限冻结快照及可见索引，不代表所有公开或未公开调查的穷尽。
