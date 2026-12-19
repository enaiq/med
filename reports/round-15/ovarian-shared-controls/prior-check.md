# 先前披露核查

UTC 快照：2026-12-19。主要目标是 [刘等 2023 原刊](https://journal.gxmu.edu.cn/article/doi/10.16190/j.cnki.45-1211/r.2023.05.017) 的图 5 两基因图形、表 2 正常样本数和五组筛选；另查共同 CEL 是否已被独立点名。

| 检查 | 结果 |
|---|---|
| [Blacklight RNG 清单](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 条；目标 DOI 及下列三个相关 DOI 各 0 命中，阳性对照 10.1371/journal.pone.0344573 命中；CSV SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`。 |
| [Metascience Observatory Europe PMC RNG 清单](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 418 条；四个 DOI 各 0 命中，阳性对照 10.64898/2026.04.06.716785 命中；CSV SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`。 |
| 文章及图件搜索 | 题名、DOI 分别与 PubPeer、Blacklight、erratum、撤稿、更正及图5/PCDH17/RNF128/duplicate 组合；索引命中原刊及相邻研究。目标 Crossref 请求返回 404，故以原刊为版本来源。 |
| 样本关联搜索 | GSE27651/GSE29450 分别加 HOSE2008、duplicate、same controls、具体异号 GSM（GSM372258/GSM729044、GSM372259/GSM729045、GSM372263/GSM729053）；检得同批使用两个系列的创制研究和下游分析。 |

索引校验另外查询 DOI `10.1186/s13048-018-0467-z`、`10.1186/s13048-024-01527-9`、`10.3390/pharmaceutics11090454`。

既有 [Doppelgänger 研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC5241903/) 在 Niigata 四组 GSE12470/GSE17260/GSE32062/GSE32063 公布 139 个匹配，另覆盖若干其他卵巢临床数据；本报告排除这些已报道配对。既有 [Pharmaceutics 原始研究](https://doi.org/10.3390/pharmaceutics11090454) 和 [2018 七队列分析](https://doi.org/10.1186/s13048-018-0467-z) 同时枚举 GSE27651 和 GSE29450 及正常对照分母。本次复核增加不同 GSM 对应逐字节相同 CEL 的六对清单，并量化在国内指定文章中的差异筛选和原图结果。

## 范围

上述索引属于已公开的有限快照，Blacklight 与 Metascience 所列快照主要覆盖 RNG，不能排除其他子项目、未收录帖子及未公开往来。
