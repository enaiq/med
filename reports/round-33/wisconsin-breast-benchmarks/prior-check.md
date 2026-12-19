# 公开先例与检索日志（2026-12-19）

- **来源重叠先例。** [Wolberg、Street、Mangasarian 1995](https://pubmed.ncbi.nlm.nih.gov/7612134/) 的摘要明确把早期 166 人预后研究写为 569 人诊断队列的子集。[1994 AAAI 原始报告](https://cdn.aaai.org/Symposia/Spring/1994/SS-94-01/SS94-01-019.pdf) 给出了当时的随访版本。本项新增为当前 569/198 发布版逐列的精确记录数量、两层匹配条件和 AIP 图9/表VI的对照复算。
- **终点信息先例。** [Yoon 等，Sensors §4.1.3](https://www.mdpi.com/1424-8220/26/23/7403) 明示需排除 `Time`；[UCI 发布者的字段文档](https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/wpbc.names) 已解释其观察定义和 24 月口径。本项新增为目标国内原刊印数、可复算的端点敏感性、全数据及完整病例的配对对照。
- **结构化检索。** [Blacklight RNG CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) 500 行；[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings) RNG 418、补件 26、作者 38、图像 38 行。扫描 DOI、文章全题、WDBC/WPBC、数值 0.03181，源快照中这些字面键均为 0。实际 URL、行数、状态、字节数、摘要及 Crossref 查询结果见 [prior-results.json](prior-results.json)。
- **原刊与通用检索。** 以国内 DOI、题名、0.03181、88、WPBC，与勘误/更正/撤稿/PubPeer 组合；AIP DOI 与题名、correction/erratum/retraction/PubPeer 组合；另检索 Wisconsin WPBC WDBC overlap/duplicate、精确匹配数 139/156、时间泄漏。原刊检索回收正式 PDF 与特定问题所用原文。在已检公开入口，未发现李、张的表7/8区间冲突或 AIP 图9/表VI具体 126/139/156 对及剔除结果的既有公开记录。另以 DOI 做 [李、张 PubPeer 页面](https://pubpeer.com/search?q=10.1360%2FSST-2022-0470)、[AIP PubPeer 页面](https://pubpeer.com/search?q=10.1063%2F5.0358458)，服务器返回前端壳，公开网站索引检索不替代完整评论索引。Crossref 遇 429 的条目以真实查询状态留档。

这些是限定检索口径。缺少索引命中不能承诺全球首例或期刊无更新；数据同源及 Time 风险各有明确来源先例。
