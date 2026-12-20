# 查重与同源控制

核查日：2026-12-20（UTC）。目标为韩红娟等（[期刊正式版](https://www.chinagp.net/CN/10.12114/j.issn.1007-9572.2021.02.103)），参考链为秦瑶等 10.12114/j.issn.1007-9572.2021.00.500 和 Malek-Ahmadi 10.1097/WAD.0000000000000145。本分案的核实对象是韩等表1/2/4、图1、摘要以及链接到秦等的时间单位。

| 公开排查 | 检索口径与观测 |
| --- | --- |
| [Blacklight 已列种子数据CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`，1,316非空物理行；两个中文条目的DOI/题名与韩等英文题名起始片段全为0。 |
| [Metascience Observatory RNG CSV](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`，8,891非空物理行，同五项查询全为0。 |
| [Metascience Observatory 补件CSV](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | SHA-256 `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82`，206非空物理行，同五项查询全为0。 |
| [出版社着陆页](https://www.chinagp.net/CN/abstract/abstract6254.shtml)、通用索引与 PubPeer | 用精确DOI、中文全题、作者＋题名，以及“勘误／更正／撤稿”和 `site:pubpeer.com` 组合；结果回到原刊、电子书及转引。期刊页和可见索引中未见上述发现的更正或具名质疑。PubPeer直接落地只给通用页面壳，独立站内结果未核实。 |
| 仓库冻结树 | 审阅起点 `84af739058183f88a8c8fbe16776259462e3afad712cd7643accefc14a5015fe`（4,646条路径的递归索引）。按韩等DOI和题名、秦等与 Malek-Ahmadi DOI 检索，并实读 [R46](../../round-46/framingham-apoe-mci-regression-audit/report-zh.md)、[R65](../../round-65/dementia-diagnosis-source-labels/report-zh.md)、[R76](../../round-76/general-psychiatry-cog-free/REPORT.md)、[R87](../../round-87/ad-ei-max-statistics/REPORT.md)、[R95](../../round-95/gait-ad-fold-fingerprint/REPORT.md)、[R97](../../round-97/parkinson-nomogram-units-validation/REPORT.md)。这些报告的设计、病例来源和证据对象各异。 |

两版韩等公开文稿的关键词和数值用于定位同一稿件，不计为独立数据。秦等是韩等正文明确引用的同团队综述；Malek-Ahmadi 作为其上游来源，两者用于核对时间单位。【查重的0只限定于该日、可见索引与冻结清单，不能外推至未收录、未公开或不可直接核实的记录。】
