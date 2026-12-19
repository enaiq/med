# 既有记录检查

核查时间：2026-12-19 UTC。对象为 DOI 10.1016/j.ncrna.2024.02.003、10.3389/fonc.2022.946967、10.1002/imt2.127，以及 CGGA301 与 CGGA325/693 的跨平台编号交集。

| 原生索引 | CSV 数据行数 | 三项 DOI 命中 | 校验阳性 DOI |
|---|---:|---:|---|
| [Blacklight RNG 附表](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 | 0 / 0 / 0 | 10.1371/journal.pone.0344573 |
| [Metascience Observatory EuropePMC RNG 导出](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 418 | 0 / 0 / 0 | 10.64898/2026.04.06.716785 |

同时对 DOI、已取得的 PMID 和 PMCID 检查全文列，对规范化标题检查标题列；三项标题、PMCID 和可用 PMID 命中均为 0。两文件 SHA-256 依次为 5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d、275752579a228a68af31119d84f7b4aa50467e2e5deb25e3150a1178a9fc9152。

复核公开检索用 DOI 或逐条题名分别配合 PubPeer、correction/erratum/retraction、CGGA301+CGGA325+overlap/duplicate/matched，以及示例 CGGA_ID（CGGA_1005、CGGA_1006、CGGA_1015）。检查[出版页之一](https://www.sciencedirect.com/science/article/pii/S2468054024000246)、[Frontiers 原文](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2022.946967/full)、[Wiley 原文](https://onlinelibrary.wiley.com/doi/full/10.1002/imt2.127)和三个 Crossref API（[Zheng](https://api.crossref.org/works/10.1016/j.ncrna.2024.02.003)、[ICOS](https://api.crossref.org/works/10.3389/fonc.2022.946967)、[iMeta](https://api.crossref.org/works/10.1002/imt2.127)）。三项 Crossref 的更新关系字段为空；当次公开检索结果中未见对应四项证据链的已公布纠正或论文级质疑：官方两版 84 个同号实体、共享总生存字段、Zheng 固定系数移除共享样本、另一篇明示零重叠。

**已知阳性资料：** [CGGA About](https://www.cgga.org.cn/about.jsp)披露 WES 与 RNA-seq 的 231 重叠。按官方 ID 和临床字段核验同 231；它是公开阳性对照。本文新增的核查对象是芯片/RNA-seq 之间的逐号、终点和国内论文固定公式。公开索引不是穷尽清单，也不是判定故意的依据。
