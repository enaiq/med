# 查重记录（2026-12-19 UTC）

目标 DOI **10.34133/cancomm.0020**，PMCID **PMC13058230**，题名关键词 `PEA15`、`Potential Oncogenic Regulator of VHL and HIF1A`，图谱关键词 `MES ZS-S3 log-rank overlap`、`GSE4024 GSE1898 113`。查重将“同一公开资料的历史披露”与“该文这两个面板的用途”分开。

| 入口 | 查核范围 |
|---|---|
| [Blacklight 原 RNG CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 数据行按 DOI 或标准化完整题名查得 0；SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`。 |
| [Metascience Observatory RNG](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) 与[附件项目](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 分别 418、26 数据行，目标 0；SHA-256 分别 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`、`c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82`。 |
| [Crossref](https://api.crossref.org/works/10.34133/cancomm.0020)、[Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&query=DOI%3A10.34133%2Fcancomm.0020) | Crossref 的 relation 为空，update-to、updated-by 缺项；Europe PMC 精确 DOI 1 条，主标题词联合 correction/erratum 0 条。 |
| [PubPeer](https://pubpeer.com/search?q=10.34133%2Fcancomm.0020) 与公开索引 | 应用搜索返回客户端框架；另按精确 DOI、题名、`MES ZS-S3`、`log-rank`、`GSE4024 GSE1898`、更正、撤回组合查问，结果包括原文和早期来源，当前搜索范围内未呈现同篇同图的重叠统计核查。 |
| [enaiq/med](https://github.com/enaiq/med) | 主分支代码搜索 `cancomm.0020`、`PMC13058230`、`PEA15`、`ZS-S3`、`GSE134568`、`GSE4024`、`GSE16757`、`GSE36376`、`GSE54236`、`OEP000321` 均得到 0 个命中。再直接读 R26 HCCDB 两目录共 9 个公开文件：只有 `hccdb-cohort-and-sorafenib-audit/results.json` 提及 OEP000321，其余目标词为 0。它是共享中山来源的对照；本案锚点为本刊 DOI、690 人合池和 Fig. 1E。 |
| 历史双来源使用 | [iSubgraph 原文](https://doi.org/10.1371/journal.pone.0078624)明列 GSE1898+GSE4024、139 人中 113 人有生存资料；[早期 VASP 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4262723/)同样明列两个 accession 和 113 个 OS 可用病例。既往披露纳入来源正对照，本案限 Jeong 等当前刊载的合池引用和生存图。 |

检索只覆盖给出的公开页面与当期索引。既有黑光 RNG 名单结果对本次同病例分型比较只起查重作用。
