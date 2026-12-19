# 查重：CBM DRIA / Parikh 放疗暴露验证

2026-12-19 UTC；目标 DOI `10.20892/j.issn.2095-3941.2023.0303`、PMCID `PMC10976329`、PMID `38164720`、题名、`GSE179351`、`NCT03104439`。同时查询 `correction`、`retraction`、`erratum`、`PubPeer` 等。

| 范围 | 结果 |
|---|---|
| [Blacklight RNG 公示](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 条，目标匹配 0；SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`。 |
| [Metascience Observatory RNG 公示](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 418 条，目标匹配 0；SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`。 |
| [Metascience Observatory 附件公示](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 26 条，目标匹配 0；SHA-256 `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82`。 |
| [Crossref](https://api.crossref.org/works/10.20892%2Fj.issn.2095-3941.2023.0303)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/38164720/) 与[出版者](https://www.sciopen.com/article/10.20892/j.issn.2095-3941.2023.0303) | 原文首先发布于 2023-12-29，2024 期刊卷本；Crossref 更新字段为空。SHA-256 `74dbd42b2906514aa4597091c5ff51eb645ee3397ff139847cb63ef80380f307`。 |
| [PubPeer DOI](https://pubpeer.com/search?q=10.20892%2Fj.issn.2095-3941.2023.0303) 与外部公开索引 | 站内 HTTP 403；可见原文及引文，外部索引对本报告核对事项匹配 0。 |
| [med 主分支](https://github.com/enaiq/med) | DOI 后缀、主稿标识、GSE179351、NCT03104439 均 0；R25 TIGER 和 R63 胃癌 CT dMMR 归不同研究。 |

原试验本身已真实区分 44 人照射和 21 人未照射，属于已出版正对照；本报告的新部分是独立重建 DRIA 所用 22 人及分组、暴露与生存数值。覆盖限冻结公示和可检索索引，受访问限制的站内讨论保留为边界。
