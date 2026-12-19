# 查重记录

核查日：2026-12-19 UTC。主案 Tapak 等 DOI `10.1016/j.gpb.2015.04.001`（PMID 25907251，PMC4563215），复现对照 Sun 等 `10.1002/bimj.202100164`（PMID 35934836，PMC10087963），共用 GEO `GSE5479`。

| 来源 | 核查结果 |
|---|---|
| [Blacklight 明示种子数据](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) 500条，冻结 SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d` | 两个 DOI、PMID、PMCID各0条 |
| [Metascience Observatory：Europe PMC RNG](https://metascienceobservatory.org/scaling-forensic-metascience/datasets/europepmc-rng/csv) 418条，冻结 SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf` | 同上各0条 |
| [Metascience Observatory：Europe PMC 补件](https://metascienceobservatory.org/scaling-forensic-metascience/datasets/europepmc-supplementary-files-scan/csv) 26条，冻结 SHA-256 `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82` | 同上各0条 |
| [原刊](https://academic.oup.com/gpb/article/13/3/169/7224896)、[Crossref 主 DOI](https://api.crossref.org/works/10.1016/j.gpb.2015.04.001)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/25907251/) | Crossref 更新/关系字段为空 |
| 网页索引及 PubPeer | DOI、PMID、PMCID、题名结合 correction、corrigendum、erratum、expression of concern、retraction 或表3等数值，索引可见的是原文、普通转引或其他版本；PubPeer 直查为 HTTP 403 |
| enaiq/med 主分支代码索引 | 两个 DOI 及 `GSE5479` 各0条；已有 GSE13507 芯片另案，来源不同 |

此前由 Binder、Tapak、Sun 等明确报告 GSE5479 的普通重用属于研究设计对照；本文新核的是其内部计数恒等式、印刷公式、图1的曲线边界、以及 Sun 公布代码的临床端点形成方式。结果按可访问网页、仓库索引和先前公开名录快照的范围解释。
