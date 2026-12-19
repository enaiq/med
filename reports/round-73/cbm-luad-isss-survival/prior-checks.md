# 既有记录与原创性核查

核查对象：Huang 等，*Cancer Biology & Medicine*，DOI `10.20892/j.issn.2095-3941.2020.0648`，PMID `33710816`，PMCID `PMC8185867`。核查日：2026-12-19 UTC。工作流沿用“原刊定位 → 汇总数重建 → 阴/阳性对照 → 明确适用条件”；参照 [Casey Handmer 的公开原证定位页](https://science.caseyhandmer.com/alzheimers/)，本案计算为独立的评分和 ROC 复算。

| 公开查重资料 | 快照行数 | DOI 后缀、PMID、PMCID、题名片段各自命中 | SHA-256 |
|---|---:|---|---|
| [Blacklight 原始 CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 | 0、0、0、0 | `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d` |
| [Metascience Observatory 列表：RNG](https://metascienceobservatory.org/scaling-forensic-metascience/findings) | 418 | 0、0、0、0 | `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf` |
| [Metascience Observatory 列表：补表筛查](https://metascienceobservatory.org/scaling-forensic-metascience/findings) | 26 | 0、0、0、0 | `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82` |

逐行连接所有 CSV 字段并转小写，对 `2020.0648`、`33710816`、`pmc8185867`、`immune-serum scoring system` 分别做包含判断；行数指冻结快照，在线目录可更新。当前 `enaiq/med` 默认分支代码检索的 DOI 后缀、PMCID、题名片段均为 0；既有肺癌 Director's Challenge、小细胞肺癌蛋白组等为不同稿件和验证对象。

- [原刊页](https://www.sciopen.com/article/10.20892/j.issn.2095-3941.2020.0648)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/33710816/)、[Crossref DOI](https://api.crossref.org/works/10.20892/j.issn.2095-3941.2020.0648)及 [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID%3A33710816&format=json&resultType=core)中，原刊检索页对应正常期刊原文；PubMed 无 CommentsCorrections，Crossref 返回 relation 空、更新字段缺失，Europe PMC 没有关联的 commentCorrectionList。原刊页、PubMed API、Crossref API 使用的公开索引版本可能之后改变。
- 人工检索 exact DOI/PMID/题名分别配 `correction`、`retraction`、`PubPeer`、`Figure 6 stage IV 50`、`I-SSS 65 100`、`ROC 0.861 0.827`。公开索引返回原刊、转引及相邻文章；在所见结果中未出现对本案评分阈值、ROC 重建或概率尺的同一发现。[PubPeer DOI 查询页](https://pubpeer.com/search?q=10.20892%2Fj.issn.2095-3941.2020.0648)返回 challengeRequired，未以空页面推断站内无讨论，另以 `site:pubpeer.com` 精确检索。
- 查重结果受上述快照和可见索引限度约束。发布内容只报道可独立复算的已刊数值、图尺和定义，不把零命中写成对所有公开或私下讨论的保证。
