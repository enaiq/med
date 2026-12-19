# 既有记录与查重

对象：Wang 等，DOI 10.4103/0366-6999.183419、PMID 27270538、PMCID PMC4910366；2026-12-19 UTC 检查。参考 [Casey Handmer 的公开原证汇集](https://science.caseyhandmer.com/alzheimers/) 的原刊、图号、数值对应与备择口径留档；本案为独立分档、像素和汇总数学复算。

| 库及公开入口 | 冻结快照数据行 | DOI 后缀、PMID、PMCID、题名前缀各自命中 | 快照 SHA-256 |
|---|---:|---|---|
| [Blacklight RNG CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 | 0、0、0、0 | 5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d |
| [Metascience Observatory：RNG 发现](https://metascienceobservatory.org/scaling-forensic-metascience/findings) | 418 | 0、0、0、0 | 5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf |
| [Metascience Observatory：补表筛查](https://metascienceobservatory.org/scaling-forensic-metascience/findings) | 26 | 0、0、0、0 | c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82 |

对每份 CSV 的各行连接字段并转小写，分别检查 `183419`、`27270538`、`pmc4910366`、`evaluation of the prostate imaging reporting` 是否出现。enaiq/med 默认分支检索前三个键返回 0；此前前列腺 MRI 的 PROSTATEx、尿液 PCaseek 与本案 DOI 和临床数据单位不同。

- exact DOI、PMID、PMCID、题名分别配 `correction`、`erratum`、`retraction`、`PubPeer`、`Figure 4 grouped sum ROC`，并筛 `0.749` 与 `0.765`。可见索引回收原文、其他 PI-RADS 研究及参考转引，如 [2019 系统综述参考文献 23](https://pmc.ncbi.nlm.nih.gov/articles/PMC6929472/#CR23)，未见针对同一图与表分档的公开复算。
- [PubMed 正式记录](https://pubmed.ncbi.nlm.nih.gov/27270538/)、[NLM 原件](https://pmc.ncbi.nlm.nih.gov/articles/PMC4910366/)和出版 DOI 主要指向 2016 文章；公开搜索未检出针对该 DOI 的更正或撤回记录。[PubPeer 原 DOI 查询](https://pubpeer.com/search?q=10.4103%2F0366-6999.183419)、Crossref 和 Europe PMC 的直接请求在本轮环境超时，补用公开索引；超时不是站内零命中。
- 本次为以上查询和快照范围内的原创性核验，不是对全部平台、未公开讨论或未来记录的穷尽。
