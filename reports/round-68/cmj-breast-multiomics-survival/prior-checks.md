# 查重记录

核查日：2026-12-19（UTC）。主案 Wang 等 `10.1097/CM9.0000000000002625`／PMID 37027394／PMC10150865；试验 `NCT01917279`。检索模型比较、Fisher/C-index、CCA式和辅助化疗亚组标注。

| 来源与范围 | 结果 |
|---|---|
| [Blacklight 明示随机种子表](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) 500条，冻结SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d` | DOI、PMID、PMCID、精确题名各0 |
| [Metascience Observatory：Europe PMC RNG](https://metascienceobservatory.org/scaling-forensic-metascience/datasets/europepmc-rng/csv) 418条，冻结SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf` | 同上各0 |
| [Metascience Observatory：Europe PMC补件](https://metascienceobservatory.org/scaling-forensic-metascience/datasets/europepmc-supplementary-files-scan/csv) 26条，冻结SHA-256 `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82` | 同上各0 |
| [Crossref 原 DOI](https://api.crossref.org/works/10.1097/CM9.0000000000002625)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/37027394/)、[LWW正式补件](https://links.lww.com/CM9/B458) | Crossref 的更新和关系字段为空；NLM与LWW补PDF字节相同 |
| PubPeer及公开网页索引 | DOI/PMID/PMCID/题名与 correction、erratum、retraction、expression of concern、C-index、CCA 等组合，检到原刊或常规引文；PubPeer直查HTTP 403 |
| enaiq/med 主分支代码索引 | `CM9.0000000000002625`、`PMC10150865`、`NCT01917279` 各0条 |

CAMELLIA 试验的公开复用文章是来源控制，和不同乳腺癌子型的旧工作分开。上述公开名单为冻结的历史下载版本，检查覆盖以这些可核范围为限。
