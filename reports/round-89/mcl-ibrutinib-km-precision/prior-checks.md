# 查重范围（2026-12-19 UTC）

目标：`10.1002/cac2.12150`、`PMC7968880`、`33626235`，以及完整题名 *Real-world outcomes of ibrutinib therapy in Korean patients with relapsed or refractory mantle cell lymphoma: a multicenter, retrospective analysis*。结合 `48.2 / 79.1 / 79.5`、`26.7 / 22.5 / 31.1`、`Supplementary Figure S1`、`Greenwood`、`correction` 和 `erratum` 查与本病例图表相关的历史核查。

| 检索入口 | 结果 |
|---|---|
| [Blacklight RNG 公开 CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 数据行，精确 DOI 或标准化题名命中 0；SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`。 |
| [Metascience Observatory RNG](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) 与[附件项目](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 分别 418 与 26 数据行，目标各 0；SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`、`c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82`。 |
| [Crossref](https://api.crossref.org/works/10.1002/cac2.12150) 与 [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&query=DOI%3A10.1002%2Fcac2.12150) | Crossref 关系字段空、无 update-to 与 updated-by 条目。Europe PMC 精确 DOI 1 条；题名主词组与 correction/erratum 联合为 0。 |
| [PubPeer](https://pubpeer.com/search?q=10.1002%2Fcac2.12150) 与公开索引 | PubPeer HTTP 入口为客户端框架。关键词搜索返回原研究及其它 Ibrutinib/MCL 来源，在检索结果中未见同一研究的这两项点时区间推断及图 S1B 台阶证据。 |
| [enaiq/med](https://github.com/enaiq/med) | 精确主分支代码查询 `cac2.12150`、`PMC7968880`、`33626235`、`Jun Ho Yi` 和短题名各 0。普通 DLBCL 和其他 BTK 队列是疾病或数据来源对照。 |

公开索引只能界定检索范围；此记录不用于推断研究方法或个人意图。外部 Rule 等原研究（370 人）的 PFS、DoR 和 OS 用于比较来源而非本系列确定结果。
