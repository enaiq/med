# 查重范围：2026-12-19 UTC

目标正式 DOI：`10.13201/j.issn.1001-1420.2026.04.011`、`10.13201/j.issn.1001-1420.2022.02.009`。用这两个精确标识及两篇中英文完整题名搜索。公开稿图表具体检索包括 `86.55 87.12`、`0.847 0.805 0.839`、`Corrected pAUC 84.7 79.0`、`更正`、`erratum`、`PubPeer`，并对主要图的通用 pROC 源示例作了区分。

| 入口 | 核查范围 |
|---|---|
| [Blacklight RNG](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 数据行，两个 DOI 和四个中英文题名各 0；SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`。 |
| [Metascience Observatory RNG](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) 与[附件项目](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 分别 418、26 数据行，两个 DOI 与四题名各 0；SHA-256 分别 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`、`c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82`。 |
| [范等期刊记录](https://lcmw.whuhzzs.com/article/doi/10.13201/j.issn.1001-1420.2026.04.011)、[田等期刊记录](https://lcmw.whuhzzs.com/article/doi/10.13201/j.issn.1001-1420.2022.02.009)及公开索引 | 返回两篇原始刊文及相关预测研究；精确 DOI、题名、报告阈值/分段面积同语更正检索，本次索引结果中未见这两篇已标上述同图或似然证据。PubPeer 外部查询在当时直连超时，只把公开索引返回列入本次查重。 |
| [enaiq/med](https://github.com/enaiq/med) | 主分支代码精确查两 DOI 尾段、两 PDF 刊号编号及两篇中文题名，均 0。当时主树 `5982db117703e2b6f4e05a45a406586170518c0465ceb009ac817278b888a724`，4,214 个对象，未截断。直接读到 R22 的国内 398 人化疗研究 DOI .2023.04.009、POUT 随机及其引用；R79 的 199 人研究 .2021.05.005、表达和组织图报告。它们是其他出版物、结局和原证，保留作去重。 |

范围只覆盖公开结果。pROC 术语和同病种不是图片或病例同源证据；本报告结论来自上述两篇原始出版物。
