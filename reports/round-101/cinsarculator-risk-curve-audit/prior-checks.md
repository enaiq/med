# 已有证据核查

核查日 2026-12-20（UTC）。本案仅针对 Crombé 等在 *Cancer Communications* 的 DOI `10.1002/cac2.12268`、PMCID `PMC9198343`、题名与模型 `CINSARCULATOR`。待校核对象是该稿补图 S2 的图色、图1的图注、附表 S2/S3 的事件信息与正文中的检验对象。

| 来源 | 核法和结果 |
|---|---|
| [Blacklight 公开 RNG CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | CSV 标准解析 501 行含表头；SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`；主 DOI、PMCID、模型名及题名（归一化连字符）均为0。 |
| [Metascience RNG CSV](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | CSV 419 行含表头；SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`；同四项均为0。 |
| [Metascience 补件 CSV](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | CSV 27 行含表头；SHA-256 `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82`；同四项均为0。 |
| [正式原刊](https://onlinelibrary.wiley.com/doi/full/10.1002/cac2.12268)、[NLM](https://pubmed.ncbi.nlm.nih.gov/35132812/)、公开索引 | 用主 DOI/题名/模型名配合 correction、erratum、retraction、comment 和限定 `site:pubpeer.com` 搜索，所见匹配指向主要报告、学科转引和原出版页；公开结果中无对应本案四类具体问题的记录。 |
| `enaiq/med` | 冻结起点 `f3ef290e7f7fc1a27e0360e9830d4fe42cc2708513a17d83ec3a1e0b8d0869be`；完整递归路径索引 4,691 条。用 DOI、PMCID、作者 Crombé 和 CINSARCULATOR 检索主分支，四项均为0；另核同主题 R91 的原文与附案。 |

[R91](../../round-91/sts-cinsarc-provenance/report-zh.md) 审计的是国内 *Precision Clinical Medicine* `10.1093/pcmedi/pbaf027` 及另两项下游，包含多个 GEO 之间公开标识的重分析、跨技术配对、转移终点与图中风险集；[R91 复跑附录](../../round-91/sts-cinsarc-risk-replay/addendum-zh.md) 针对相应下游风险模型。此处共用上游 CINSARC 概念以及原始 Chibon/Lesluyes 文献作来源控制；本案的 227 人组合分析及其图版/表格为另一篇。期刊发布的作者 DOCX 经结构核对为六个汇总表和两幅研究附图。以上零命中限于公开检索与所列快照，无法证明全部讨论的先后。
