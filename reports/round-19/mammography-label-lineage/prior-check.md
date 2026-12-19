# 既有研究与检索记录

2026-12-19（UTC）查询了孙文 DOI、中英文全题、`202407001`、CBIS-DDSM 及其源论文 DOI，另查“227”“1365”“1592”与 `BI-RADS`、`pathology`、PubPeer、勘误和撤回的组合。所查出版者公开目录、期刊版、SciOpen 和可索引 PubPeer 结果中，未见对上述论文两个预训练库标签总数以及其与原档关系的既有报告。Crossref 对孙文 DOI 本次返回 404，以期刊稳定 PDF／期次目录定位。

| 公开索引 | 数据行 | 精确键命中 | 本次摘要 SHA-256 |
|---|---:|---:|---|
| [Blacklight_RNG](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 | 0 | `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d` |
| [Meta_RNG](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 418 | 0 | `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf` |
| [Meta_suppl](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 26 | 0 | `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82` |
| [Meta_authors](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/authors-with-retractions-scan/csv) | 38 | 0 | `80e96443765b56d1654ec94afa693287c2f7cbc64dd151ef7cf4e4688a5c5a31` |
| [Meta_figures](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/misc-within-paper-image-scans/csv) | 38 | 0 | `66d3046d4356ca2b0df3dfa19dfd07bf31ee9e2e52fc1fa069ece78fd39c7f11` |

已发表的不同问题：[Elmegari 等的划分核查](https://jjcit.org/paper/305/BREAST-LESION-CLASSIFICATION-LEAKAGE-FREE-PATCH-BASED-TRANSFER-LEARNING-WITH-CROSS--DATASET-EVALUATION-ON-CBIS-DDSM-MIAS-AND-INBREAST)和 [Toufah 等预印本](https://arxiv.org/abs/2611.32899)讨论 CBIS-DDSM 的随机图像划分、两病灶类型合并后的供者交叠与图像几何捷径。源脚本对已知的合并官方划分复得 31 个交叠供者，单独肿块或钙化官方训练／测试划分分别为零；这一既有事实保留为排误控制。孙文采用自定义 7∶3 时的实际交叠人数由其划分清单确定。本报告新增的是孙文 227／1,365 与全片 BI-RADS 阈值的精确对应、与同片病理标签的 670 张差异、MIAS 原档真值和论文表 1 的可分解比较。

核查采用 [Casey Handmer 的证据链思路](https://science.caseyhandmer.com/alzheimers/)，将发表文本、发布原档、可重跑计算及既有披露分开检查。索引覆盖及可见性限制仅适用于本次查询。
