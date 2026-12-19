# 既有研究与检索记录

2026-12-19（UTC）按三个原刊 DOI、中英文题名、PMC 编号、图表编号、上游 Figshare DOI，以及 `Kaggle`、`independent`、`data leakage`、勘误、撤回、PubPeer 组合检索；所见公开可索引平台未出现对三篇本文所列数字组合的既有质疑。Crossref 对《磁共振成像》此次 404，对《生物医学工程学杂志》此次限频，对 YOLO-LS 的更新条款为空；发布者版本为正文锚点。

| 公开索引 | 数据行 | 所查精确键命中 | 快照 SHA-256 |
|---|---:|---:|---|
| [Blacklight_RNG](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 | 0 | `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d` |
| [Meta_RNG](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 418 | 0 | `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf` |
| [Meta_suppl](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 26 | 0 | `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82` |
| [Meta_authors](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/authors-with-retractions-scan/csv) | 38 | 0 | `80e96443765b56d1654ec94afa693287c2f7cbc64dd151ef7cf4e4688a5c5a31` |
| [Meta_figures](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/misc-within-paper-image-scans/csv) | 38 | 0 | `66d3046d4356ca2b0df3dfa19dfd07bf31ee9e2e52fc1fa069ece78fd39c7f11` |

以下属于已公开的背景或排误对照：

- [PyHealth 对原 SARTAJ 的开发者审核](https://pyhealth.readthedocs.io/en/latest/api/datasets/pyhealth.datasets.BrainTumorMRIDataset.html)已公开 166 个同字节复用组、64 个跨原训练／测试目录组，并说明该口径不覆盖改变编码。
- [Akter 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC13803929/)已在另一模型 SSPANet 证实 Figshare 图像划分与病例划分的泄漏及性能差异；公开作者索引也是病例折验证的对照。
- [Nickparvar 发布页](https://www.kaggle.com/datasets/masoudnickparvar/brain-tumor-mri-dataset)已披露 Figshare、SARTAJ、Br35H 的合库谱系；[近期针对其数据的去重复核](https://pmc.ncbi.nlm.nih.gov/articles/PMC13761405/)也已公开。故合库来源、数据泄漏这一一般现象，以及原始仓的 64 个已知字节冲突均非本轮的新发现。

本轮新增焦点：针对境内发表流程的源别特定负类范围、原图灰度复用与表 1 份额敏感度；境内原刊引用端的编录式交集、图 7 的支持数版本指纹与类标签位置；针对 YOLO-LS 明示外验角色的双尺度原档配准与分层下界。沿用 [Casey Handmer 的原件核查思路](https://science.caseyhandmer.com/alzheimers/)，将既有披露、发表图、源档，以及重新计算证据分开；与此前乳腺影像、OASIS 案和胶质瘤表达谱核查分开登记。
