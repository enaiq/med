# 既有记录与原创范围

检查日期：2026-12-19 UTC。三个目标 DOI：10.11675/j.issn.0253-4304.2023.22.10（广西医学）；10.31083/FBL47692（Zou）；10.1007/s12672-026-04909-1（Dong）。

| 可下载原始索引 | 数据记录 | 三个 DOI 命中 | 实测阳性索引条目 |
|---|---:|---:|---|
| [Blacklight RNG CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 | 0 / 0 / 0 | 10.1371/journal.pone.0344573 |
| [Metascience Observatory RNG CSV](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 418 | 0 / 0 / 0 | 10.64898/2026.04.06.716785 |

读取 CSV 实体行并按小写 DOI、规范化标题和已知 PMID/PMCID 检查；相应命中均为 0。两个 CSV 摘要依次为 5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d、275752579a228a68af31119d84f7b4aa50467e2e5deb25e3150a1178a9fc9152。另检出版方网站的原页、同期期刊目录、两个英文目标的 Crossref 更新关系及公开检索。主案 Crossref 精确接口返回 404，采用[原刊 DOI 登记原页](https://gxyxzz.gxmsi.cn/web/doc/77839)与[全文](https://gxyxzz.gxmsi.cn/web/doc/download/77839)核对。Zou、Dong 的 Crossref 更新关系字段为空。

公开检索组合包括中文逐字题名、英文题名、作者+DOI、GSE50161+GSE66354+PubPeer/reanalysis/重复/overlap，以及题名+GSE11650+勘误/撤稿/correction。既有可核结果如下：

- **GEO 既有来源关系。** 样本页与原始矩阵已长期公开“reanalysis”关系。本项目的新增对象是《广西医学》图 7B 对应的训练／外部验证角色、全部 30 对原始 CEL 指纹、病例对照分母计算、及图 7C 的原刊编号追溯，而非把 GEO 的重分析登记称作新发现。
- **其他作者的同源处理。** [Blomberg 等，PLOS One](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0349101)在表 2 注记去除 GSE4290／GSE108474 之间 76 个交叠样本；这一组合不列作本地原创结果。
- 本轮有限公开检索未见对《广西医学》图 7B 的 30 对原芯片及病例对照分母、或图 7C 编号的同项公开证据。索引覆盖范围并非所有研究者、期刊回复、历史网页及未公开通信。
