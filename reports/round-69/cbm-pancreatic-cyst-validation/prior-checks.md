# 公开查重范围

日期 2026-12-19 UTC。匹配字段为 DOI `10.20892/j.issn.2095-3941.2022.0258`、PMID `36350006`、PMCID `PMC9630525` 和准确题名前段 `Preoperative ultrasound combined with routine blood tests`（不区分大小写）。对照 [Handmer 的阿尔茨海默病论文核查](https://science.caseyhandmer.com/alzheimers/) 的原件定位与可复查做法，本案以 Table 1 的完整 33 个效应行作证据单位。

| 公开来源 | 检索范围 | 结果 |
|---|---|---|
| [Blacklight 随机数序列档案](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 冻结 CSV 500 行，SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d` | 各匹配 0 条 |
| [Metascience Observatory Europe PMC RNG](https://metascienceobservatory.org/scaling-forensic-metascience/datasets/europepmc-rng/csv) | 冻结 CSV 418 行，SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf` | 各匹配 0 条 |
| [Metascience Observatory Europe PMC 附件筛查](https://metascienceobservatory.org/scaling-forensic-metascience/datasets/europepmc-supplementary-files-scan/csv) | 冻结 CSV 26 行，SHA-256 `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82` | 各匹配 0 条 |
| [PubPeer 网页检索](https://pubpeer.com/search?q=10.20892%2Fj.issn.2095-3941.2022.0258)与开放搜索索引 | DOI、PMID 与准确标题分别组合 PubPeer、correction、erratum、retraction、表 1、logistic、MCHC；公开索引及限域搜索 | 直查未取回网页；索引只定位本案原文及传播页，没有识别出针对这些发现的公开条目 |
| [出版社记录](https://www.sciopen.com/article/10.20892/j.issn.2095-3941.2022.0258)、[PubMed](https://pubmed.ncbi.nlm.nih.gov/36350006/)及本地固定的 PMC JATS | 对象书目及公开更新关系 | JATS 没有 related-article 元素；原记录和网页索引未定位本案正式更正 |
| [enaiq/med](https://github.com/enaiq/med)默认分支 GitHub 代码索引 | `2022.0258`、`PMC9630525` | 各 0 条；已有胰腺人群监测、导管癌和神经内分泌瘤作为不同分析对象排查 |

查重仅覆盖表列名录及公开索引。名录的零命中反映可见覆盖，不证实所有研究者、平台或期刊内部都没有注意到。对本案的原创性依据是按原刊 2×2 计数进行整表指纹复算及对照分支，而非对不可访问记录作推断。
