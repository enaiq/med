# 公开查重与版本边界

检索日为 2026-12-19（UTC）；主对象为 Tagai 等 DOI 10.1186/s40035-024-00439-4，源阈值为 Endo 等 DOI 10.1002/mds.29173。检索词为精确 DOI、PMID 39238067、题名前缀、mid-p-tau181、关键数字和 correction/erratum/PubPeer 组合。

| 来源 | 对应记录 |
|---|---|
| [Blacklight RNG 公开清单](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 行，两个 DOI 与题名前缀 0 命中。快照 SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`。 |
| [Metascience Observatory 欧洲 PMC RNG](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 418 行，0 命中。SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`。 |
| [Metascience Observatory 附表复制](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 26 行，0 命中。SHA-256 `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82`。 |
| [Tagai 的 PubPeer 查询](https://pubpeer.com/search?q=10.1186%2Fs40035-024-00439-4)／[Endo 的查询](https://pubpeer.com/search?q=10.1002%2Fmds.29173) | 两个公开检索响应未提供文章评论线程；公共网页与索引有覆盖限制。 |
| [Tagai Crossref](https://api.crossref.org/works/10.1186/s40035-024-00439-4)、[Endo Crossref](https://api.crossref.org/works/10.1002/mds.29173)、[Europe PMC Tagai 记录](https://europepmc.org/articles/PMC11375937) | Crossref 两个记录均未列相关更新关系；Europe PMC 题名限定更正查询为 0。 |
| [本库](https://github.com/enaiq/med) | 默认分支可检索索引按精确 DOI 后缀、PMID、作者与检测名为 0 命中。 |

Endo 正文使用 Wiley 公刊和 [PMC Entrez 官方 XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=9805085) 双核。Endo 的补件直接公开链接在本次核对中未成功交付附件，主报告对其只认定正式正文 Test 2 的明示映射。目录范围内没有见到已公开逐项指出本案的图表分母、AUC 及阈值映射的先前发现；站点覆盖、索引范围、数据传播与修订时点均有边界。
