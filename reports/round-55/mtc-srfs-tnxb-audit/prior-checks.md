# 新颖性检索记录

检索日期：2026-12-19（UTC）。待核对象为 10.1038/s41421-022-00479-y 的图 6d TNXB 公开时长复算、事件时长分母及表 S7 两处分型格。

| 范围 | 比对口径和观察 |
|---|---|
| [Blacklight 种子公开清单](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 冻结 500 条；六项标识全文逐字段不区分大小写匹配，0 条。SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d` |
| [Metascience Observatory 随机数筛查](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 冻结 418 条；同法 0 条。SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf` |
| [Metascience Observatory 附件筛查](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 冻结 26 条；同法 0 条。SHA-256 `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82` |
| [Crossref](https://api.crossref.org/works/10.1038/s41421-022-00479-y)／[Crossmark](https://crossmark.crossref.org/dialog/?doi=10.1038%2Fs41421-022-00479-y) | 冻结 DOI 对象的更新项字段为空，关系对象为空；发现页来源和哈希见 `sources.json`。 |
| [PubPeer DOI 搜索](https://pubpeer.com/search?q=10.1038%2Fs41421-022-00479-y) 与公开搜索索引 | PubPeer 直接页 HTTP 403。公开索引以 DOI＋TNXB＋.0036、全题名＋extrathyroidal invasion＋error，以及 DOI＋PubPeer/Blacklight＋S7 作检索，所读命中为发表论文或书目；该服务直接索引状态保留待核。 |
| 既有 med 案例 | 仓库主线完整树（树 ID `a56ea7f3145be70ee2ebc9a88636e180ba226929aa1c8a3556781bdac0a44980`，2734 条）和 GitHub 内容查询，以 DOI 后缀、PMC 号、题名及 IPX 号四项查询，0 同案。既有甲状腺治疗及结节诊断报告的书目和结局不同。 |

CSV 六项标识：`s41421-022-00479-y`、`36344509`、`PMC9640541`、全题名、`IPX0004234000`、`PRJCA008783`。查重结论限于已经可访问并实际检过的索引与版本，不代指未索引评论或审稿。
