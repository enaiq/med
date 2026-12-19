# 公开查重范围

查找时点：2026-12-19 UTC。键为 DOI `10.1186/s40035-026-00583-z`、规范化全题名、PMCID `PMC13679003`；定向组合检索 `TMEM9`、`p-tau181`、`Table S3/S4`、`Figure 9h`、`ChiCTR2400085313` 和更正语词。

| 资料 | 数据行 | DOI／全题名命中 | SHA-256 |
|---|---:|---:|---|
| [Blacklight 初批 RNG CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 | 0 | `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d` |
| [Metascience Observatory Europe PMC RNG 项目 CSV](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 418 | 0 | `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf` |
| [Metascience Observatory Europe PMC 附件复制项目 CSV](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 26 | 0 | `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82` |

- [Crossref 正式记录](https://api.crossref.org/works/10.1186/s40035-026-00583-z)有原文记录，关联及更新字段为空。Europe PMC 精确 DOI 返回 PMID 42897611，题名前半与勘误、撤回标题分别交查合计 0。
- [PubPeer 的 DOI 搜索](https://pubpeer.com/search?q=10.1186%2Fs40035-026-00583-z)返回客户端壳层；这次核查未据此判断实时讨论状态。已索引公开结果含原刊、引用和同号母队列，未见针对本案同一组样本数互换或图 9h 计数的先前报告。
- 仓库已读本刊两件邻近档：[R82 Tagai](../../round-82/tagai-ptau181-pet/report-zh.md)是日本验证库的血浆 p-tau181／PET 阈值及交叉图，原 DOI 为 10.1186/s40035-024-00439-4；[R91 AQP4](../../round-91/aqp4-perugia-roc-legend/REPORT.md)是 Perugia／Turin 的脑脊液 AQP4 图例，原 DOI 为 10.1186/s40035-024-00451-8。两者的模型、病例来源与本案不同。检查默认分支递归树及用本 DOI、主题名和 TMEM9 字段的仓库检索。

查重仅覆盖已索引页面、可访问目录和已读快照。
