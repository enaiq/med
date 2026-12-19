# 公开查重

核查日 2026-12-19 UTC。对象 `10.1038/s41392-020-00221-8`、PMID `32883946`、PMCID `PMC7471268`、精确题名前缀、`GSE45670`。另查同队列的对照论文 `10.1002/ctm2.156`。公开队列既被多个后续模型明确使用；本案聚焦该文章图 2 的原阈值及补表 S3 的实际编号。

| 名录 | 范围和结果 |
|---|---|
| [Blacklight RNG](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 冻结 CSV 500 行，SHA-256 `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`；六项各 0 |
| [Metascience Observatory Europe PMC RNG](https://metascienceobservatory.org/scaling-forensic-metascience/datasets/europepmc-rng/csv) | 冻结 CSV 418 行，SHA-256 `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`；六项各 0 |
| [Metascience Observatory 附件扫描](https://metascienceobservatory.org/scaling-forensic-metascience/datasets/europepmc-supplementary-files-scan/csv) | 冻结 CSV 26 行，SHA-256 `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82`；六项各 0 |
| 公开索引与 [PubPeer](https://pubpeer.com/search?q=10.1038%2Fs41392-020-00221-8) | DOI、标题、0.883、2675、2695 组合 correction、erratum、retraction、PubPeer；直接 PubPeer 搜索未取回可读网页，索引没有定位这些审计项的先前核查 |
| [enaiq/med](https://github.com/enaiq/med) | `020-00221-8`、`GSE45670` 精确代码索引各 0；排开既做的食管单细胞、免疫治疗结局、手术阈值 |

查重仅覆盖列出的快照、索引与时间。同期文章的相同分组作为可见复用对照，不作为先前核查本案具体结果的证据。
