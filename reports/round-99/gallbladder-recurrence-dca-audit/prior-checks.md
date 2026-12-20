# 既有标记、勘误与项目查重｜2026-12-20 UTC

- 检索标识：`10.3877/cma.j.issn.2095-3232.2023.02.011`、`10.3877/cma.j.issn.2095-3232.2023.02.010`、前序 `10.3760/cma.j.issn.0529-5815.2019.04.004`。目录对三条DOI、两篇2023年中英文题名或独特题名片段逐条匹配。逐项查询 DOI / 中文全题名及 `更正 / 勘误 / 撤稿 / correction / retraction / PubPeer`；可见结果对应原刊、期目录、文献库和主题报道，检索面内未发现针对这里图4参考线、图1评分或表1异常区间的既有通报。
- Blacklight与Observatory下载的是公开CSV，使用CSV记录数（省略表头），按不区分大小写核对：

| 目录 | 数据记录数 | 三条DOI的命中 | 四个题名/片段命中 | SHA-256 |
|---|---:|---|---|---|
| [Blacklight RNG](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | 500 | 0/0/0 | 0/0/0/0 | `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d` |
| [Metascience Europe PMC RNG](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 418 | 0/0/0 | 0/0/0/0 | `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf` |
| [Metascience补件筛查](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 26 | 0/0/0 | 0/0/0/0 | `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82` |

- 两条2023年 DOI 和2019年对照在Crossref作品接口均返回404；Europe PMC DOI检索分别返回0、0、1。出版者两文正式着陆页与前序PubMed书目另外核对。两个[PubPeer DOI入口（谭）](https://pubpeer.com/search?q=10.3877%2Fcma.j.issn.2095-3232.2023.02.011)、[（付）](https://pubpeer.com/search?q=10.3877%2Fcma.j.issn.2095-3232.2023.02.010)直接返回搜索页外壳，查询结果需前端获取；公开网络以 `site:pubpeer.com` 加DOI/题名的精确搜索为零，和PubPeer未列结果不是同一证据。
- [项目主分支冻结树](https://github.com/enaiq/med/tree/46dc77cd021d0003633d158130eb6b50466b0ea9dbb4fa1aa62de2fbaf7b4880)共4,600个对象条目，完整递归；三条DOI的仓库代码搜索均返回0。实读 [R35 胆囊息肉](../../round-35/gallbladder-polyp-lineage/report-zh.md)、[R36 进展胆道治疗](../../round-36/biliary-topaz-keynote-provenance/report-zh.md)、[R57 肝内胆管癌验证](../../round-57/icca-dong-validation-overlap/REPORT.md)及[补件](../../round-57/icca-serum-roc-propagation/ADDENDUM.md)、[R71 胆管癌胆汁模型](../../round-71/sttt-cca-bile-ers-validation/REPORT.md)、[R96 肝癌筛查](../../round-96/hccf-afp-threshold-audit/REPORT.md)，均属不同原件和结局。
- 既有披露正对照：付等原刊参考文献[5]已有张等四型的同主题前序，《胆囊癌诊断和治疗指南（2019版）》引用[23]直接回同一1,059人研究；本次保留为来源谱系，不作为新发现的异常。列出的索引和公开网络检索只能覆盖能访问或被索引的内容。
