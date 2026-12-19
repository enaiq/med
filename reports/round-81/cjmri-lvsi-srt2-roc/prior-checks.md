# 公开线索与更正核对

检索日期：2026-12-19（UTC）。核查对象为 10.12015/issn.1674-8034.2025.10.013 的图 4B/表 2 配对、表 2 率值分母和表 1 验证集 CA125。

| 公共表面 | 判据/范围 | 结果 |
|---|---|---|
| [Blacklight RNG 公开清单](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) | DOI 后缀、完整 DOI、题名 | 500 条，0 命中 |
| [Metascience Observatory 欧洲 PMC RNG](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) | 同上 | 418 条快照，0 命中 |
| [Metascience Observatory 附件数值复制](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) | 同上 | 26 条快照，0 命中 |
| [PubPeer：DOI 检索](https://pubpeer.com/search?q=10.12015%2Fissn.1674-8034.2025.10.013) | 公开检索页和普通网络索引 | 公共响应未提供对应线程；动态页面另有覆盖限制 |
| [Europe PMC：DOI 检索](https://europepmc.org/search?query=DOI%3A10.12015%2Fissn.1674-8034.2025.10.013) | 精确 DOI | 检索 API 返回 0 条 |
| [期刊原页](https://www.med-sci.cn/cgzcx/articlexml.asp?doi=10.12015%2Fissn.1674-8034.2025.10.013&html=)、公开网络检索 | DOI、易芹芹、子宫内膜癌 超分辨率、CA125/LVSI、图 4B、勘误/更正/erratum 等组配 | 索引返回原文；检索范围内没有对应数据问题的既有公开评论或更正 |
| [med](https://github.com/enaiq/med) | DOI 后缀、院方论文的短题名、不同字符形式的题名 | GitHub 当前可检索内容 0 项 |

逐个 CSV 以原始字节固定：Blacklight `5b4047ad63c903051d7467da4588004873b3ce424a8be634a8fa9a114dc52c7d`；Observatory RNG `5e5c6913b370ecb1084d745f7295d2fbf336f6e9e1b0430131ed634482651fcf`；Observatory 附件 `c562788cafa327241f9f5959a6e6a288ba9a3f0e7b158d3236e57f9aae84fb82`。可复查时对 CSV 各字段按小写字面检索 DOI 或题名。主题相近但 DOI 不同的报告作排除对照。所列公开筛查各有语料、版本和检测目标；0 命中仅陈述这些可查范围，不能覆盖未公开或未索引线索，也不等于检测过本稿的随机数。
