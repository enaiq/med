# 先例与勘误检索

2026-12-19 UTC。对象为三个具体下游结果：伯文表 2/3 及 DOI 路由、Zhang 等所链接 DDTI 演示发布件的来源与分区、Zheng 等的 TG3K-DDTI 真值分母。

- [Blacklight RNG 公开表](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv)（500 行）及 [Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings) 的 RNG、补充数据、作者和图像四张公开表（418／26／38／38 行），对目标 DOI、刊名稿题、队名和源键逐字检索均为 0。脚本与请求日期的指纹见 [prior-results.json](prior-results.json)，用 `python verify-prior.py` 重取。
- 用目标 DOI 加 `PubPeer`、`Blacklight`、`correction`、`erratum`／`勘误`；用 `"TG3K-DDTI" "4222" "637"` 和 `"0358892" "DDTI" "637"`、伯文原标题配 `置信区间` 检索。结果包括出版稿、挑战资料和源作者公开说明；未见上述具体复算或正式勘误。[PubPeer 题录查询](https://pubpeer.com/search?q=10.1371%2Fjournal.pone.0358892)与网络索引覆盖有限。Crossref/Datacite 有 429/503 次数，在输出原样保留；Zheng 的 Crossref 成功响应中更新和关系为空。
- DDTI 的哥伦比亚来源由 [Pedraza 原始论文](https://doi.org/10.1117/12.2073532)和 [参赛队演示 ZIP 的声明](https://github.com/WAMAWAMA/TNSCUI2020-Seg-Rank1st)早已公开；Gong 原作者也明确区分 [整腺和结节掩膜](https://www.sciencedirect.com/science/article/pii/S0010482522010976)。它们是正对照。此次新核验限于具体引用入口的字节同一性、另镜像、父病例匹配和掩膜重叠、分区量化，以及同一临床原表的复算。
- 既有 R17 是甲状腺表达谱，R30 是人群/C-TIRADS 临床指南判阈；此处的临床原表、公开影像字节和真值单位另有证据链。
