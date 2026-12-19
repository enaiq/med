# 先例、勘误与排误

2026-12-19 UTC。核查结果的对象是白文表 2 和图 11 的数字／轴口径，及 Sarker 文的完整七类分区与外验最小交集。

- [Blacklight RNG CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv)（500 行）、[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings) 的 RNG／补充数据／作者／图像（418／26／38／38 行），以目标 DOI、SFTNet-R34、LGGC-Net、作者和正式题名做逐字检索，命中均为 0。见 [脚本](verify-prior.py)与[快照](prior-results.json)；域名、请求状态、文件 SHA-256 在输出。
- 以两篇 DOI、正式题名和作者及 `PubPeer/correction/erratum/勘误/Blacklight` 搜索，另查 `"48724-8" HAM10000 ISIC 2019 correction duplicate overlap`，未见对应两个下游结果的已发表复算或勘误。Crossref 返回白文 DOI 的 404；[期刊原登载](https://castjournals.cast.org.cn/joweb/wxdtxjs/CN/10.3969/j.issn.1003-3114.2025.05.012)与[CNKI 题录](https://wxdt.cbpt.cnki.net/portal/journal/portal/client/paper/a1490b1c70305e49ab1d4b697b9013cd)相符，原刊直接链接用于定位。Sarker 的更新与关联列表在本次 Crossref 响应为空。
- [Abhishek 等（2025）](https://www.nature.com/articles/s41597-025-04382-5)已报告原 DermaMNIST 分区的病灶交叠、诊断差异及折分修正。本文将其原始公开名单和修正名单用作阳性／阴性对照；同边际构造、非图像规则及白文相应图表的条件界是本轮独立量算。
- [ISIC 2019 原赛对照](https://pmc.ncbi.nlm.nih.gov/articles/PMC9295694/)已公开说明训练数据含 HAM10000；[后续去重设计](https://link.springer.com/article/10.1186/s40537-026-01613-3)公开分离了 10,015 共享图像。此处 Sarker 具体论文的表格下界另算，未把公共母子关系当作新发现。
- 第 3 轮审校的生物医学工程学杂志 FSC-Net 图 6 是另一论文（10.7507/1001-5515.202604067），未纳作本轮的新证据。以上是有限索引核查，并非全球优先权的断言。
