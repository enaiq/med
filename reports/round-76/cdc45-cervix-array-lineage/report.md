# 宫颈癌表达芯片：CDC45 发现/验证共享19份活检，双平台合并中的重复列

1. 牡丹江医科大学团队 He 等（PeerJ, 2021）将 **GSE39001 的43癌/12对照**用于 CDC45 发现，将 **GSE52903 的55癌/17对照**用作验证。两个实际名单按原档标本键复得 **19份同编号癌活检**；它们占验证癌样本 **19/55＝34.55%**，在发现与验证两端是 **GPL201／GPL6244 两平台读数**。固定原档 CDC45 探针 `8071212`、固定高表达提示癌，全验证 55/17 的 AUC **0.97005**，排这19份后 36/17 的 AUC **0.96242**，下降 **0.00764**。[He 原刊材料方法与补图 S2][he]；[GEO GSE39001][g39]；[GEO GSE52903][g52]；[复算][out]。
2. GSE39001 同一 accession 的 **GPL6244** 分支另有 **19癌＋5对照**，全部在 GSE52903 的 GPL6244 分支找到对应；**24/24 对解压后 CEL 字节摘要相同**。三方重合部分的 **20/20** 对也可追到 GSE29570 的相同原始 CEL。统计 68 个公开 CEL 对象，只保留比较总数。[三源档][g39]、[g52][g52]、[g29][g29]；[CEL 流式核查][raw]。
3. 山东大学团队 Hao 等（Frontiers in Genetics, 2023）§2.1 将 GSE39001 两平台与 GSE52903 合并以扩大样本量，用于差异表达、预后及机制分析。表1所列三批的 **151 列** 对应 **108 个不同组织编号**：19份癌活检各进入三次，5份对照各进入两次，合计 **43 列超出每编号一列**。以上为按三张公开来源表重算的合并入口；计数单位为组织编号。[Hao 原刊 §2.1、表1、图2][hao]；[复算][out]。

## 可重复核对

| 原档及技术层 | 列数 | 癌/对照 | 本轮用途 |
| --- | ---: | ---: | --- |
| GSE39001 / GPL201 | 55 | 43 / 12 | He 明示的发现样本 |
| GSE39001 / GPL6244 | 24 | 19 / 5 | 原始文件的同平台一致性检查；Hao 合并入口 |
| GSE52903 / GPL6244 | 72 | 55 / 17 | He 验证；Hao 合并入口 |
| GSE29570 / GPL6244 | 62 | 45 / 17 | GSE52903 系列 `Description` 显式回指的上游 |

- He DOI `10.7717/peerj.12114`；正文发现用 GSE63514、GSE67522、GSE39001，验证另用 GSE52903。GSE39001 的 43＋12 与 GPL201 完全相合；该组的 CDC45 从 [GPL201 注释][p201] 指到 `204126_s_at`，上调方向和原稿一致（AUC 0.97481，癌减对照均值 1.32004）。验证平台从 [GPL6244 注释][p6244] 指到 `8071212`；直接秩 AUC 由 `907/(55×17)` 改为 `589/(36×17)`。额外敏感性把 GSE39001 另一技术分支的5个对照也去掉，AUC **0.96991**（36癌/12对照）。He 正文另报补图模型/处理的 AUC 0.9；本包的表达排序对照保留为自己的计算，不代替原图。
- 样本名取尾部的原组织号，跨芯片的癌号仅去末尾 `ST` 技术后缀，再核对组织分类。前三批共用组织号的 GEO 登录号彼此不同。GSE52903 “re-analysis of” 的 59 条明示回链在 GSE29570 中 **59/59** 以原标本号闭合；24 对原 CEL 实测中 20 份还有上游 CEL 完全相同。独立计数输出区分登录号、组织号、技术测量，避免把不同平台的数值等同。
- Hao DOI `10.3389/fgene.2023.1142938`。其方法作批次校正、合并两系列，并分开将 GSE44001 描述为 DFS。151 是表1三行之和，108 是进入前按标本键去重所得，实际生存分析可再受结局完整性影响。
- 离线 `python3 verify-audit.py --source-dir <原矩阵目录> | cmp - audit-results.json`；默认联网冷取四矩阵并检 SHA。另以 `python3 verify-audit.py --cel | cmp - raw-cel-results.json` 冷取公开 CEL，在内存解压并比较 SHA-256 与字节长度，不保存图像、表达原件或个人键。`sha256sum -c SHA256SUMS` 核验本包。

## 解释边界与在先工作

[GSE52903 官方来源][g52]已写明59份来自 GSE29570；[2017年 Oncotarget 论文][known]已公开因重叠排除 GSE39001 与 GSE29570。已知的母档关系不作为本轮新发现；本轮核对到 He 具体选择的跨平台名单、Hao 具体合并结构、同平台 CEL 字节，以及去除共享标本后固定方向的 AUC。跨平台重测可以用于技术一致性；当验证目标是新组织的诊断泛化，按标本编号隔离具不同含义。组织键计数也不是精确受试者数，尤其因 GSE39001 的正常内外宫颈组织层。独立数据分析仍显示 CDC45 能区分该平台的病例/对照；此处不将小幅 AUC 变化解释为结论翻转或已知动机。2026-12-19 UTC 精确 DOI/题名、勘误、[PubPeer][pubpeer]、Blacklight、Metascience、med 默认分支和在先引用检索未见同一下游及这套复算，范围限已索引公开材料。

[g39]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39001
[g52]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52903
[g29]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE29570
[he]: https://pmc.ncbi.nlm.nih.gov/articles/PMC8420875/
[hao]: https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2023.1142938/full
[p201]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL201
[p6244]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244
[known]: https://www.oncotarget.com/article/22689/text/
[pubpeer]: https://pubpeer.com/search?q=10.7717%2Fpeerj.12114
[raw]: ./raw-cel-results.json
[out]: ./audit-results.json
