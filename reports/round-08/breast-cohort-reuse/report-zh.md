# 乳腺癌预后证据核查：同一 Uppsala 芯片与同一 Ma 队列的重复计权

## 核查结果

1. **QPRT 图 2E 的两行属于同一批 60 人。** GSE1378 与 GSE1379 分别测量显微切割肿瘤细胞和整块组织；60 个病例编号、复发状态及随访时长逐一相同，均为 28 个复发事件。两行在原荟萃分析合计权重 **17.9%**。逐行复算得 **HR 1.1875，P=.00941**；每次保留其中一种取材，得 **HR 1.1470–1.1516，P=.02947–.03118**；将这一患者组整体留出，得 **HR 1.1093，P=.07489**。[原文图 2E](https://www.nature.com/articles/s41598-023-42566-4/figures/2)
2. **QPRT 图 2F 同时给两份 Uppsala 资料分配了 25.8% 的权重。** GSE3494 与 GSE4922 的 GPL96 矩阵有 **247 对同病例列**，每对 22,283 个探针值完全一致，共 **5,503,901** 个相同数值。按正式公开随访表，GSE3494 的 **236 条乳腺癌特异性生存（DSS）**记录与 GSE4922 的 **249 条无病生存（DFS）**记录共享 **232 人**。图 2F 将两行收入 DFS；GSE3494 的源 DSS 模型复得 log(HR) **.25381**、SE **.11808**，对应刊图 **.25 / .118016**。[原文图 2F](https://www.nature.com/articles/s41598-023-42566-4/figures/2)
3. **《Translational Cancer Research》的 CDK7 表 1 和图 4D/E 有 232 名共同患者。** 文中四个队列标签中的两组为上述 **236 和 249**，合计 485 条随访记录、**253 个来源病例**。用原探针复得两组连续表达 HR **2.4620** 和 **1.8649**，对应刊表 **2.46** 和 **1.86**。[原文表 1、图 4](https://tcr.amegroups.org/article/view/48770/html)
4. **中山大学 2017 年免疫预后模型汇总把 C 指数的结果描述为来自多个独立数据集。** 表 2 宣布十组 **2,449** 例，数学上是十个登记样本量的行数之和，其中两行列出完整 GSE3494-GPL96 251、GSE4922-GPL96 289。按已逐值确认的 247 对，列出的源矩阵对应**至多 2,202 个不同病例**。[原文摘要、表 2 和图 2 说明](https://www.dovepress.com/prognostic-immune-related-gene-models-for-breast-cancer-a-pooled-analy-peer-reviewed-fulltext-article-OTT)
5. **QPRT 总生存的同一结果有两个 P 值。** Results 对应图 2A 的句子写 **.01**；原图的 log-rank 标注为 **.001**，两处 HR 为 **1.38**、95% CI **1.14–1.67**。[Results](https://www.nature.com/articles/s41598-023-42566-4)、[图 2A](https://www.nature.com/articles/s41598-023-42566-4/figures/2)

## 原件和患者身份

- **Miller / Ivshina，Uppsala。** [GSE3494 原登记与临床表](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3494) 给出 1987–1989 年 Uppsala 人群来源、病例 `INDEX (ID)` 与 DSS；[GSE4922 原登记](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4922) 的[正式临床附件](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE4nnn/GSE4922/suppl/GSE4922_Clinical_file_for_both_Uppsala_Singapore_Samples.txt) 分列 Uppsala 和 Singapore，标注 Uppsala 的 DFS 事件为局部、区域或远处复发，或乳腺癌死亡。[Miller 2005](https://pubmed.ncbi.nlm.nih.gov/16141321/) 和 [Ivshina 2006](https://pubmed.ncbi.nlm.nih.gov/17079448/) 分别使用这套材料研究 p53 与分级。
- 两份 GPL96 矩阵标题分别为 `X100B08 (HG-U133A)` 与 `A X100B08` 一类格式。规范化公开病例键后，247 对的年龄、分级、ER、淋巴结、肿瘤大小及 p53 状态都一致。所有匹配的 GSM 号都是独立登记号。按键排序取首、中、末三对，直接从 NCBI 下载六份完整 CEL 文件；每对在 gzip 解压后逐字节相同。例：`GSM79114 ↔ GSM110625`，解压后各 **12,271,247** 字节，共同 SHA-256 为 `1c358d48bd177e9d3f1eb2b4083b082bf32dc7650b61879b29c82b0445be3092`。
- 源表按时长数值非负且事件为 0/1 选取，含零时长。DSS 有 236 人、55 个事件；DFS 有 249 人、89 个事件。交集 232 人，DSS 独有 4 人，DFS 独有 17 人。正式 PrognoScan 文档也分别列出这两个 Uppsala 登记的 236 和 249 口径。[PrognoScan 原论文表 1](https://doi.org/10.1186/1755-8794-2-18)
- **Ma 2004。** [GSE1378](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1378) 和 [GSE1379](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1379) 指向[同一原研究](https://pubmed.ncbi.nlm.nih.gov/15193263/)。两个登记的病例号如 `25`（GSM22365 / GSM22449），病例号对应的完整临床字段逐项相同，矩阵则来自两种组织制备。用 [GPL1223](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL1223) 的 QPRT 探针 `6917` 与源复发随访做单变量 Cox，分别得 **.49179 / .15023** 与 **.53518 / .15103**（log HR / SE），对应原图 **.49 / .150410**、**.54 / .151503**。
- **辨别对照。** QPRT 图 2E 两行均标 GSE2990；其[原始临床附件](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE2nnn/GSE2990/suppl/GSE2990_suppl_info.txt) 可拆出病例号互斥的 KJ125（有效 RFS 125 人）与 KJX64（62 人）。源数据复得 log HR **+.14267 / −.18729**，分别对应原图 **+.14 / −.19**。两行的共同登记号在这里指向两个不同临床子组。

## 图 2E/F 的数值复算

按官方高清图逐行抄录 log HR 和 SE。使用逆方差 DerSimonian–Laird 随机效应与常规正态区间；Q 核对到原图精度：图 2E **25.36**、图 2F **23.06**。只更改所列行，沿用其余发表数值。

| 面板与保留方式 | 合并 HR | 95% CI | 双侧 P |
|---|---:|---:|---:|
| 2E 原图 11 行 | 1.1875 | 1.0430–1.3519 | .00941 |
| 2E 保留 GSE1379（整块组织） | 1.1516 | 1.0128–1.3093 | .03118 |
| 2E 保留 GSE1378（显微切割） | 1.1469 | 1.0138–1.2976 | .02947 |
| 2E 整组留出 | 1.1093 | .9896–1.2434 | .07489 |
| 2F 原图 12 行 | 1.2190 | 1.0675–1.3921 | .00345 |
| 2F 保留源 DFS 的 GSE4922 | 1.2142 | 1.0453–1.4103 | .01109 |
| 2F 保留源 DSS 的 GSE3494 | 1.2263 | 1.0492–1.4334 | .01035 |
| 2F 整组留出 | 1.2231 | 1.0219–1.4638 | .02805 |

在 2E 每个系列只保留一臂后，采用同一 DL 异质性估计与 Hartung–Knapp t 区间的双侧 P 为 **.06519–.06964**。以官方 GPL96 探针 `204044_at` 回归，GSE4922 的源 DFS 给 **.18904 / .09441**，贴合图 2F **.19 / .094787**；GSE3494 的数值吻合见首节。TCR 两组的 `211297_s_at` 复算使用同一时长筛选和各自终点；复得 95% CI 分别为 **1.1505–5.2684**、**1.0104–3.4419**。

## 复核文件

- [来源和原件校验值](sources.json)、[已公开线索和检索结果](prior-checks.json)。
- [逐病例交叉表](sample-crosswalk.csv) 只保留 GEO 公开键、登记号、矩阵一致计数与随访字段可用标志。
- [复算脚本](verify.py) 与[执行结果](results.json)。使用 Python 3.10+、NumPy 和 SciPy。运行 `python verify.py --raw --verify-publications` 下载 NCBI 原矩阵、临床附件、代表性 CEL、图像及公开全文；另有 `--crosswalk`、`--meta-only` 和 `--gse2990-control`。
- 《Translational Cancer Research》是 [香港 Society for Translational Medicine 的期刊](https://tcr.amegroups.org/about)，由 AME 出版；[NGDC 条目](https://ngdc.cncb.ac.cn/openlb/journal/Transl%20Cancer%20Res)登记为中国。QPRT 论文为中南大学湘雅二医院团队在英国注册的 *Scientific Reports* 发表；免疫汇总为中山大学团队在新西兰注册的 *OncoTargets and Therapy* 发表，两篇作为关联案例。

## 既有研究与适用范围

Győrffy 等[队列去重研究](https://doi.org/10.1007/s10549-008-0242-8)表 1 早已刊出 **GSE4922 中有 247 份 GSE3494 芯片**，其补表 1 逐项列出；Griffith 等[公开乳腺队列去重](https://doi.org/10.1186/gm496)也记录了 Uppsala 登记重叠；[CanPAS 公开日志](https://wangjin93.github.io/CanPAS/news/index.html)已记载 Ma 的 60 人对应。此处的新工作是逐值和代表性 CEL 的可跑复核，以及三篇指定下游论文中的实际分母、终点标签和加权结果。2026-12-19 UTC 核对了 Blacklight、Metascience Observatory 的当日可下载 CSV、Crossref 和索引化 PubPeer 检索；未见这三篇对应的公开标记或更正，查询范围不及未索引记录。

同一患者的两种测量和同一表达谱用于多个结局，本身是合理的原始研究设计。这里核查的是下游将相关效应以独立权重汇总、将不同终点放进同一标头，以及把行数当作独立病例的后果。图 2E/F 的复算是局部敏感性分析，未给其余各来源证明彼此独立；整体留出行也不等于唯一的去重估计。QPRT 的其他终点和实验结论、CDK7 的其他队列、免疫模型的作者实际排除清单及排名校正值均超出本核查。证据不支持判断作者意图或据此指控造假。
