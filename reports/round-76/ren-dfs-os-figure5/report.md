# 《中国医科大学学报》宫颈癌预后：图5的外部DFS数据与图6的 C 指数标签

1. 任敬秦等（2024）§2.4 将 GSE44001 图5D 的 **0.64、0.64、0.60** 列为外部 **1、2、3年OS**。同一外部队列图5C 横轴印 **PFS/month**；两组风险集与累计事件相加，从 0 到 100 月共 **42/42 格**精确复得官方 GSE44001 的 **DFS月数、DFS事件**，含初始 **66＋234＝300**、截至100月 **18＋20＝38**。[期刊 §2.4 与图5][ren]；[原图5][fig5]；[GEO源档][geo]；[逐格复算][out]。
2. 用表1五个多因素 HR 的自然对数作权重，把原矩阵单位直接代入并固定 `HELLS` 的 `ILMN_1783610`，以图5C人数取风险最高的66个样本，图5C **高组和低组的21列风险人数及21列事件数各自全闭合**。该分组 DFS 的 log-rank (P=0.0000249149)，与图5C印 (P<0.0001) 一致。另一 `HELLS` 探针和双探针平均对照分别仅闭合高组风险+事件 **9/42** 和 **11/42**。[期刊表1与图5][ren]；[GPL14951官方注释][platform]；[逐格复算][out]。
3. §2.5 将 **0.707** 写为 Nomogram 的 C 指数，正式图6C内的 **0.707** 柱标为 **Risk score**；另三柱为 Prior malignancy **0.524**、Stage T **0.523**、Figo stage **0.529**。图6A图注将列线图构建定位于 **TCGA**。[期刊 §2.5、图6注][ren]；[原图6][fig6]。

## 台账及复算

- 原刊 DOI `10.12007/j.issn.0258-4646.2024.05.001`，2024 年第 53 卷第 5 期，385–391 页。§1.3写以 GSE44001 作外部验证，§1.4写用 TCGA 构建 Nomogram；区分图5B的TCGA总体生存、图5C/D的GSE44001、图6的列线图评估。
- Lee 等[建库论文][lee]和 [NCBI BioProject][bio]把该档定位为术后复发。公开矩阵的四行 `!Sample_characteristics_ch1` 分别记录 stage、largest diameter、`disease_free_survival_(dfs)_(months)`、`status_of_dfs`；事件 `1` 共 38，`0` 共 262；分期字段 IA2 13、IB1 217、IB2 28、IIA 42。按观察时间≥标记月数计算风险集，按事件=1且时间≤标记月数计算累计事件。图5C 0 月两组起点、每5月风险/事件数及100月末值都可从仓库结果独读。
- 重构使用 GTPBP2、HELLS、HLF、ROR1、SBDS 的公开探针值及表1六位小数 HR；该公式先产生排序，再取给定的 66 人，未利用生存数据择切点。两个 HELLS 候选探针是官方 Symbol 列给出的全部匹配，别的四个基因均一对一。匹配探针的 12、24、36 月 DFS：逆删失权重法（IPCW）**0.63985、0.63850、0.63901**，而 [survivalROC 的 KM 选项][survroc]口径 **0.64514、0.64204、0.64573**；原图列为 0.64、0.64、0.60。程序保留这两个方法与另两探针对照，直接复查各时点事件与在险对照数。
- SHA-256：图5 `a4769c3f3d9d4695d37fe9c67a842e5e67a473f7f49842029ca082b66307a946`；图6 `dae202df06cb2d0f1474312f0624b8982f923f3e18a7a27732602c76a23a2240`；GEO矩阵 gzip `73c48eb6a39f6584eabd762f1d011279a1ac3b0e76fd79c65de310b9adb0ac0c`。官方平台表用 GPL14951 的 `ID` /`Symbol` 交叉定位。
- `python3 verify-audit.py | cmp - audit-results.json`（联网）；指定 `--source-dir` 可离线，目录含 `GSE44001.gz`、`ren-fig5.jpg`、`ren-fig6.jpg`。原文件由期刊/GEO提供，不在审计包转载。仅输出聚合计数和统计，不输出样本映射。

## 解释边界

两组二级指纹说明存在一个与原图高度一致的公开 DFS 实现；高组 66 的规模取自图，并非从完整作者代码锁定，时间依赖 AUC 仍会受预测时间、所用估计器、权重和切点约定影响。任文未提供相应分析代码或另有可校验的死亡台账；图5D和正文的终点称谓复核限于原刊明示的 GSE44001。Risk score 单项的 C 指数不等于已验证的多变量 Nomogram C 指数。DFS、PFS及OS是各自定义的终点；不据这些差异判断作者意图。

2026-12-19 UTC 以精确 DOI、中文题名、GSE44001、OS/DFS、勘误、撤稿与数字检索期刊、[PubPeer][pubpeer]、[Blacklight][blacklight]、[Metascience][meta]和 GitHub med 默认分支索引。在公开来源已明确 DFS：例如[同源队列的现代对照研究][prior]与[源研究][lee]；本轮新增定位限为任稿图5C的逐格指纹、五基因探针对照及图6C的标签。所查索引未见同一三点的公开记录，范围不涵盖非公开记录。

[ren]: https://html.rhhz.net/ZGYKDXXB/html/2024/5/20240501.htm
[fig5]: https://html.rhhz.net/ZGYKDXXB/html/2024/5/PIC/zgykdxxb-53-5-385-5.jpg
[fig6]: https://html.rhhz.net/ZGYKDXXB/html/2024/5/PIC/zgykdxxb-53-5-385-6.jpg
[geo]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44001
[platform]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL14951&targ=self&form=text&view=full
[lee]: https://pubmed.ncbi.nlm.nih.gov/24145113/
[bio]: https://www.ncbi.nlm.nih.gov/bioproject/PRJNA188552
[survroc]: https://cran.r-project.org/package=survivalROC
[pubpeer]: https://pubpeer.com/search?q=10.12007%2Fj.issn.0258-4646.2024.05.001
[blacklight]: https://blacklight.science/posts/papers-report-rng-data/
[meta]: https://metascienceobservatory.org/scaling-forensic-metascience/findings
[prior]: https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2026.1989667/full
[out]: ./audit-results.json
