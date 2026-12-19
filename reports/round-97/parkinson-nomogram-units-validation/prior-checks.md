# 公开版本与查重边界

截至 2026-12-19 UTC，以两个确切 DOI（10.3969/j.issn.1674-2257.2026.05.013、10.16150/j.1671-2870.2023.03.11）和中文题名检索。以范等 10.12122/j.issn.1674-4500.2025.03.08 作独立书目对照。

- 逐行匹配 [Blacklight 公布 CSV](https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv) 的 `paper_link`（500条）；[Metascience Observatory RNG CSV](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv) 的 `doi`（本次返回409条）与[补件重复检查 CSV](https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv) 的 `doi`（本次返回26条）。三个精确 DOI 在各清单均为零匹配。两个文章正文与出版者入口按 DOI、题名加「勘误」「更正」「撤稿」及英文对应词检索，得到相应原文/期刊目录，公开结果中的独立更正条目为零；Crossref 的三个单作品路径本次为 HTTP 404，PubPeer 对两个主项目的精确 DOI 前端查询为 HTTP 403，均属于服务可访问边界。
- 固定仓库提交 [0266ffd870f57f5e378f11add108fcd65a9cb7dd9d3757f6e531576f3695e725](https://github.com/enaiq/med/commit/0266ffd870f57f5e378f11add108fcd65a9cb7dd9d3757f6e531576f3695e725) 的递归树返回4521个对象条目，`truncated=false`。直读 R1 MoCA-C 与转引、R6 MoCA-B 及其补件、R26 快动眼睡眠筛查、R27 非运动症状量表、R65 分类谱系、R66 韩国 iRBD、R77 路易体组织、R87 多中心血清标志、R95 步态等16份相关 Markdown，逐件扫描 3 个完整 DOI 及「魏坚／魏鹂／范小兰／青白江／铜蓝蛋白／2025-S-119」，均零匹配；GitHub 默认分支精确 DOI 搜索亦返回零。它们的病种、量表可相邻，但这一轮核的是瑞金的 PD 分类模型与成都的 PD 内部认知模型。
- 独立书目对照：[范等青白江医院原刊摘要](https://www.j-smu.com/fzyxx/CN/10.12122/j.issn.1674-4500.2025.03.08)报告 246/106 随机分组，以 MoCA 为认知量表；[成都同一期 2026 .05.014](https://cdyxyxb.ijournals.cn/cdyxyxb/article/html/2605014)来自成都中医药大学附属医院，用 30 PD /30 健康者做另一次比较。两者为独立条目识别对照，不进入数理分母，也不充当两个主模型的外部评估。

以上仅界定公开可见范围；检索结果受目录覆盖、解码及访问条件限制。
