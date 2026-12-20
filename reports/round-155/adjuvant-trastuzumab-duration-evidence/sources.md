# 公开来源和复核定位

| 键 | 正式文章或报告 | 决定性定位 |
|---|---|---|
| Zheng19 | [《肿瘤防治研究》郑亚兵等，2019;46(12):1053–1056，10.3971/j.issn.1000-8578.2019.19.1005](https://html.rhhz.net/ZLFZYJ/html/8578.2019.19.1005.htm) | 原刊HTML §2、§5及[6]/[11]–[13]。§2的药名与50%一码，将[6]的实际试验臂分开；见网页L60，参考药物试验L89；§5为L70，Lancet Oncol字样见L95–96。 |
| Kat19 | [von Minckwitz等，NEJM 380:617–628，10.1056/NEJMoa1814017](https://www.nejm.org/doi/10.1056/NEJMoa1814017) | 摘要Methods/Results/Conclusions：NCT01772472，两臂743，T-DM1对曲妥珠，91与165，HR 0.50；[美国正式药品标签§14.2药效表](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=23f3c1f4-0fc8-4804-a9e3-04cf25dd302e) 独立列相同人群及主终点。 |
| C19 | [中国抗癌协会乳腺癌指南2019版，《中国癌症杂志》29:609–680，10.19401/j.cnki.1007-3639.2019.08.009](https://www.china-oncology.com/zh/article/doi/10.19401/j.cnki.1007-3639.2019.08.009/) | 正式印658页、第14章HER2术后“（2）靶向治疗推荐”，22.8个月。 |
| C24 | [中国抗癌协会乳腺癌指南2024版，《中国癌症杂志》33卷12期，10.19401/j.cnki.1007-3639.2023.12.004](https://www.china-oncology.com/zh/article/doi/10.19401/j.cnki.1007-3639.2023.12.004/) | 正式印1131页、出版PDF文字层物理页40，HER2术后辅助靶向治疗段含22.8个月。C19/C24的文字与HERA人数、时钟对应是同值证据；未假定编写的传递路线。 |
| HERA11 | [Gianni等，Lancet Oncol 12:236–244，10.1016/S1470-2045(11)70033-X](https://pubmed.ncbi.nlm.nih.gov/21354370/) | Findings；[研究团队机构原刊记录](https://www.research.ed.ac.uk/en/publications/treatment-with-trastuzumab-for-1-year-after-adjuvant-chemotherapy/)给同一完整摘要。52%、885/1698、随机后22.8月、选择交叉调整后0.68和原随机0.76分别列明。 |
| PER18 | [Earl等，JCO正式会摘506，10.1200/JCO.2018.36.15_suppl.506](https://ascopubs.org/doi/10.1200/JCO.2018.36.15_suppl.506) | 摘要Methods、Results，4089、4.9年、DFS事件500/死亡319，1.05及两种区间上界，非劣界1.29。 |
| PER19 | [Earl等，The Lancet 393:2599–2612，10.1016/S0140-6736(19)30650-6](https://doi.org/10.1016/S0140-6736(19)30650-6) | Results、统计分析段、摘要Findings与公开正文表2（PMC6615016）：4088分析、2臂DFS事件265/247、绝对差与界值、短对长方向；PubMed 31178152。 |
| PHA19 | [Pivot等，The Lancet 393:2591–2598，10.1016/S0140-6736(19)30653-1](https://pubmed.ncbi.nlm.nih.gov/31178155/) | Summary与Results印2594–2596；主论文在同页列三项排除加一次重复、两臂各1690、345/359及主分析结果；复核使用公开文章文字层。 |
| Barron19 | [Barron等，The Oncologist 24:1405–1409，10.1634/theoncologist.2019-0263](https://academic.oup.com/oncolo/article/24/11/1405/6439887) | 表2 L95–110与脚注，正文L113–115，书目第27号为JCO 2018 36:506a（L1558–1600）。表/文均印95%；正文和该表的方向不同。 |
| HORG15 | [Mavroudis等，Annals of Oncology 26:1333–1340，10.1093/annonc/mdv213](https://academic.oup.com/annonc/article-abstract/26/7/1333/165655) | 正式摘要Results，PMID25935793。DFS报告HR 1.57、95% CI 0.86–2.10、P=.137，数字后面没有指定其检验零值；17/28为另列疾病复发计数。 |
| HORG-NIHR | [PERSEPHONE原作者NIHR结果报告第7章](https://www.ncbi.nlm.nih.gov/books/NBK561440/) | Discussion之“HORG: 6 versus 12 months”段；印非劣HR界1.53及差8个百分点、预计对照85%，同段将0.137明确标成非劣P。 |
| HORG-COR | [Annals正式勘误，10.1016/j.annonc.2020.01.004](https://doi.org/10.1016/j.annonc.2020.01.004) | 三段更正：493随机，5先撤回、7中心复核排除，481合资格；图2B OS统计值和方向另改，且用图2A作为方向参照（HR>1有利于12月）。原刊摘要DFS参数仍是本轮所核发布字段。 |

复算依赖Python标准库。置于同一目录后运行 `python3 verify.py`。公开查重脚本 `python3 verify_prior.py <规范题录目录>` 读取两个仅含 `doi,title,paper_link` 字段的CSV，源目录、名单行数与来源见 `prior.json`。脚本只查标题、论文DOI与论文链接；项目其他数据无需收集。两项脚本离线执行各两次，输出分别逐字一致。
