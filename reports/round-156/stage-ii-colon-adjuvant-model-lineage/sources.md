# 出处与定位

| 键 | 正式公开来源 | 核查段落或表 |
|---|---|---|
| Zhang23 | [张霞等《世界华人消化杂志》31(17):742–752，10.11569/wcjd.v31.i17.742](https://www.wjgnet.com/1009-3079/full/v31/i17/742.htm) | §1.1 L167列287/999/635及509；§2.1 L246列3560/509、Log-rank；§1.2.4 L178–211及表1、2；§1.2.6 L224和[19]；§2.3 L262–272及表5。 |
| IDEA-II | [Iveson等，JCO 39，10.1200/JCO.20.01330](https://doi.org/10.1200/JCO.20.01330)；[官方公存档正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8078416/) | 方法“regimen”与统计段 L291、L300–301；正式Table 1给1020/999和619/635；Results初次随机3332与mITT 3273分开。不是IDEA III期试验。 |
| MOSAIC | [Tournigand等，JCO 30:3353–3360，10.1200/JCO.2012.42.5645](https://pubmed.ncbi.nlm.nih.gov/22915656/)；[ASCO正式发布分层报道](https://ascopost.com/issues/november-15-2012/no-survival-benefit-for-oxaliplatin-added-to-adjuvant-therapy-in-stage-ii-or-elderly-patients-with-colon-cancer/) | 原刊正式摘要的高危三终点HR；学会报道分列569中287/282。母试验NEJM doi:10.1056/NEJMoa032709及2009续报同报告链。 |
| IMPACT | [IMPACT B2，JCO 17:1356–1363，10.1200/JCO.1999.17.5.1356](https://doi.org/10.1200/JCO.1999.17.5.1356)；[ASCO独立指南汇总表](https://doi.org/10.1200/JCO.2004.05.063) | 原始 pooled Results给B2和EFS 73/76；ASCO表对照509、原对臂507。 |
| Wen14 | [Wen等，World J Gastroenterol 20:17976–17984，10.3748/wjg.v20.i47.17976](https://www.wjgnet.com/1007-9327/tables/v20/i47/17976.htm) | 表1，FOLFOX4与XELOX的11行；表2效用列作旁证。张文参考[14]。 |
| Ayvaci13-C | [Ayvaci等，Med Decis Making 33:521–532，10.1177/0272989X12470755](https://pmc.ncbi.nlm.nih.gov/articles/PMC3960917/) | Methods校准与表3L485–487，结肠术后良好状态0.84以及轻/重毒性0.73/0.59。两方案校准段明确提供同一常数。张文参考[15]。 |
| Ayvaci12-B | [Ayvaci等，Manuf Serv Oper Manag 14:600–617，10.1287/msom.1110.0371](https://pubmed.ncbi.nlm.nih.gov/24027436/) | 摘要明确胸部影像筛查后的诊断与预算；张文参考[19]及§1.2.6实际列号。 |
| Fire3 | [Heinemann等，Lancet Oncol 15:1065–1075，10.1016/S1470-2045(14)70330-4](https://pubmed.ncbi.nlm.nih.gov/25088940/) | 转移期一线原试验的Methods/Findings。张文[18]；原摘要的PFS/OS均并列，未以摘要猜测张文选用哪条曲线。 |
| Sargent09 | [Sargent等，JCO 27:872–877，10.1200/JCO.2008.19.5362](https://doi.org/10.1200/JCO.2008.19.5362) | Results首段20,898及直接随机4,922；图1B公开数值66.8%/72.2%标Ⅱ期。这里只用原刊数值和统计图注，不取图像。 |
| QUASAR07 | [Gray等，Lancet 370:2020–2029，10.1016/S0140-6736(07)61866-2](https://pubmed.ncbi.nlm.nih.gov/18083404/) | Methods边际，Findings全人群死亡和复发，Interpretation假设20%基准死亡而报告3.6个百分点。 |
| Gill14 | [Gill，Indian J Med Paediatr Oncol 35:197–202，10.4103/0971-5851.142032](https://doi.org/10.4103/0971-5851.142032) 与[CSCO正式刊发](https://www.csco.org.cn/cn/ncontent.aspx?oid=5518) | 原刊“The stage II conundrum”段给OS .71［.54–.92］/.01；CSCO 2014-11-06 L102声明编译该文，L107保留OS与两数字。 |
| NCCN13 | [Localized Colon Cancer, Version 3.2013，JNCCN 11:519–528](https://jnccn.org/downloadpdf/journals/jnccn/11/5/article-p519.pdf) | 正式文字印523页附近「Adjuvant Therapy for Stage II Colon Cancer」：引[9]明确“relative risk of recurrence at 2 years”。[JAMA Network Open 2020另一原始试验的引言](https://jamanetwork.com/journals/jamanetworkopen/fullarticle/2771857)亦分写复发.71与Ⅱ期OS .83［.65–1.07］，是后续引文正控。 |

`python3 verify.py` 只依赖Python标准库。 `python3 verify_prior.py <规范题录目录>` 复验两份只含 `doi,title,paper_link` 的公开题录；原始目录与快照边界见 `prior.json`。两脚本各离线执行两次并逐字核对对应输出。
