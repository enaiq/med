# PRECEDENT 与 PROCEED：两篇综述的试验名及原始分析口径

## 已核的刊载差异

1. **两篇综述把停止的Ⅲ期试验称为 PRECEDENT。** 2024 年《Frontiers in Pharmacology》写“phase 3 PRECEDENT trial was stopped”，同段又有“phase II PRECEDENT”，止试句引 Vergote 等 2015 年综述。更早的《Cancer Chemotherapy and Pharmacology》在同类写法后明确印了 **NCT01170650**。Ⅲ期作者会刊把这个号列为 **PROCEED**，联合申办方 2014 年的期中停止建议公告也采用 **PROCEED**；Naumann 等的 **PRECEDENT** 是独立的Ⅱ期 **NCT00722592**。[Frontiers 原段与书目][F]；[较早 Springer 原段][S]；[Ⅲ期作者会刊][P3]；[申办方公告][STOP]；[Ⅱ期作者摘要][P2]。
2. **PRECEDENT 登记的 PFS 主要评估者在两个公开报送日期中有不同标签。** **2008-07-23** 原字段为独立评估机构，**2009-10-21** 所示当前字段为研究者。EMA 后来的临床评估将主要 PFS 列作研究者评估。[ClinicalTrials.gov 历史字段][CT]；[EMA 评估，EC-FV-04 Outcomes][EMA]。

## EMA 已刊的分析分母对照

EMA 列 **162＝109＋53** 人随机，**149＝100＋49** 人为有可测量疾病的主要分析集。表25的主分析 PFS HR 为 **0.626（95% CI 0.409–0.959），P=.031**；纳入不可测量病例的敏感性分析为 **0.743（0.492–1.121），P=.161**。原作者摘要的 **5.0／2.7 月**对应有可测量疾病的主要疗效分析。这些是已公开的口径差异。[EMA 表21与表25][EMA]；[Ⅱ期作者摘要][P2]。运行 `python3 verify_precedent.py` 查看组别、分母和精度核对。

## 范围

两篇国际综述按同一个名称差异计，较早刊本作为已有传播记录，Vergote 等 2015 年刊物属于综述。登记日期是提交日期，不据此推定方案生效时间、变更缘由或对效应的影响。限公开发表的组级证据；未推测作者意图。带门的Ⅱ期全文及等价路径停止，数字与位置见 [evidence.json](evidence.json)。

[F]: https://www.frontiersin.org/journals/pharmacology/articles/10.3389/fphar.2024.1416555/full
[S]: https://link.springer.com/article/10.1007/s00280-017-3501-8
[P3]: https://ascopubs.org/doi/10.1200/jco.2013.31.15_suppl.tps5613
[STOP]: https://www.merck.com/news/merck-and-endocyte-announce-independent-dsmb-recommends-vintafolide-proceed-phase-3-trial-be-stopped-for-futility-following-interim-analysis/
[P2]: https://pubmed.ncbi.nlm.nih.gov/24127448/
[CT]: https://clinicaltrials.gov/study/NCT00722592?tab=table
[EMA]: https://www.ema.europa.eu/en/documents/withdrawal-report/withdrawal-assessment-report-folcepri_en.pdf
