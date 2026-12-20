# 肺癌围术期免疫试验补证：两个置信水平与一个术后对照

## 核实的问题

1. **CheckMate 816：同一期两文将 OS 的99.34%区间标为95%。** 《重庆医科大学学报》2025 年第50卷第6期，[Ⅰ期围术期共识](https://cjournal.hep.com.cn/0253-3626/CN/10.13406/j.cnki.cyxb.003852)印710页表3及[免疫治疗述评](https://cjournal.hep.com.cn/0253-3626/CN/10.13406/j.cnki.cyxb.003854)印727页表1都写 **HR 0.62、95% CI 0.36–1.05、P=.012**。同一组界值在[EMA正式审评](https://www.ema.europa.eu/en/medicines/human/EPAR/opdivo)列作 **99.34% CI**，同一模型的名义 **95% CI为0.42–0.90**；分层 log-rank **P=.0124**，期中界值 **.0066**。两篇文章的同格参考均为2022年[NEJM首报](https://pmc.ncbi.nlm.nih.gov/articles/PMC9844511/)，该版报告更早一次 OS 中期；0.62这一组出自后续锁库。
2. **CheckMate 77T：另一组 EFS 置信区间的标签。** 同一期[免疫治疗述评](https://cjournal.hep.com.cn/0253-3626/CN/10.13406/j.cnki.cyxb.003854)印727页表1把 **0.58［0.42，0.81］** 标为95%；[NEJM首报](https://www.nejm.org/doi/full/10.1056/NEJMoa2311926)为 **97.36%**，[FDA监管发布](https://www.fda.gov/drugs/cancer-approvals/fda-approves-neoadjuvantadjuvant-nivolumab-resectable-non-small-cell-lung-cancer)列名义 **95% CI 0.43–0.78**，属于同一总体主 EFS 比较。
3. **CheckMate 77T：病理分层对应两套围术期策略。** [Ⅰ期共识](https://cjournal.hep.com.cn/0253-3626/CN/10.13406/j.cnki.cyxb.003852)印707页共识七两次把术后对照写为化疗，所引 pCR 分层 EFS 为 **0.32［0.08，1.35］**，另一病理组为 **0.73［0.49，1.09］**。[NEJM 的手术起算分析](https://www.nejm.org/doi/full/10.1056/NEJMoa2311926)和[登记方案](https://clinicaltrials.gov/study/NCT04025879)按术前一次随机的两套策略列示：两臂术前方案均含化疗，术后对照为安慰剂。pCR是随机后手术病理分类，图中 EFS 时钟从根治性手术起算。

## 版次对照与复算

- **816 OS 的三层。** 2022年首报第一次中期给 HR .57、99.67% CI .30–1.07、P=.008、界值.0033。两篇重庆文所列的 .62 属第二次中期，锁库 **2022-10-14**；[EMA/287093/2023](https://www.ema.europa.eu/en/medicines/human/EPAR/opdivo)印105页列并行的两套区间及中期界值，[作者2023年会报](https://doi.org/10.1016/S1556-0864(23)00338-6)代表该次更新。同期[企业材料](https://news.bms.com/news/details/2023/Neoadjuvant-Opdivo-nivolumab-with-Chemotherapy-Demonstrates-Long-Term-Durable-Clinical-Benefits-for-Patients-with-Resectable-Non-Small-Cell-Lung-Cancer-at-Three-Years-in-the-CheckMate--816-Trial/default.aspx)和2024年[《中国肿瘤临床》规范化共识表2](http://www.cjco.cn/article/doi/10.12354/j.issn.1000-8179.2024.20240170?viewType=HTML)均给出正确的99.34%口径；前者是申办方传播，后者为国内期刊正控。**.0124→.012** 与通常三位舍入一致。2025年[最终OS原刊](https://pubmed.ncbi.nlm.nih.gov/40454642/)为 HR .72［.523，.998］、P=.048，另归最终分析。
- **77T 的随机和手术时钟。** 首报总体229／232人，pCR 58／229=25.3%、11／232=4.7%；两臂术后方案按原随机分配安排。原文将按pCR描述的手术起算 EFS 列为探索，将按是否接受术后治疗的另一分析称为事后分析。数据截至 **2024-12-16** 的[作者更新](https://ascopubs.org/doi/10.1200/JCO.2025.43.17_suppl.LBA8010)以术后起算给 pCR .90［.19，4.15］，另一病理组 .72［.50，1.05］。这些系不同时点的两套策略在术后形成群体内的比较。
- **再现。** 运行 `python3 -I verify.py`，见[证据索引](evidence.json)。按正态对数区间从816已舍入的两套界值分别反算 SE，约 **0.197** 和 **0.194**；若将 .36–1.05 标成95%，则反算约 **0.273**。三者只是同一模型区间标签的机械检查，原检验采用分层 log-rank。核对固定树6,943项及旧 R21、R45、R49、R123、R125、R138；R49曾使用同一重庆共识核对 IMpower010、KEYNOTE‑091 及网页引文，不作为本篇的新发现。已发表的2024国内正确转引作为先行来源保留。

## 证据边界

同一期两刊的同样数值说明公开转引一致，无法确定材料之间的复制方向或作者意图。两个置信水平和早期、最终检验各归其版；换写置信水平不表示原始总体试验结果失效。术后病理与是否接受术后治疗均在随机后产生；这些探索比较不能单独量化术后免疫的因果贡献。本稿仅用公开汇总，范围内查重不保证全网优先，不提供诊疗建议或科研不端认定。
