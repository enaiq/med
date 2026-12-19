# 肾透明细胞癌 E-MTAB-1980 外验：240人母队列与101人阵列的表图分母

## 核实的问题

1. **《浙江大学学报（英文版）B辑》董等表2印240人的外验基线，图3p的分析起点为101人（51+50）。** 源发布附表1有240人，EMBL-EBI阵列归档有101名个体；这101人逐源键对应附表中有表达分型的全部101人。另139名有临床记录、表达分型栏为短横。表2的年龄、性别、分级、T和M共15行复得240人母队列数值；外验男性为77/101、T1为68/101，表2印为184/240、187/240。[董稿第1194页表2、第1201页图3](https://jzus.zju.edu.cn/opentxt.php?doi=10.1631%2Fjzus.B2400132) · [Sato正式附表1](https://static-content.springer.com/esm/art%3A10.1038%2Fng.2699/MediaObjects/41588_2013_BFng2699_MOESM35_ESM.xlsx) · [EMBL-EBI阵列样本表](https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/980/E-MTAB-1980/Files/E-MTAB-1980.sdrf.txt)。
2. **两项模型论文共用两张基线数表，其中外验表的淋巴结分期为238/2，源母表为229/6/5。** 2022年Wang等MYBL1论文和2025年董等PANI论文，表1的24行、表2的17行按类别配对，计数和百分比共82/82格相同。两文表2均列N0=238、N1=2；Sato附表的入诊pN0/N1/N2实际为229/6/5，101名阵列个体则为94/3/4。[Wang正式表1–2](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2022.1080403/full#T1) · [逐格复算](audit-results.json)。
3. **董稿把IMvigor210治疗写成抗PD-1，注册及源论文是尿路上皮癌中的抗PD-L1 atezolizumab。** 董稿§2.1、§2.10和§3.8三处写抗PD-1；图7h–i是该异癌种队列的应答比较。原文§3.8将其定义为对肾透明细胞癌的间接证据。[董稿§3.8、图7](https://jzus.zju.edu.cn/opentxt.php?doi=10.1631%2Fjzus.B2400132#page=18) · [Mariathasan原始分析](https://doi.org/10.1038/nature25501) · [IMvigor210注册](https://clinicaltrials.gov/study/NCT02108652)。

## 两次出版与原始队列

- 董宇等，PANI泛凋亡五基因研究，J Zhejiang Univ-Sci B 2025，26(12)：1192–1215，[10.1631/jzus.B2400132](https://jzus.zju.edu.cn/article.php?doi=10.1631%2Fjzus.B2400132)。§2.1写明 E-MTAB-1980 用于外验，并指向表1–2。
- Tengda Wang等，MYBL1研究，Front Immunol 2022，13：1080403，[10.3389/fimmu.2022.1080403](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2022.1080403/full)。方法将表1–2作为入组对象基线、将 E-MTAB-1980 用于外验；图9C呈现其外验。两文共同署名者有 Tengda Wang、Zhinan Xia、Shenhao Xu、Yu Dong、Cheng Zhang。TCGA表作为同公共数据源可复用的正对照。
- [Sato等，Nat Genet 2013，10.1038/ng.2699](https://www.nature.com/articles/ng.2699)公开240人[临床附表1](https://static-content.springer.com/esm/art%3A10.1038%2Fng.2699/MediaObjects/41588_2013_BFng2699_MOESM35_ESM.xlsx)。[EMBL-EBI](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-1980)公开的阵列SDRF有101行、101个不同个体，每个个体一张肿瘤阵列；案件内样本键和性别逐一匹配来源。以[同项研究的cBioPortal公共导出](https://github.com/cBioPortal/datahub/tree/master/public/ccrcc_utokyo_2013)交叉校验：106人中101人进阵列，额外5人的表达分型为NA；三档101⊂106⊂240。两份临床来源对这101人的年龄、性别、TNM、随访月数、转归、表达分型均各101/101一致。公开证据包只保留人数统计。

| 字段 | 两篇表2 | Sato原始临床母队列 | EBI阵列个体与Sato附表联结后 |
|---|---:|---:|---:|
| 人数 | 240 | 240 | 101 |
| ≤65岁 / >65岁 | 145 / 95 | 145 / 95 | 57 / 44 |
| 男 / 女 | 184 / 56 | 184 / 56 | 77 / 24 |
| Fuhrman G1/G2/G3/G4/未知 | 42/141/49/6/2 | 42/141/49/6/2 | 13/59/22/5/2 |
| T1/T2/T3/T4 | 187/18/33/2 | 187/18/33/2 | 68/11/21/1 |
| N0/N1/N2 | 238/2/— | 229/6/5 | 94/3/4 |
| M0/M1 | 215/25 | 215/25 | 89/12 |
| 死亡 / 存活 | — | 38 / 202 | 23 / 78 |

按 N1/N2 为有淋巴结累及口径，母队列为11/240（4.58%），阵列队列为7/101（6.93%）；两刊表只列N0/N1，N1印2/240（0.83%）。T3/4 为母35/240（14.58%）、实际阵列22/101（21.78%）。因此基线表采母人群会改变对外验队列病期构成的描述。

董稿图3p每隔两年的风险集合计为101、86、54、36、17、7、3；按源随访整月、12月/年重建为101、86、54、35、17、7、1，6年和12年格的差分别为1、2。图3q列1/3/5年AUC .811/.747/.735。图示初始分母101与官方阵列个体完全相合；把母病例240用作曲线的分析分母是另一项主张。对照：[《临床泌尿外科杂志》李等2022表1](https://www.whuhzzs.com/data/article/lcmw/preview/pdf/lcmnwkzz-37-4-245.pdf#page=3)同一外验明确列101人、死23、存78、男77、女24，与原件相合。

## 复核和检索

    python3 verify-audit.py | cmp - audit-results.json
    sha256sum -c SHA256SUMS

依赖 Python 3.10+、openpyxl、Poppler。脚本从两份PDF第3物理页提取原刊表格，按类别而非版面顺序配对；图3风险行人工转录并固定原嵌图摘要。用 --source-dir 可指向已存的原件目录。样本键只在内存联结，输出存放聚合量。两篇DOI、E-MTAB-1980及“240/101”“基线表”等组合与 correction、PubPeer、Blacklight 做公开检索和仓库索引排重，并查[PubPeer](https://pubpeer.com/)、[Blacklight](https://blacklight.science/)和[Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)。2026-12-19检索范围内未见已有对该两表—源队列—图3p闭环或N分期对照的公开记录，240人及分组源表归属Sato等。

## 适用范围

同团队和同公共队列可合理沿用基线数据。这里核实的是两次呈现的基线与所列外验阵列样本间的范围错配、以及披露字段中的N分期差；不能据此断定实际拟合时采用240人、认定病例虚构或推断意图。图3p两个后期时间格与源整月随访略有差别，原模型最终时间精度、舍入和入图脚本待确认；本核查既不是风险评分独立复现，也不把原病理、体外或生存模型主张整体推翻。IMvigor210属公开的跨癌种、跨药物靶点比较，董稿已明示间接性；这与验证肾癌患者的实际用药应答是不同证据层。
