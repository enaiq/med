# 中国主办医学专业期刊：首轮证据核查总览

## 已核实的问题

| 论文 | 公开记录与复算结果 | 原始出处与仓库复核 |
|---|---|---|
| 胃癌 MuMo | OS 定义以诊断日起算；工作簿 385/390 条与治疗日起算的天数相等。另有一条进展日晚于死亡日 11 天；Lauren 表 1 列 17/271（63.84%），重算为 6.27%，173/271 为 63.84%。 | [原文](https://doi.org/10.1038/s41392-024-01932-y) · [工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC11345439.1/41392_2024_1932_MOESM3_ESM.xlsx) · [分案](mumo/mumo-audit-zh.md) · [复算](mumo/check_mumo.py) |
| MIST 乳腺筛查 | ≥2 项对 <2 项：正文 P=0.005，Pearson 重算 P=0.083744。密度三项正文 P 与年龄重算逐项相同；最低密度敏感度差值表列 −20.00%，按同列计数为 −40 个百分点。 | [正文](https://doi.org/10.20892/j.issn.2095-3941.2020.0758) · [补表 S2/S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC9500221.1/cbm-19-1375-s001.pdf) · [分案](../mist-2022-breast-screening.md) · [计数](../../evidence/mist-2022/counts.csv) · [复算](../../evidence/mist-2022/recompute.py) |
| 帕金森病 MoCA-C | 教育入组下限 10 年，阳性组中位数 9 年。社区对照的敏感度/特异度：正文 0.81/0.81，图 1 重算 0.7619/0.4884。下游引用把教育中位数 12/9 年列于诊断组，原文按筛查组汇总。 | [原文 §2.1、§3.2、表 2、图 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4054575/) · [下游表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9243636/#T1) · [分案](moca/chen-moca-zh.md) · [复算](moca/verify_chen_moca.py) |
| 鼻咽放射性坏死 | 表 2 病灶范围比较 P=0.005；广泛 26/23、局限 13/5（存活/死亡）重算 Pearson P=0.158675、Fisher P=0.177258。 | [原文表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3845539/) · [分案](imaging/chen-2013-table2.md) · [复算输出](imaging/table2-results.txt) |
| 奥布替尼Ⅲ期试验 | 随机化结束日晚于中期截点 52 天。论文把计划的单侧 0.0062/0.0231 标成双侧。探索性药代对象写奥妥珠单抗，方案与 SAP 写奥布替尼。所附 SAP 日期比论文中期日期晚 33 天。 | [论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13334029/) · [SAP 表 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC13334029.1/41392_2026_2818_MOESM3_ESM.docx) · [分案](cll/report-zh.md) · [复算](cll/verify_cll.py) |

## 补充核查结果

| 核查项 | 结果 | 证据与复现 |
|---|---|---|
| MoCA 下游荟萃分析 | OSF 的 381/235 对应筛查分组；移除该输入并重拟合，总体认知合并 r 从 0.304743 到 0.308307。 | [作者数据](https://osf.io/download/yuf5t/) · [复核报告](moca/meta-analysis-zh.md) · [复算](moca/verify_meta_refit.py) |
| 跨论文整图 | 6 篇、30 幅正文图，达阈值 0/117 对。 | [报告及原图出处](imaging/cross-paper-figures.md) · [配对清单](imaging/pairs.csv) · [结果](imaging/image-results.json) |
| EYA4 局部培养皿 | 达阈值 0/288 对，最高 r=0.6735；修订法的两组合成对照各检出 16/16。 | [报告及图号](imaging/colony-plate-followup.md) · [结果](imaging/plate-results.json) · [复算](imaging/screen_plates.py) |
| MuMo 随机数流 | 754 个 12 点窗口，各比对 1,008 条候选流；760,032 次比对达阈值 0 次。合成正控 1 次唯一命中。 | [报告与原始数据定位](mumo/mumo-audit-zh.md) · [复算](mumo/check_mumo.py) |

## 核查方法与记录

核查日期：2026-12-18（UTC）。按期刊主办地、作者公开数据可取得性，以及队列、注册试验或验证工具的研究用途选样。图像核查参考 [Handmer 的原始调查](https://science.caseyhandmer.com/alzheimers/)；确定数据流比对范围参考 [Blacklight 的公开方法](https://blacklight.science/posts/papers-report-rng-data/)。

[既有记录核查脚本](../../reproduce/round-01/prior_report_check.py)按五篇论文的 DOI、PMCID 与规范化题名查询 Blacklight 500 条记录、Handmer 调查全文和 [Metascience Observatory](https://metascienceobservatory.org/scaling-forensic-metascience/findings)六个公开项目。[结果、时间、哈希](../../evidence/round-01/prior_report_check_2026-12-18.jsonl)记录匹配数为 0；出版商与临床试验登记的核查见分案。

## 证据边界与说明

各案证据所及为文档差异、公开数据复算和在明确范围内的筛查；不能据此认定造假、判断意图或推断整个期刊及学科。定向选样不能估计问题发生率。图像的 117 个整图对和 288 个局部对不相加，合成对照不等于真实检出率。随机数筛查仅覆盖所列窗口、生成器、种子及变换；受控的食管癌图谱数据未纳入。既有记录检索受各库覆盖与索引所限，PubPeer 查询覆盖不完整；零匹配并不确立全球首发。仓库发布定位、汇总、代码和衍生结果；论文原件、图版与作者工作簿按各分案链接查阅。
