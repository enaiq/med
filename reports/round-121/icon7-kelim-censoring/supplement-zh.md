# ICON7 KELIM 补证：死者限定的检验与全层 OS

## 已核实的问题

1. **2020 再分析的高风险低 KELIM 层：P＝0.004 来自 183 名已记录死亡者，完整层 244 人的 log-rank P＝0.10。** Supplementary Table 3 把比较对象限定为联合臂 87 人、对照臂 96 人，所刊死亡时间中位为 22/17 月；同文 Table 1 用联合臂 117 人、对照臂 127 人作删失感知的 OS 分析，KM 中位 29.7/20.6 月，Cox P＝0.09。另一低风险低 KELIM 层，完整 KM 比较为 52.8/49.8 月，已记录死亡者中位为 21/26 月，两组差从 **＋3 月到 −5 月**。[JNCI Cancer Spectrum 刊本，Table 1、Supplementary Table 3](https://academic.oup.com/jncics/article/4/3/pkaa026/5815987)。
2. **同一高风险低 KELIM 对照臂的 20.6 月中位 OS，正文所刊 95% CI 上限 23.2 月、Table 1 为 23.9 月。** 下限均为 17.6 月。正式表还将高风险有利 KELIM 的 **48.2 月列为联合、46.6 月列为对照**；正文以“46.6 vs 48.2”列出同一数对，臂名见表。[JNCI 刊本 p.2 正文及 Table 1](https://academic.oup.com/jncics/article/4/3/pkaa026/5815987)；[UCL 刊本归档页](https://discovery.ucl.ac.uk/id/eprint/10123745/)。
3. **2020 KELIM 原刊同样把 39.3/34.5 月写为中位 OS，明确引用 Oza 2015 的成熟分析。** 成熟 Table 1 对应的两组限制平均（截至 60 个月）就是 39.3/34.5 月，中位数行列为 39.7/30.2 月。[JNCI 刊本 p.1 主文首段、文献6](https://academic.oup.com/jncics/article/4/3/pkaa026/5815987)；[Oza 2015 Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4648090/)；[同轮主报告](../icon7-gog0218-evidence/report-zh.md) 已含 2022 GOG 验证文的同型转引。

## 同篇四层、两臂事件账本

下表顺序均为联合/对照；KELIM 计算窗为治疗开始 0–100 天，原刊采用第 100 天 landmark 并排除早期进展；入表的 1,386 名是可评价生存人群。[JNCI 刊本 Methods、Table 1、Supplementary Table 3](https://academic.oup.com/jncics/article/4/3/pkaa026/5815987)。

| 风险／标准化 KELIM | Table 1 人数 | Table 1 死亡数＝S3 纳入数 | Table 1 KM 中位，月 | S3 已记录死亡者中位，月 | log-rank / S3 Wilcoxon P |
|---|---:|---:|---:|---:|---:|
| 低风险／有利 | 296 / 287 | 98 / 81 | 65.0 / 未达到 | 33 / 32 | .30 / .57 |
| 低风险／低 KELIM | 178 / 167 | 89 / 83 | 52.8 / 49.8 | 21 / 26 | .70 / .07 |
| 高风险／有利 | 118 / 96 | 62 / 55 | 48.2 / 46.6 | 27 / 27 | .70 / .73 |
| 高风险／低 KELIM | 117 / 127 | 87 / 96 | 29.7 / 20.6 | 22 / 17 | .10 / .004 |

8/8 格的 Table 1 死亡人数与 S3 纳入数相等；4 个亚层合计 **1,386 人、651 死亡、735 删失**，与 S3 表头闭合。高风险低 KELIM 被 S3 摘出的死亡记录为 183/244（75.0%）；两臂共有 61 名删失者留在 Table 1 分析中。低风险低 KELIM 为 172/345（49.86%）。这里的死者限定分析是对已记录死亡者的时间描述；全层 OS 的时间及删失估计与它回答不同问题。[同一刊本 Table 1 与 Supplementary Table 3](https://academic.oup.com/jncics/article/4/3/pkaa026/5815987)。

另一项量纲核对：正文定义标准化 KELIM＝个体 KELIM ÷阈值，两者同以日⁻¹计量，所以比值为无量纲；正文却给标准化中位 1.14 / 0.96 加日⁻¹，原始单位的阈值 0.06 日⁻¹ 则见同段。按印值反乘的名义原尺度为 0.0684 / 0.0576 日⁻¹，仅演示量纲与四舍五入后的值之间的关系。[JNCI 刊本 p.2，方法公式及结果首段](https://academic.oup.com/jncics/article/4/3/pkaa026/5815987)。

## 可复核入口

[aggregate.json](aggregate.json) 记录各印值和页码；`python3 verify.py` 离线复核汇总、各臂闭合与中位差。正式入口中的 p.2 为正文与 Table 1；同刊 Supplementary Table 3 位于补件印页 3。对 DOI 及精确区间 23.2/23.9、Wilcoxon .004 的公开索引检索得到原刊/存档，未据此推断独立首发。

## 解释边界

死亡者限制条件是随访后的选取，即使两臂粗死亡比例相近也不能把该 Wilcoxon P 值解释为全层或全随机总体的 OS P 值。缺少事件时间与删失时刻，无法重算 Wilcoxon、KM 或 Cox 值；本补证只对各公开表的分母、已报估计量与文字做交叉核对。区间上限两个印值需要作者核对原输出。本补证不推断个体记录、代码、意图或临床用药。
