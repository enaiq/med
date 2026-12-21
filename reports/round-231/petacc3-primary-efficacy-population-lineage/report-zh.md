# PETACC‑3：综述表1的病例数与主要疗效分析

## 核实的问题

1. **《World Journal of Gastroenterology》表1列 2,982 人；该行四个生存率来自 2,094 人的Ⅲ期主要疗效分析。** [Brandi 等表1，实际引文［36］](https://bpgweb.azurewebsites.net/1007-9327/tables/v22/i2/519.htm)列两臂 **1,485／1,497** 及 5 年 DFS **56.7%／54.3%**、OS **73.6%／71.3%**。［36］的[原作者摘要](https://pubmed.ncbi.nlm.nih.gov/19451425/)明确这四项结果属于 **2,094 名已受治Ⅲ期、随机分至 LV5FU2 分层**者；对应两个检验值 **0.106／0.094** 同样逐项闭合。
2. **同综述正文将 CALGB 89803、PETACC‑3 统写成 bolus，PETACC‑3 的主要分析采用原刊指明的 de Gramont LV5FU2 输注分层。** [WJG 正文同期引文［35］和［36］](https://pmc.ncbi.nlm.nih.gov/articles/PMC4716056/)与[原报告目的、结果](https://pubmed.ncbi.nlm.nih.gov/19451425/)分别定位了两种标签。该两处标签对应的是研究分层与结果归属，表内两项疗效数字与分层原刊一致。

## 对照与复算

- [同母作者会议材料](https://ascopubs.org/doi/10.1200/jco.2009.27.15_suppl.4001)列试验招募 **3,278 人（Ⅱ、Ⅲ期）**；[正式主要疗效论文摘要](https://pubmed.ncbi.nlm.nih.gov/19451425/)列分析的Ⅲ期已受治人群 **2,094**；[同队列临床论文](https://www.sciencedirect.com/science/article/pii/S095980491830844X)对该 2,094 人列年龄 **18–75 岁**。
- [《实用肿瘤杂志》表1及实际书目［17］](https://html.rhhz.net/syzlzz/html/138560.htm)将同一 5 年 DFS 及 **P＝0.106** 明确列在Ⅲ期行，作为国内正对照。
- 运行 `node verify.mjs` 可核两组人数加总、六项刊值和主要效能层。出处见 [来源清单](sources.md)。

## 证据边界

WJG 表头为病例数；它未明说 2,982 人全部进入这两项疗效分析。本案区分表内列数与原刊主要分析，不追定 2,982 的出处。不把主分析分层理解为原方案排除一切 bolus 成分，也不讨论临床实施或剂量。公开查重范围见 [查重记录](prior.json)；证据不用于推断意图。
