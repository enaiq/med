# EXCLAIM-2 补证：两个期中规则与事件分母

## 核实的问题

1. **同一 EMA 评估分别把 318 写成招募人数和期中 PFS 比例的分母。** EMA/787858/2022 第 11 页概述 2019 年科学咨询，把 **159 个 PFS 事件**与**招募 318 人**并列（“after 159 PFS events (study fully recruited with 318 patients)”）；第 141、200 页写成 **50%（159/318）个 PFS 事件**。FDA 会谈材料和 JCO 统计方法明确列 **159/227 最少预计 PFS 事件（70.04%）**；2023 ESMO Asia 摘要将 **184** 写成计划数，而 JCO 2023 年 4 月 4 日截点图 2A 列 **98+86=184** 个实际事件。[EMA 评估入口](https://www.ema.europa.eu/en/medicines/human/EPAR/exkivity)；[FDA NDA 215310 行政往来](https://www.accessdata.fda.gov/scripts/cder/daf/index.cfm?event=overview.process&ApplNo=215310)；[ESMO Asia 507O](https://www.annalsofoncology.org/article/S0923-7534%2823%2904792-0/fulltext)；[JCO 统计方法与图 2A](https://ascopubs.org/doi/full/10.1200/JCO-24-01269)。
2. **资料记录两次不同终点的提前无效评估，决议分别为继续和停止。** EMA 第 141 页记录早期以 **127 名随机患者**的研究者评估最佳缓解作判断，计入尚待后续确认的反应；其改善超过原文的 **15%** 界值，独立数据监查委员会建议继续。JCO 对 2023 年期中以 **独立中心评审 PFS** 的分层 HR 与 **1** 比较，观察值 **1.04**，达到提前无效界值；英国 MHRA 发布目录所列 2024 年 1 月 26 日函件记录 **1.038**，四舍五入也为 **1.04**。[EMA 第 141 页](https://www.ema.europa.eu/en/medicines/human/EPAR/exkivity)；[JCO 图 2A 及结果](https://ascopubs.org/doi/full/10.1200/JCO-24-01269)；[MHRA 给医疗专业人员的函件目录](https://www.gov.uk/drug-safety-update/letters-and-medicine-recalls-sent-to-healthcare-professionals-in-january-2024)。

## 版次与正对照

| 资料 | 对应内容 |
|---|---|
| EMA/787858/2022 第 11–12 页 | 2019 年 CHMP 对拟议的疗效期中分析提出异议，理由涉及 OS 数据成熟度及单向交叉带来的影响；第 12 页记载 2021 年 1 月 22 日方案修订 6 保留了这两项设计。|
| EMA/787858/2022 第 141、200 页 | 两处写法均为 159/318；第 141 页另列 127 人早期缓解界值。长报告官网首发于 2022 年 11 月 24 日。 |
| FDA NDA 215310 Administrative Correspondence，IND 126721 Ref 4448426 第 5–6 页、Ref 4706275 第 6 页 | 同一文件把计划招募 318 人和最少预计 227 个 PFS 事件区分，记录 **159 个 PFS 事件**的序贯分析。2020 年 11 月会议记录同时载有 FDA 对更早无效评估的建议。 |
| JCO 原刊与 ClinicalTrials.gov | 原刊期中为 354 人；[登记历史版 23](https://clinicaltrials.gov/study/NCT04129502?a=23&tab=history) 的估计招募 318 人，[现行登记](https://clinicaltrials.gov/study/NCT04129502) 的实际招募 354 人。JCO 的规划、实际和模型层级见[主报告](report-zh.md)。 |

[离线复算](supplement-ema-interim-verify.py)锁定版本和聚合数字。以 **227** 为预计事件数时，184 个实际事件占 **81.06%**；50.00%、70.04%、81.06% 各对应自己的分母和时点。

## 证据边界

EMA 异议针对拟议的疗效停试及其对 OS 的影响，不等于反对或否认后来执行的无效判断。该公示档是欧盟撤回上市申请的评估，英国函件是另一监管时间线。EMA 的 50% 写法与原文的计划招募人数对应，不能据此断定分析实现把 318 用作预计 PFS 事件总数。早期 15% 是 EMA 对界值的描述，公开段落没有给出逐臂缓解数、确切的界值运算形式或未公布方案全文。后续确认缓解和 PFS 取自不同评估定义与截点。这些事实用于核查版本与参数，不用于认定研究不端或提供个体医疗建议。
