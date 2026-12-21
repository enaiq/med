# REVEL：国内共识的 FDA 批准月份及年龄分母

## 核实的刊载差异

1. **中国共识把 REVEL 所涉肺癌用途的美国批准月份写为 2014 年 10 月，FDA 记录为 12 月 12 日。** [《中国肺癌杂志》2022 年老年晚期肺癌共识](https://pmc.ncbi.nlm.nih.gov/articles/PMC9244502/)“老年晚期NSCLC抗血管生成治疗”问题 1（L111）明写该月；[FDA 审评作者的正式报告](https://pubmed.ncbi.nlm.nih.gov/26446239/)把同一转移性非小细胞肺癌事项明确记为 **2014-12-12**，[Drugs@FDA 的 SUPPL‑7 动作行](https://www.accessdata.fda.gov/scripts/cder/daf/index.cfm?event=overview.process&ApplNo=125477)也记该日。
2. **共识的 38% 与 FDA 的联合组实际受治分母相符；全体随机分母另有 36.3%。** [同一共识段落](https://pmc.ncbi.nlm.nih.gov/articles/PMC9244502/)把“38%为年龄≥65岁的患者”接在研究中位年龄 62 岁之后。[FDA 说明 §8.5](https://www.accessdata.fda.gov/drugsatfda_docs/label/2025/125477s051lbl.pdf#page=17)明确把 **237／627＝37.8%** 列在联合组实际受治者中，按整百分比为 **38%**。[REVEL 作者年龄分析](https://pubmed.ncbi.nlm.nih.gov/29373274/)将随机两臂中年龄≥65 岁者列为 **237／628** 与 **218／625**；合并为 **455／1253＝36.3%**，按整百分比为 36%。

## 引文与版本

共识［59］（L498）实际指向 [Garon 等 2014 年 Lancet 首报](https://pubmed.ncbi.nlm.nih.gov/24933332/)，即 **NCT01168973**，随机两臂 628／625，安全集 627／618。共识同段写“该研究虽未单独分析”老年耐受性；该句所指 2014 年首报与 [2018 年同试验作者论文](https://pubmed.ncbi.nlm.nih.gov/29373274/)是两份资料。后者以 65 岁划分，并报告年龄组的不良事件比较。复算见 `verify_revel.py`，书目和定位见 `evidence.json`。

## 范围与限制

共识原句也可理解为仅指联合组；38% 对该分母成立。2018 年年龄报告用于区分已刊资料的时间与范围，本次未把它回填到 2014 年首报。固定库 R130 的 RAINBOW 与 R248 的 LUME‑Lung 1 为其他试验，R247 的同一共识为其他段落。批准日期只对应历史美国肺癌事项；报告不判断编纂来源、临床影响或研究行为。
