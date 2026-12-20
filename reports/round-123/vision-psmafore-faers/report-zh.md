# ¹⁷⁷Lu‑PSMA‑617 药物警戒：国内归属、报告背景与公式

## 已核实的问题

1. **《中华泌尿外科杂志》2025 共识把 6,266 份报告归给“FDA 的一项”研究；同段引文中，报告 6,266 份的文献 [25] 署名机构是天津医科大学总医院和天津医科大学第二医院。** 美国 FDA 提供 FAERS 数据库，Wu 等进行分析。共识把分析描述为校正疾病和其他药物；原文方法将同期用于 mCRPC 治疗的药物报告选为比较背景，Table 6 各项直接使用两行报告计数（6,266 与 73,697）。[共识印页483及印页492文献25](https://doi.org/10.3760/cma.j.cn112330-20250603-00229)；[原刊署名、Methods、Table 6](https://www.nature.com/articles/s41598-024-77889-3)。
2. **该共识概括为仅观察到临床研究范围内的安全性信号；其引文在更换报告背景后，仍明确列出三项满足判定标准的 MedDRA 首选术语（PT）。** 其中 **Full blood count decreased** 在原文同时被列为有待关注的额外首选术语；另两个为 **General physical health deterioration** 与 **Laboratory test abnormal**，作者在全报告比较里将后两类与既往临床报道对应。[共识印页483](https://doi.org/10.3760/cma.j.cn112330-20250603-00229)；[原刊摘要及 Tables 5–6](https://www.nature.com/articles/s41598-024-77889-3)。
3. **Wu 等的 Table 2 与 Table 6 给出两种可区分的 PRR 区间。** 例如全身状况恶化的点值 **26.17** 一致；照 Table 2 所印 PRR 公式得 **23.74–28.84**，Table 6 印 **23.93–28.61**，后者由两报告比例的对数比方差重建。四行的 Table 6 PRR 与 ROR 及其区间均按该配对复得。[原刊 Tables 1–2、6](https://www.nature.com/articles/s41598-024-77889-3)。

## 公开计数与正对照

两列分子分别为目标药报告及 mCRPC 背景报告中，归入该术语的份数。每行对应同一报告总体，术语可以共现。原表的报告比值比（ROR）与报告比例比（PRR）由表内四格逐项计算。

| Table 6 术语 | 两组分子／报告数 | ROR（95% CI） | PRR（95% CI） | 照 Table 2 打印的 PRR 区间 |
|---|---|---|---|---|
| General disorders and administration site conditions（器官系统类） | 5,463／6,266；29,815／73,697 | 10.01（9.28–10.80） | 2.16（2.13–2.18） | 2.00–2.32 |
| Full blood count decreased | 35／6,266；189／73,697 | 2.18（1.52–3.14） | 2.18（1.52–3.12） | 1.52–3.13 |
| General physical health deterioration | 1,435／6,266；645／73,697 | 33.64（30.52–37.08） | 26.17（23.93–28.61） | 23.74–28.84 |
| Laboratory test abnormal | 170／6,266；368／73,697 | 5.56（4.62–6.68） | 5.43（4.54–6.50） | 4.52–6.53 |

表 2 给 ROR、PRR 同用平方根内 `1/a+1/b+1/c+1/d`。以同一表的四格定义，用 `1/a−1/(a+b)+1/c−1/(c+d)` 作 PRR 对数方差，四组区间全部闭合；原文 ROR 用前式也全部闭合。上表两套区间的 PRR 下限都高于 1。

## 复验边界

[evidence.json](evidence.json) 仅收正式落地及期刊所刊汇总。运行 `python3 verify.py` 可离线逐行重建 ROR、PRR 与两套区间。按两篇 DOI、表号、23.74 及勘误关键词作公开限定检索，未见同一数字差的勘误。表格吻合只定位可重建的方差口径，不反推软件实现。更换比较药物背景与患者级多变量校正有别；报告术语可能与既知临床现象重叠。上述报告不对称是筛查信号，不能据此确立新毒性、药物因果或发病率。[FDA 报告系统的解释边界](https://www.fda.gov/drugs/fda-adverse-event-monitoring-system-aems/fda-adverse-event-monitoring-system-aems-public-dashboard)。
