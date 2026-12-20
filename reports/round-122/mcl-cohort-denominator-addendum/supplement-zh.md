# 套细胞淋巴瘤补证：2023 母队列的维持人数与图文 P 值

## 已核实的问题

1. **同一 2023 年研究作四种维持方案的 PFS 比较，Results §3.4 给 P＝0.520，Figure 4C 图内给 P＝0.54。** 相邻 OS Figure 4D 与正文分别是 0.27、0.270，显示精度可以相合。两个 PFS 刊值在各自末位舍入范围上分离。[Cancer Medicine 原刊，Figure 4C–D、Results §3.4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10315753/)。
2. **该文三个维持人数为正文总量 309、正文四种方案之和 308、补表2单因素模型的维持者 306。** 后一份国内报告中，维持者总数和四组计数都闭合为 309。两文的母队列均报 693 人、19 家医院及相同诊断时段，维持者 5 年 PFS/OS 均为 53.6%/82.7%。[2023 Results §3.2、§3.4、Supplementary Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10315753/)；[2024 Methods、Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11388122/)。

## 印值对照

| 来源及分析位置 | 维持人数或分组 | 保留口径 |
|---|---:|---|
| 2023，Results §3.2 总量 | 309 | 693 人的首次治疗记录 |
| 2023，Results §3.2 四方案 | 151＋43＋47＋67＝308 | 利妥昔单抗／来那度胺／伊布替尼／IR 或 R² |
| 2023，Supplementary Table 2 | 306 维持＋387 未维持＝693 | 整体单因素 Cox，“曾维持”相对“未维持” |
| 2024，Methods 与表1 | 152＋43＋47＋67＝309 | 后续的维持治疗子集，第三组写作 BTKi |

2023 Figure 4C/D 标记四种方案，图版提供曲线及 P 标签；人数以上各文字表项单列。2023 随访截止写 2021‑06，所报 222 例死亡属于全部 693 人；2024 的随访写至 2022‑01，表2属于 309 位维持治疗者。[2023 原刊 Methods、Results §3.4、Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10315753/)；[2024 原刊](https://pmc.ncbi.nlm.nih.gov/articles/PMC11388122/)。

**阿糖胞苷作为独立对照。** 2023 结果正文说高剂量组 222 人；同文 Supplementary Table 2 是 223 用药＋470 未用＝693；Figure 3C/D 对应段的两个高剂量分层 51（移植）＋172（未移植）亦合 223。该补表按已用作参照，未用的单因素 OS HR 为 3.33（2.27–4.90）；2024 维持子集的多因素表中同名条目印 0.365（0.140–0.950）。样本、随访窗口与单/多因素分开看，2023 有显式参照，2024 表的问题见[同轮主件](../mcl-maintenance-shine-triangle/report-zh.md)。[2023 §3.2、§3.4 及 Supplementary Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10315753/)；[2024 Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11388122/)。

## 复验与解释边界

`python3 verify.py` 复算人数与 P 显示区间，公开印值见 [aggregate.json](aggregate.json)。Figure 4 的图内小数以正式刊图目验，正文与补表用正式文字。检索 DOI 与 .520／.54、勘误及公开索引，未见为该对图文数专设的更正。各来源是同一研究的不同报告层或同团队后续报告；分析编码、差额记录和实际时间零点仍待原输出，图版 P 与正文 P 的差不改变这两项印值在通常 0.05 下的判读。不同模型的 HR 方向差本身不证明某一图表的真实编码或研究意图。
