# 第十二轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与证据 |
|---|---|---|
| 全国癌症登记与传播 | 2022 全国死亡 257.42 万，城乡合计 257.40 万，超出显示舍入边界。中文摘要第五与同一估算人数排序不同，中美比较英译切换了三项国别；下游另见人数列抄为百分数。 | [登记原刊](https://rs.yiigle.com/cmaid/1495403) · [报告](national-cancer-estimates/report-zh.md) · [复算](national-cancer-estimates/results.json) |
| 骨肉瘤 AHA1 预后 | AHA1 预后表的点估计及区间 1.533（1.303–1.805）与早年英国就医距离逻辑回归表一行逐位相同。若变量按主文高低表达二分，标准模型方差无法达到刊载区间的精度。 | [骨肉瘤原刊](https://doi.org/10.1038/s41392-020-00387-1) · [英国原表](https://link.springer.com/article/10.1186/1471-2458-9-78/tables/2) · [报告](aha1-cox-signature/report-zh.md) · [复算](aha1-cox-signature/results.json) |
| GPB 肺腺癌 35 基因模型 | 两个所列训练系列共享 100 份原始 CEL，8 份芯片的病理标签随来源变化。Aichi 有符号的对数值需明确合并规则；对数尺度复算与原刊三项比较及 Cox 结果吻合。 | [原刊](https://doi.org/10.1016/j.gpb.2019.02.003) · [报告](gpb-adc-source-audit/report-zh.md) · [原芯片复算](gpb-adc-source-audit/overlap-results.json) |
| 卒中后认知障碍调查与指南 | 190 项回归中 66 项的印刷 P 值与 95% CI 判定相反。国内指南引文的一分之三对应五年内痴呆，广义指标另列；78.7% 对应特定时间窗的一次量表筛查。 | [原刊](https://doi.org/10.1016/j.lanwpc.2023.100687) · [报告](stroke-cognition/report-zh.md) · [复算](stroke-cognition/he-results.json) |
| 国内卒中康复 MoCA | 同一治疗后 MoCA 组间比较正文 t=22.373、表中 t=8.976；按组均值和 SD 得 t=8.97606。整数总分条件下另见四格的取整/方差边界。 | [原刊](https://doi.org/10.3969/j.issn.2096-5516.2026.02.008) · [分案](stroke-cognition/rehab-zh.md) · [复算](stroke-cognition/yang-results.json) |
| 广东鼻咽癌 PRO-NPC-001 | 最终表三种绝对率的千人年标签与同表事件数呈约百倍尺度差，期中原文用十万人年。国内综述另见十倍单位差；八年诊断两套分母和指标分别可复算。 | [最终原刊](https://doi.org/10.1200/JCO.23.01296) · [报告](pro-npc-001/report-zh.md) · [证据](pro-npc-001/evidence.json) |
| CGGA 胶质瘤验证谱系 | 训练 CGGA325 和验证 CGGA301 共享 84 个公开样本编号；用固定八基因公式剔除同号后，验证 C 从 .7094 降为 .6672，生存分层信号仍在。另有一篇论文将两组明示为零交叠。 | [国内原刊](https://doi.org/10.1016/j.ncrna.2024.02.003) · [报告](cgga-validation-lineage/report.md) · [复算](cgga-validation-lineage/results.json) |

## 证据边界

各案分别给出原件和数值推导。数值重合、报告不一致或条件性模型界不单独证明研究者意图。
