# 第六轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与仓库复核 |
|---|---|---|
| 中文 MoCA-B 验证及共识 | 以刊载总人数和 27 格 ROC 比率枚举，正常对照的唯一相容分层为 102／265／153，MCI 为 107／368／188，附表 S2 分别列 82／285／153 与 96／379／188。合并轻度与中度 AD 的分母重现 9/9 格敏感度，仅用轻度者重现 1/9 格。2025 年共识正文与表 2 对初中教育给出的 MCI 阈值分别为 ≤22 和 ≤19。 | [原文附表](https://pmc-oa-opendata.s3.amazonaws.com/PMC6110265.1/PMC6110265.1.pdf#page=7) · [分案](moca-basic-cohort/report-zh.md) · [复算](moca-basic-cohort/results.json) |
| MoCA-B 下游综述与整组记忆分项 | 2023 年综述森林图按原文 S2 分母录入四格，异于 S3 比率在全组总人数下的唯一整数复算。使用复算值替换后，合并敏感度增加约 0.017 个百分点，合并特异度下降约 0.098 个百分点；另有 S1 正常对照记忆分项标准差 6.63，S2 合并取整区间为 3.580–3.684。 | [综述原图](https://pmc-oa-opendata.s3.amazonaws.com/PMC10578337.1/adr-7-adr230024-g003.jpg) · [补证](moca-basic-cohort/followup/followup-zh.md) · [复算](moca-basic-cohort/followup/forest-results.json) |
| 胰腺癌 CD8⁺ T 细胞标记补表 | 两个细胞簇的 15 个同名基因，三项表达与检测率字段 45/45 相同，原始与校正 P 值共 30 个均改变。43 张表的 903 对比较仅该对出现同基因三字段完全相等。条件性复算的 36 项检出总数区间分离全部见于第 2 簇的比较。 | [出版社原文](https://doi.org/10.1038/s41421-021-00271-4) · [分案](pdac-tcell-markers/report-zh.md) · [复算](pdac-tcell-markers/results.json) · [计数补证](pdac-tcell-markers/addendum-zh.md) |

## 证据边界

整数枚举以公开总数、正常取整和组内共同分母为前提；个体数据与实际分析方式须由原始记录判定。共识阈值对比限于刊行版本。

胰腺癌补表的结果限于数值与标签对应，实际生成环节须由原分析记录确定。
