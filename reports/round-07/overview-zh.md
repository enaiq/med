# 第七轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与仓库复核 |
|---|---|---|
| 阿尔茨海默病脑区置换检验 | 按原文所述的共同置换最大值方法，两张补表的 16 个变量均出现校正 P 值反序，共 2,755 对。按同样排序方式，未校正 P 的 85,696 个配对均相容。 | [原刊](https://doi.org/10.1186/s40035-026-00603-y) · [分案](ad-ei-permutation/report-zh.md) · [复算](ad-ei-permutation/results.json) |
| 西妥昔单抗 β 结直肠癌Ⅲ期 | 企业医保申报表把二线试验 14 个数字列入一线栏。原刊一线 ORR 的数字对应 233/227，表头为 FAS 257/248；二线对照 ORR 的区间刊为 8.1%–8.9%，按 21/164 得 8.10%–18.91%。 | [医保公示原表](https://www.nhsa.gov.cn/attach/Ypsn2024/YPSW202400195/YPSW202400195.pdf#page=5) · [分案](cetuximab-beta/report-zh.md) · [复算](cetuximab-beta/evidence.json) |
| SILCODE p-tau217 与国内指南 | 附表与原图的 BNT、VFT 系数整行互换；177 格 BH 校正仅四格异常，调整两个结局的归属后全相容。同一主阈值下 CU 的阳性检出为 29/48。国内指南另引天津研究的临床分组 ROC。 | [原文图2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13239176.1/PMC13239176.1.pdf#page=6) · [分案](silcode-ptau217/report-zh.md) · [复算](silcode-ptau217/results.json) |
| 肺癌公开队列来源 | TCR 将肺鳞癌队列写成 GSE7477，GSE74777 复现图 4F 的 HR 和区间。国际对照 PSMD12 中，按公开标签重建的验证集与发现集共享 86/116 例；新增组只有两例脑转移。 | [TCR 原刊](https://tcr.amegroups.org/article/view/127807/html) · [分案](lung-validation/report-zh.md) · [复算](lung-validation/hif1a-results.json) |
| 国家癌症登记统计及转引 | 摘要并列 2022 新发与死亡及 2021 DALY；国家癌症中心论文把发病排序写成患病排序；国际下游正文 8 个百分数对应万例数，10 个百分数合计 250.43%，原表合计 77.81%。 | [原始登记分析](https://doi.org/10.1002/cac2.12627) · [分案](cancer-burden-provenance/report-zh.md) · [复算](cancer-burden-provenance/results.json) |

## 证据边界

本文比对的是公开申报文本和刊载的统计口径，不据此判断作者或申报者动机；临床分析的实际删失及分组记录需从原材料核定。

脑区检验以每个家族使用共同的最大值分布及刊载统计量为前提；区域特异换算及其影响需原始程序核定。

ROC 去重和分层比较受各组病例规模限制。国家登记核查以各来源的统计定义、年份和公开汇总表为准。
