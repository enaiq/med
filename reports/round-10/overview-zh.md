# 第十轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与仓库复核 |
|---|---|---|
| CLEAR-C 与中国专家建议 | 引用前瞻试验时写灵敏度 95.5%；前瞻原刊为 171/186＝91.94%，追加回顾确诊病例后才得 578/605＝95.54%。来源分组和三项其他统计量均可复算。 | [原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10422070/) · [分案](clear-c/report-zh.md) · [复算](clear-c/evidence.json) |
| TARGET-C 三轮结直肠筛查 | 两种刊载模型在相同人数和事件数下给出 P=.037 和 .056；还核实方案界值、随机分配软件发布日期、FIT 受检分母及已印阈值单位。 | [中文原刊](https://doi.org/10.12290/xhyxzz.2022-0537) · [分案](target-c/report-zh.md) · [复算](target-c/evidence.json) |
| CanID 儿童肿瘤分型 | 临床测试 48 份中两份的病例已在训练出现，完整标本号不同。血液肿瘤仅计有输出时约 92%，全纳入的正确比例约 82%；另 7 个训练标签的审核使用过表达谱。 | [GPB 原刊](https://doi.org/10.1093/gpbjnl/qzaf122) · [分案](canid-clinical-donor/report-zh.md) · [复算](canid-clinical-donor/results.json) · [发行版补查](canid-clinical-donor/release-addendum-zh.md) |
| 中国认知筛查量表及阈值传播 | 同一尿酸折点的效应摘要为 .43，正文及表为 .53，三处样本量不同。同一研究的统一切点比原分层多筛阳性 2,216 人；两份国内文献沿用 CHARLS 分析子样本的 22.24%。 | [原刊](https://doi.org/10.1186/s12883-026-05044-8) · [分案](cmms-classification/report-zh.md) · [复算](cmms-classification/results.json) |
| 肝癌 7-miRNA 及三版国家指南 | 86.1%／76.8% 对应 36 例 BCLC 0 期与对照；全验证组另有统计；全验证刊为 81.8%／83.5%。三版所称 AFP 阴性来自原文 <400 ng/mL 亚组；另有把 AUC .941 写成正确率的转引。 | [Zhou 原试验](https://doi.org/10.1200/JCO.2011.38.2697) · [分案](hcc-mirna-provenance/report-zh.md) · [复算](hcc-mirna-provenance/results.json) |
| 宫颈 DNA 倍体筛查 | 联合 HPV16/18 的约登指数刊为 97.4%，原格为 68.8%，97.4% 恰等于以阴性预测值替代特异度；8 个二值 AUC 均按原格复算，另有特异度区间复制。 | [TCR 原表](https://tcr.amegroups.org/article/view/98068/html#t2) · [分案](cervical-ploidy-table/report-zh.md) · [复算](cervical-ploidy-table/results.json) |
| 卵巢癌图示模型来源 | 图 7 铂耐药材料所用 C13* 的公开参考谱归于宫颈癌；另一篇图 5、图 6 的 HO8910 归于 HeLa 谱系，同一肺转移实验分别写每组 6 和 8。实际批次仍需原鉴定。 | [STTT 原图](https://www.nature.com/articles/s41392-022-01131-7/figures/7) · [分案](ovarian-model-provenance/report-zh.md) · [复算](ovarian-model-provenance/results.json) |
| 膀胱癌 Lund 队列 | 中国期刊摘要列 308；原公开 224 例、25 次疾病特异死亡可复得 7 行多因素的 28 个数字。国际对照的 130 个所谓独立测试与训练共 85 个病例键；冻结分数剔除后 C 为 .573（全体 .751）。 | [国内原文](https://doi.org/10.3877/cma.j.issn.1674-3253.2024.02.003) · [分案](bladder-cohort-reuse/report-zh.md) · [国内复算](bladder-cohort-reuse/domestic-results.json) |

## 证据边界

前瞻与追加确诊人群是不同组成；公开数值只用于核对其引用和分母。

病例与标本为不同层级；有输出的条件准确率与全部病例的正确比例是不同估计。横断面筛查率及阈值复算不等于临床诊断率。

指南及商业传播按出处的目标人群、截止点和统计量对照；工作点正确率与 ROC 曲线下面积分别解释。

膀胱癌的固定评分除重改变了病例构成，不能把两个性能点之差直接解释为复用的因果效应。
