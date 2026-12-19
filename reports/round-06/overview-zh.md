# 第六轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与仓库复核 |
|---|---|---|
| 中文 MoCA-B 验证及共识 | 以刊载总人数和 27 格 ROC 比率枚举，正常对照的唯一相容分层为 102／265／153，MCI 为 107／368／188，附表 S2 分别列 82／285／153 与 96／379／188。合并轻度与中度 AD 的分母重现 9/9 格敏感度，仅用轻度者重现 1/9 格。2025 年共识正文与表 2 对初中教育给出的 MCI 阈值分别为 ≤22 和 ≤19。 | [原文附表](https://pmc-oa-opendata.s3.amazonaws.com/PMC6110265.1/PMC6110265.1.pdf#page=7) · [分案](moca-basic-cohort/report-zh.md) · [复算](moca-basic-cohort/results.json) |
| MoCA-B 下游综述与整组记忆分项 | 2023 年综述森林图按原文 S2 分母录入四格，异于 S3 比率在全组总人数下的唯一整数复算。使用复算值替换后，合并敏感度增加约 0.017 个百分点，合并特异度下降约 0.098 个百分点；另有 S1 正常对照记忆分项标准差 6.63，S2 合并取整区间为 3.580–3.684。 | [综述原图](https://pmc-oa-opendata.s3.amazonaws.com/PMC10578337.1/adr-7-adr230024-g003.jpg) · [补证](moca-basic-cohort/followup/followup-zh.md) · [复算](moca-basic-cohort/followup/forest-results.json) |
| 胰腺癌 CD8⁺ T 细胞标记补表 | 两个细胞簇的 15 个同名基因，三项表达与检测率字段 45/45 相同，原始与校正 P 值共 30 个均改变。43 张表的 903 对比较仅该对出现同基因三字段完全相等。条件性复算的 36 项检出总数区间分离全部见于第 2 簇的比较。 | [出版社原文](https://doi.org/10.1038/s41421-021-00271-4) · [分案](pdac-tcell-markers/report-zh.md) · [复算](pdac-tcell-markers/results.json) · [计数补证](pdac-tcell-markers/addendum-zh.md) · [外部方法对照](pdac-tcell-markers/calibration-zh.md) |
| 胃癌国家指南跨版本 | 两次英译将胃蛋白酶原两项检查由交集改为并集；三个英文版次将 WHO 部分缓解的 ≥50% 写为至多 50%。内镜病理对恰好 500 μm 的中英归类有三种。 | [国家发布件](https://www.nhc.gov.cn/yzygj/c100068/202204/0c1f7d3aca0545abbeb02030ce255930.shtml) · [分案](gastric-guideline-rules/report-zh.md) · [复算](gastric-guideline-rules/results.json) · [原队列实测对照](gastric-guideline-rules/kitahara-followup-zh.md) |
| AURKA–DROSHA 乳腺癌研究图源 | 图 3o 所引 GEO 的 6 个人源样本均为 HEK293T；图文标为人脑。图 3b 蓝轨标 input，所引 GEO 的对照为 IgG；原刊蓝轨对齐交并比 0.952，同窗红轨 0.358。 | [出版社原图](https://www.nature.com/articles/s41422-020-00397-2/figures/3) · [分案](aurka-drosha-geo/report-zh.md) · [复算](aurka-drosha-geo/results.json) |
| 小细胞肺癌一线试验与安全性荟萃 | 同一张荟萃安全表列三种事件归因；索卡佐利单抗对照写 187/248，原试验安全集为 187/247。会议称 ITT，终稿 OS 采用 FAS；原刊两处随访数字采用的口径需分别标注。 | [荟萃原表](https://tcr.amegroups.org/article/view/103237/html) · [分案](socazolimab/report-zh.md) · [复算输入](socazolimab/evidence.json) |
| 食管鳞癌放疗试验及转引 | 同刊综述所列独立试验剂量为 61.6/50.4 Gy，原试验为 60/50 Gy；同刊两表的两组 OS、PFS 中位数倒序。另一 31 中心试验的 PFS 将未记录进展的死亡作删失，毒性 11 人（1.95%）对应 FAS 564；全随机 588 对应 1.87%。 | [原试验](https://doi.org/10.1002/cac2.12601) · [分案](escc-dose-field/report-zh.md) · [复算输入](escc-dose-field/evidence.json) |
| 骨肉瘤 AIDPI 国际对照（上海机构参与合作期刊） | 53 对不同 GEO 编号对应同一底层测量。按原文自 84 条活检取 82 条的口径，测试至少 51 条来自训练数据；该测试集同时用于 101 种模型排名。中国专利公开申请复述同一评估。 | [期刊原文](https://doi.org/10.1002/ctm2.1586) · [分案](osteosarcoma-aidpi/report-zh.md) · [复算](osteosarcoma-aidpi/results.json) |

## 证据边界

整数枚举以公开总数、正常取整和组内共同分母为前提；个体数据与实际分析方式须由原始记录判定。共识阈值对比限于刊行版本。

胰腺癌补表的结果限于数值与标签对应，实际生成环节须由原分析记录确定。

指南核查只对应所列条文及输入；图轨的局部相似性无法唯一判定作图记录；荟萃刊载表和实际合并输入应分别核定。

骨肉瘤测试下界基于刊载的数据来源与入组规模，实际逐例划分及去重后的预测指标尚须原分析文件。
