# 第十一轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与仓库复核 |
|---|---|---|
| StateNet 细胞系识别基准 | BioCode 与 GitHub 归档的 9 个文件逐字节一致；公开代码在五折循环间保留同一模型和优化器；若沿该路径继续，后四折验证细胞已进入第一折训练。发表的 200 项准确率均对应全量分母，和公开默认试跑分母分开。 | [原刊](https://doi.org/10.1093/gpbjnl/qzaf123) · [分案](statenet-sequential-folds/report-zh.md) · [数字复算](statenet-sequential-folds/table-checks.json) · [双归档校验](statenet-sequential-folds/archive-checks.json) · [样本范围与身份映射](statenet-sequential-folds/sample-scope-zh.md) · [临床分母](statenet-sequential-folds/clinical-units-zh.md) |
| 肾癌干细胞限制稀释 | 图 1J 左侧无瘤率约为五分率，和六只的分母网格分开；按左侧重建的两个突变组频率低于右图柱高。图 1L 须线与补表病例用时范围分开。 | [原刊](https://doi.org/10.1038/cr.2016.150) · [报告](renal-stem-cell-endpoints/report-zh.md) · [数字复算](renal-stem-cell-endpoints/results.json) |
| SCABI/RCP 血浆指标 | 固定阈值与重新择阈结果分开；按原图整数，同队列比值特异性从 42/51 到 44/51 的精确配对 P ≥.50。FDA 三分类与研究的二分参照分开。 | [原刊](https://doi.org/10.1002/alz.14536) · [报告](scabi-rcp/report-zh.md) · [复算](scabi-rcp/results.json) |
| 七中心上消化道筛查 | 并发症区间比较的刊载 P<.001，按公开受检人数及事件总数复算得 Fisher P=.202；随刊方案的问卷主分析在结果论文列为辅助分析。非高发区按方案的两处人数差 38。 | [基线](https://doi.org/10.1186/s12876-020-01517-3) · [随访](https://doi.org/10.1053/j.gastro.2024.11.025) · [报告](upper-gi-7center/report-zh.md) |
| ESECC 国内传播 | 同为 HR=.70 的发病及死因别死亡在原表分别 P=.03 和 .14；机构发布与 CACA 指南第 984 页将两项均称显著。学科报告沿用早期登记的 40 岁，而 JCO 报告实际为 45 岁起纳。 | [原刊](https://doi.org/10.1200/JCO.23.01284) · [报告](esecc/report-zh.md) |
| 胃癌外部验证 | ACRG 两套验证共用全部 300 人，16,402,500 个表达格相同；切换一个 APOA1 探针复得两套分数和六项 AUC。Yonsei 的 357 人验证集完整包含于另一验证集。华中科大原刊把同一批 45 人的 AUC .990 分别标作训练和测试表现。 | [Sci Rep](https://doi.org/10.1038/s41598-026-47456-z) · [国内原刊](https://doi.org/10.3870/j.issn.1672-0741.25.01.008) · [报告](gastric-public-validation/report-zh.md) · [复算](gastric-public-validation/results.json) |
| 乳腺癌 HER2 | 2022 国家指南正文和附件的 FISH 边界有三种可复现差异；浙江队列复计栏与正文的两例分类分开。全国质评示意图列 14/16 项，最低分与总频数仍能复算。 | [卫健委原件](https://www.nhc.gov.cn/cms-search/downFiles/c001a73dfefc4ace889a1ea6e0230865.pdf) · [报告](breast-her2-provenance/report-zh.md) · [复算](breast-her2-provenance/results.json) |
| 肾癌 DBT 图版 | 图 1D 至少有 14 条分离连线；两种芯片共享同一批 10 对组织。两个探针重建多数原图轨迹；唯一升高配对在原图预计标记处为空。逐患者复算仍得到整体下降。 | [原刊](https://doi.org/10.1002/cac2.12413) · [报告](renal-dbt-geo/report-zh.md) · [复算](renal-dbt-geo/results.json) |

## 证据边界

报告分别界定公开代码、刊载图表、注册定义与原始运行记录的范围；技术或统计差异本身不判定研究者意图。
