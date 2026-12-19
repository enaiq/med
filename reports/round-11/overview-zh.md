# 第十一轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与仓库复核 |
|---|---|---|
| StateNet 细胞系识别基准 | BioCode 与 GitHub 归档的 9 个文件逐字节一致；公开代码在五折循环间保留同一模型和优化器；若沿该路径继续，后四折验证细胞已进入第一折训练。发表的 200 项准确率均对应全量分母，和公开默认试跑分母分开。 | [原刊](https://doi.org/10.1093/gpbjnl/qzaf123) · [分案](statenet-sequential-folds/report-zh.md) · [数字复算](statenet-sequential-folds/table-checks.json) · [双归档校验](statenet-sequential-folds/archive-checks.json) · [样本范围与身份映射](statenet-sequential-folds/sample-scope-zh.md) |
| 肾癌干细胞限制稀释 | 图 1J 左侧无瘤率约为五分率，和六只的分母网格分开；按左侧重建的两个突变组频率低于右图柱高。图 1L 须线与补表病例用时范围分开。 | [原刊](https://doi.org/10.1038/cr.2016.150) · [报告](renal-stem-cell-endpoints/report-zh.md) · [数字复算](renal-stem-cell-endpoints/results.json) |
| SCABI/RCP 血浆指标 | 固定阈值与重新择阈结果分开；按原图整数，同队列比值特异性从 42/51 到 44/51 的精确配对 P ≥.50。FDA 三分类与研究的二分参照分开。 | [原刊](https://doi.org/10.1002/alz.14536) · [报告](scabi-rcp/report-zh.md) · [复算](scabi-rcp/results.json) |

## 证据边界

报告分别界定公开代码、刊载图表、注册定义与原始运行记录的范围；技术或统计差异本身不判定研究者意图。
