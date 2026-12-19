# 第十一轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与仓库复核 |
|---|---|---|
| StateNet 细胞系识别基准 | BioCode 与 GitHub 归档的 9 个文件逐字节一致；公开代码在五折循环间保留同一模型和优化器；若沿该路径继续，后四折验证细胞已进入第一折训练。发表的 200 项准确率均对应全量分母，和公开默认试跑分母分开。 | [原刊](https://doi.org/10.1093/gpbjnl/qzaf123) · [分案](statenet-sequential-folds/report-zh.md) · [数字复算](statenet-sequential-folds/table-checks.json) · [双归档校验](statenet-sequential-folds/archive-checks.json) |

## 证据边界

公开代码、刊载日志和实际发表运行记录是不同证据；本核查仅据前两种。
