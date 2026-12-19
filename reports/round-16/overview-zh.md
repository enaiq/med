# 第十六轮医学论文证据核查

## 已核实的问题

| 工作线 | 公开记录与复算 | 出处与证据 |
|---|---|---|
| 肺腺癌 LC-1000 | LPI 补表把复发列为 Yes 211／No 8，原曲线有 8 次可见复发下降。若图与表采用同一事件口径，其他亚型也超过按印刷计数推导的生存界。另复现治疗图的检验和 Cox 估计边界。 | [原刊](https://doi.org/10.1038/s41421-025-00863-4) · [报告](luad-relapse-labels/report-zh.md) · [原图复算](luad-relapse-labels/results.json) |
| Deconer 基准 | 同一张 PCC 表下，S7 的 83 项均由 Pearson 复现，S8 的 135 项均由 Spearman 在 .002 容差内复现。按题头的 Pearson 复算，PBMC 共有 27/635 个方法对顺序改变。 | [原刊](https://doi.org/10.1093/gpbjnl/qzaf009) · [报告](deconer-pcc-swap/report-zh.md) · [复算](deconer-pcc-swap/results.json) · [scTAPE 接口补查](deconer-pcc-swap/tape-interface-addendum-zh.md) |
| 低危甲状腺主动监测 | 年龄均值换回 23/62 的配对可复现总体 48.20±13.81；年龄二元 Cox 标准误 .017 与 23 个事件的条件下界 .417 分离。另核对 Kuma 远期终点和 ATA 推荐措辞。 | [国内原刊](https://doi.org/10.13201/j.issn.2096-7993.2025.09.007) · [报告](thyroid-active-surveillance/report-zh.md) · [复算](thyroid-active-surveillance/results.json) |
| 社区 MCI 数字筛查 | SCS 四项指标复得 111 阳性／140 阴性的混合比较；同人同总分的条件下，MCI 单组灵敏度为 71.25%–75.00%。其他工具的引用分别存在验证分母、教育边界与特异度差异。 | [国内共识](https://doi.org/10.3760/cma.j.issn.0254-9026.2025.03.002) · [报告](digital-mci-screening/report-zh.md) · [复算](digital-mci-screening/results.json) |
| 帕金森病脑脊液标志物 | 按 Ba 所印回归系数和有符号百分比公式，原例浓度差给 +0.90 个百分点，论文叙述为多下降 2.7 原始分；Guan 原图中位数与同图图注方向相反。 | [Ba 原刊](https://doi.org/10.1186/s40035-018-0129-5) · [报告](pd-biomarker-direction/report-zh.md) · [复算](pd-biomarker-direction/results.json) |
| TJDBPS01 胰十二指肠切除 | 随访表与三年风险图分别 529 和 510 人；限制平均生存的月份与正文叙述的方向分开。复发和辅助化疗的不同分母可用百分比与 P 值对账。 | [原刊](https://doi.org/10.1097/SLA.0000000000006149) · [报告](tjdbps01-pancreatic-surgery/report-zh.md) · [证据](tjdbps01-pancreatic-surgery/evidence.json) |
| 口腔癌公共队列谱系 | 两组公开数据库共有 97 份逐字节相同的原始芯片；另一外验图的两个晚期死亡阶跃超过公开口腔癌样本最长随访，落在口咽队列的事件时间附近。国内原刊泛头颈分母也有公开出处。 | [CTM 原刊](https://doi.org/10.1002/ctm2.70639) · [报告](oral-cohort-provenance/README.md) · [复算](oral-cohort-provenance/source-figure.json) |

## 证据边界

各分案区分逐项核验、条件性模型和公开记录所能支持的限度。
