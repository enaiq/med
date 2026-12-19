# 卵巢癌 R15 补充：234 例同规模候选的结局复算

1. **公开临床记录可形成 234 例晚期有随访的验证候选。** [MD Anderson 文献复算附件](https://bioinformatics.mdanderson.org/Supplements/ResidualDisease/Reports/assembleTothillClinical.html) 整理 Tothill 原始论文补表，285 个 GEO GSM 与 GSE9891 矩阵逐一连接。FIGO III/IV 有 239 例；按正数总生存时长进一步筛为 234 例。
2. **固定能复现训练的原值阈值时，这 234 例为 190 高／44 低。** 本候选 log-rank P=0.019366；1、2、3 年 IPCW AUC 为 0.642860、0.637758、0.631685。刘等 §2.4 报 121 高／113 低、图 4A 印 P=0.0002529，图 4B 报 AUC 0.652、0.653、0.667。[国内原刊图 4](https://journal.gxmu.edu.cn/cn/article/pdf/preview/10.16190/j.cnki.45-1211/r.2023.05.017.pdf#page=6)

## 同一病例筛选、三种尺度

| 跨平台口径 | 高／低 | 事件（高／低） | log-rank P | 1／2／3 年 IPCW AUC |
|---|---:|---:|---:|---:|
| 公共原始 RMA，原值训练阈值 9.6917947338 | 190／44 | 95／15 | 0.019366 | 0.642860／0.637758／0.631685 |
| 共享训练集均值与标准差 | 139／95 | 75／35 | 0.006545 | 0.632381／0.638764／0.617690 |
| 各队列各自标准化 | 108／126 | 61／49 | 0.014504 | 0.637584／0.637697／0.622521 |

同附输出也列出所有正时长、恶性且正时长病例和仅状态 D 算事件时的对照。234 例候选的 110 个事件按公开表 Status D 或 D* 计，MosToDeath（月）除以 12。五基因系数、原始表达探针、训练结局口径和基准重现详见[主核查](README.md)。

临床成员直接读取 [MD Anderson 公开附件 ZIP](https://bioinformatics.mdanderson.org/Supplements/ResidualDisease/rDataObjects.zip) 的 `RDataObjects/tothillClinical.RData`，单成员 7,724 字节，SHA-256 `beab441f59dbd1cb752c93a670fcc8ae52460b04b9d582d87aa0f71773cb2d98`。复算脚本使用 HTTP Range 只取所需 ZIP 成员，检查 SHA-256 后解析 R XDR 数据，输出聚合数值：[verify-external.py](verify-external.py) · [external-results.json](external-results.json)。

## 边界

这一分组是事后提出的等规模、规则可复核的候选，原刊没有公布精确的 234 例名单，因此不能认定两者病例相同。IPCW 和原文 survivalROC 的估计量、公开临床表与可能的后续更新都可影响 AUC。这里的结果用于明确可重跑的阈值口径和所需的补充材料，而非判断作者原始计算的动机。
