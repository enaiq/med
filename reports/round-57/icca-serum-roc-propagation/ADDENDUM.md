# R57 附录：既有肝内胆管癌病例进入后续分型及血清 ROC

1. **后续研究的 536 条队列记录中，Fu-iCCA 与 HRA004766 两栏有八组同一病例谱系。** [表 S4A](https://pmc-oa-opendata.s3.amazonaws.com/PMC13130669.1/mmc5.xlsx) 四队列名单分别为 `255＋116＋84＋81＝536`。将主案已经核实的九组分子谱系连接到两份分型名单，八组两栏均有条目，另一组只在 HRA004766 栏。仅扣除这八组，536 条记录对应的不同病例谱系至多 528 个。八组的炎症型 SI／其余标签 8/8 一致，五分类标签 5/8 一致。
2. **按公开表重建的图 7G 两种血清 ROC 均含共同谱系。** 按 [表 S4A](https://pmc-oa-opendata.s3.amazonaws.com/PMC13130669.1/mmc5.xlsx) 的 SI 标签、两篇原刊的术前化验值和 [表 S7I](https://pmc-oa-opendata.s3.amazonaws.com/PMC13130669.1/mmc8.xlsx) 的四个阈值重算：Fu 两个指标均使用 255 条，含 8 条共同谱系；HRA 两个指标均使用 112 条，分别含 7 条共同谱系。两指标各有 7 组两侧均有可用数值，其原血清分数各 7/7 相同。重建的四组敏感度、特异度和置信区间与表 S7I 舍入一致。四个 AUC 中三项按三位小数复得，HRA CEA 的重建值与正文差 `.000719`。

| 来源／指标 | 正文 AUC | 同表重建 AUC | 从该侧去除已识别共同谱系后的 AUC |
|---|---:|---:|---:|
| Fu-iCCA／CEA | .773 | .772934 | .764911 |
| Fu-iCCA／CA19-9 | .797 | .797143 | .811658 |
| HRA004766／CEA | .836 | .836719 | .826504 |
| HRA004766／CA19-9 | .700 | .700000 | .728858 |

## 来源和方法

[*Robust transcriptomic hallmarks targeting intratumor heterogeneity in intrahepatic cholangiocarcinoma*](https://pmc.ncbi.nlm.nih.gov/articles/PMC13130669/)，*Cell Reports Medicine*，2026，DOI `10.1016/j.xcrm.2026.102708`。新论文的关键资源表分别将 Fu-iCCA 指向 Dong、HRA004766 指向 Liu。主案的两份首发血清表来源和分子谱系判定见[主报告](../icca-dong-validation-overlap/REPORT.md)。本附录在两份表的各自原编号体系内连接 S4A 和首发临床表，之后统计同一谱系在两栏是否均出现；输出为聚合计数。

以 SI 为阳性，其余为阴性；解析千分位和全角字符，主复算用已印检出限代入区间型数字，保留缺失，平局记半。分别在原表打印的 `>3.35`、`>99.9`、`>3.15`、`>138.2` 阈值计算真阳性/真阴性，并以 Wilson 95% 区间复核；阈值和浓度单位沿用原表。Fu 两指标的有效阳性/阴性人数为 70/185，HRA 为 32/80。换一种限值代入方式的 AUC 保留于 JSON 作对照。

运行 `python verify-addon.py`；它从 [sources-addon.json](sources-addon.json) 和主报告源清单验证正式附件，输出 [聚合结果](results-addon.json)。本地已有原件时可加 `--offline --cache MAIN --downstream-cache FOLLOWUP`。

## 界限

528 是扣除已证交集后的上限，不是对其余两库或所有样本独立性的证明。去重情景固定已发表亚型、原血清值和各自阈值，逐来源分别排除共享谱系，表示敏感性，不是反推作者实际程序或再训练所得成绩。图 7D/E 的 209 例免疫组化验证是另一个分析，本附录未核其病例独立性。该证据不推断原因、意图或临床使用结论。
