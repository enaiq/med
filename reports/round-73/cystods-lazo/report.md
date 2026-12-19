# 膀胱镜 CystoDS：Lazo 外验的指标分母与公开图库标签

## 核实事项

1. **[表 3](https://www.nature.com/articles/s41597-026-06887-z.pdf)四个模型标为同一个 Lazo 外部测试；逐行指标反算出两组分离的真实 ROI 比例。** ResNet 与 Swin 分别约 **46.33%–46.58%**、**46.09%–46.56%**；ResNeXt 与 HRNet 分别约 **71.24%–71.53%**、**71.16%–71.36%**。对照：发布的 219 张内部测试中，四行各有唯一整数解，四解共同使用 **130 张 ROI、89 张非 ROI**。
2. **[Lazo 原档](https://doi.org/10.5281/zenodo.7741476)共有 1,754 张、按两种癌与良性病灶合为 ROI 是 1,250/1,754（71.27%）。** 按这一定义全库可精确复得 HRNet 的五个外验指标；其余三行与全库矩阵分离。只允许从原档删片、保留该定义及逐片等权时，ResNet 的最大兼容测试集为 **941 张**、Swin 为 **932 张**，至少分别少 **813、822 张**；ResNeXt 删一张 NST 后存在 1,753 张的兼容解。
3. **[CystoDS 公开档](https://doi.org/10.17605/OSF.IO/XVDHY)的解剖标志/异物为 211/251 张；论文实验描述为 421/41 张。** 公开档中有恰好 210 张 `AirBubble` 且全部列为异物，大类非 ROI 的两项合计均是 462 张。原文另写 70:15:15 分割，实际刊出的训练/验证/测试是 **128/15/17 人**与 **1,772/226/219 片**，分别近于 80:9:11 和 80:10:10。
4. **[正式文](https://www.nature.com/articles/s41597-026-06887-z.pdf)在 Code Availability 指向[作者仓库](https://github.com/liaolabsu/CystoDS/tree/a5729c718f1477afcad74db1755697a8a6a59564)；固定版本只发布 README 和类别图。** README 明示自定义代码省略，并列通用 MMPRETRAIN 及两份模型权重，提供内部四行指标。刊文写 Swin 在所有指标表现最高；表 3 内验 HRNet 特异度 **.910**、精确率 **.918** 高于 Swin 的 **.809、.866**。

## 原档与复算

Lee 等，[Scientific Data 正式原刊](https://www.nature.com/articles/s41597-026-06887-z)，DOI [10.1038/s41597-026-06887-z](https://doi.org/10.1038/s41597-026-06887-z)，[正式 PDF](https://www.nature.com/articles/s41597-026-06887-z.pdf) 的 Technical Validation 及表 3。作者的 [OSF 原发布数据](https://doi.org/10.17605/OSF.IO/XVDHY) 的 [公开元数据表](https://osf.io/download/n8cxz/) 有 8,067 个独立帧键、160 个公开参与者键、268 个参与者–访次组合和 768 个分割标识；公开标签还包括 998 张恶性、221 张良性病变与 6,386 张正常黏膜。论文使用其中 994、221、540 张。这里的按人分割是文章声明；数据字典与仓库提供复算入口，不把图像数当作患者数。

Lazo 等，[原研究](https://doi.org/10.1109/TBME.2023.3265679)与 [Zenodo 原档](https://doi.org/10.5281/zenodo.7741476)。从原 ZIP 只取 `annotations.csv`，其中 **647 低级别癌 + 469 高级别癌 + 134 良性病灶（NTL）=1,250 ROI**，另 504 张 NST；原作者的 train/val/test 为 1,257/308/189 张，与 Lee 等所谓外验角色分别保留。

| 外验模型 | 表 3 的 ROI 比例兼容范围 | 原档上限下兼容的最大 n | 该最大 n 的一组 TP/FN/TN/FP |
|---|---:|---:|---|
| ResNet | 46.33%–46.58% | 941 | 290/147/376/128 |
| ResNeXt | 71.24%–71.53% | 1,753 | 632/618/392/111 |
| HRNet | 71.16%–71.36% | 1,754 | 694/556/290/214 |
| Swin-Transformer | 46.09%–46.56% | 932 | 367/63/447/55 |

以 Sensitivity、Specificity、Precision 三者推出 ROI 比例，并与普通准确率约束取交；上下界按每个三位小数的半位精度放宽。再枚举真实阳性至多 1,250、真实阴性至多 504 的所有整数矩阵，要求敏感度、特异度、普通准确率、精确率、F1 五项同时命中。表中矩阵是数学见证。原刊复验：`python3 verify-cystods.py > rebuilt.json && cmp rebuilt.json results.json`；需 Python 3 和 Poppler `pdftotext`。脚本读取固定 Git 的 [README](https://github.com/liaolabsu/CystoDS/blob/a5729c718f1477afcad74db1755697a8a6a59564/README.md)，利用 HTTP Range 只读取 Zenodo ZIP 中的必要文本；`--cache` 支持原件留存。结果仅含汇总和来源 SHA256。

2026‑12‑19 UTC 按正式 DOI、CystoDS/Lazo、外验、勘误、公开 GitHub 历史及 PubPeer、Blacklight、Metascience Observatory 索引查询。检索范围内未发现相同逐模型矩阵约束或两项分组差异的既有公开核查。

## 证据边界

数学结论以同一每帧等权二分类混淆矩阵为前提。模型可实际使用不同名单、排除、标签映射、患者加权或分组宏平均；公开文件不足以判定真实预测使用了哪种方式。气泡的 210 张是解释聚合差的精确台账，不证明选择了哪些帧。本案没有检验同一人跨训练和测试，也不认定科研不端或意图。该文为国际期刊公开基准，与同轮中国境内原刊 CAIDS 核查分列。
